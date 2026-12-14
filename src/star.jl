# Multiple diamond-zeta star support.
#
# The star transform is the coarsening transform
#   zeta_star(k) = sum_{l coarsens k} zeta(l).
# Its inverse on the output basis is the signed coarsening transform
#   zeta(k) = sum_{l coarsens k} (-1)^(dep(k)-dep(l)) zeta_star(l).
#
# This file first provides an intentionally slow reference implementation.
# It also contains an experimental output-side determinizer which applies the
# signed path closure directly to the existing Drop1 NFA.

function pseq_star_coarsenings(values)
    entries = pseq_collect_positive(values, "index")
    result = Tuple[]
    prefix = eltype(entries)[]

    function visit(first_index::Int)
        if first_index > length(entries)
            push!(result, Tuple(prefix))
            return nothing
        end

        total = zero(eltype(entries))
        for last_index in first_index:length(entries)
            total += entries[last_index]
            push!(prefix, total)
            visit(last_index + 1)
            pop!(prefix)
        end
        return nothing
    end

    visit(1)
    return result
end

function pseq_star_accumulate!(
    target::Dict{K,C},
    key::K,
    value::C,
    sign::Int,
) where {K,C<:Integer}
    iszero(value) && return nothing
    old = get(target, key, zero(C))
    target[key] = sign == 1 ?
        pseq_coeff_add(C, old, value) :
        pseq_coeff_sub(C, old, value)
    return nothing
end

function pseq_star_accumulate_product!(
    target::Dict{K,C},
    key::K,
    x::C,
    y::C,
    sign::Int,
) where {K,C<:Integer}
    iszero(x) && return nothing
    iszero(y) && return nothing
    product = pseq_coeff_mul(C, x, y)
    pseq_star_accumulate!(target, key, product, sign)
    return nothing
end

function pseq_weighted_determinize_star_dict(
    graph::Dict{Int,Vector{PSeqAutomatonEdge{C}}},
    root_id::Int,
    pool::PSeqPool{T},
    ::Type{C},
) where {T<:Integer,C<:Integer}
    haskey(graph, root_id) || throw(ArgumentError("root state is absent from the automaton"))
    haskey(graph, PSEQ_EMPTY_ID) || throw(ArgumentError("empty state is absent from the automaton"))

    # Every NFA edge strictly decreases total weight. This global order is a
    # topological order for solving h + hA = vA without constructing A(I+A)^-1.
    state_order = collect(keys(graph))
    sort!(state_order; by=state_id -> (
        -(@inbounds pool.nodes[state_id]).total,
        state_id,
    ))

    initial_key = pseq_weighted_state_key(Pair{Int,C}[root_id => one(C)])
    state_keys = PSeqWeightedStateKey{C}[initial_key]
    state_ids = Dict{PSeqWeightedStateKey{C},Int}(initial_key => 1)
    trie_nodes = PSeqTrieNode{C}[]
    trie_edges = 0
    max_subset_width = 1

    cursor = 1
    while cursor <= length(state_keys)
        state_key = state_keys[cursor]
        max_subset_width = max(max_subset_width, length(state_key.entries))

        source_weight = (@inbounds pool.nodes[first(state_key.entries).first]).total
        for entry in state_key.entries
            state_weight = (@inbounds pool.nodes[entry.first]).total
            state_weight == source_weight ||
                error("star determinization subset mixes different total weights")
        end

        terminal = zero(C)
        rhs = Dict{Int,C}()

        # First form vA.
        for entry in state_key.entries
            state_id = entry.first
            coefficient = entry.second
            state_id == PSEQ_EMPTY_ID && (terminal = coefficient)

            for edge in (@inbounds graph[state_id])
                pseq_star_accumulate_product!(
                    rhs, edge.child_id, coefficient, edge.coefficient, 1,
                )
            end
        end

        # Solve h + hA = vA by forward substitution in descending total weight.
        # For a state s, h[s] is final when s is visited; its contribution is
        # then subtracted from every child t along s -> t.
        for state_id in state_order
            coefficient = get(rhs, state_id, zero(C))
            iszero(coefficient) && continue

            for edge in (@inbounds graph[state_id])
                pseq_star_accumulate_product!(
                    rhs, edge.child_id, coefficient, edge.coefficient, -1,
                )
            end
        end

        # A path from s to t emits labels whose sum telescopes to
        # total(s)-total(t). Thus all signed paths to equal-weight targets
        # form exactly one output label of the transformed automaton.
        groups = Dict{T,Dict{Int,C}}()
        for (target_id, coefficient) in rhs
            iszero(coefficient) && continue
            target_weight = (@inbounds pool.nodes[target_id]).total
            label = source_weight - target_weight
            label >= convert(T, 2) ||
                error("star closure produced a forbidden output label $label")
            group = get!(groups, label, Dict{Int,C}())
            pseq_star_accumulate!(group, target_id, coefficient, 1)
        end

        branches = PSeqTrieBranch{C}[]
        labels = collect(keys(groups))
        sort!(labels)
        sizehint!(branches, length(labels))

        for label in labels
            scale, child_key = pseq_normalize_weighted_state(groups[label])
            child_key === nothing && continue

            child_id = get(state_ids, child_key, 0)
            if child_id == 0
                child_id = length(state_keys) + 1
                state_ids[child_key] = child_id
                push!(state_keys, child_key)
            end

            label_id = pseq_intern_value!(pool, label)
            push!(branches, PSeqTrieBranch{C}(
                label_id, scale, child_id,
            ))
        end

        # The reverse-trie minimizer requires a canonical label-id order.
        sort!(branches; by=branch -> branch.label_id)
        trie_edges += length(branches)
        push!(trie_nodes, PSeqTrieNode{C}(terminal, branches))
        cursor += 1
    end

    return trie_nodes, 1, one(C), trie_edges, max_subset_width
end

function pseq_run_star_output(
    weights::Vector{T},
    ::Type{C};
    with_stats::Bool=false,
    minimize_trie::Bool=true,
) where {T<:Integer,C<:Integer}
    pool = PSeqPool{T}(;
        small_value_limit=Int(min(maximum(weights), 16)),
    )
    root_id = pseq_intern_sequence!(pool, weights)
    kernel = PSeqKernel(T, C)

    graph, state_count, transition_edges =
        pseq_build_state_automaton(root_id, pool, kernel)

    nodes, root_trie_id, root_scale, trie_edges_before, max_subset_width =
        pseq_weighted_determinize_star_dict(graph, root_id, pool, C)

    trie_states_before = length(nodes)
    if minimize_trie
        nodes, root_trie_id, root_scale, trie_edges, suffix_merges =
            pseq_minimize_reverse_trie(nodes, root_trie_id, root_scale)
    else
        trie_edges = trie_edges_before
        suffix_merges = 0
    end

    result = pseq_materialize_reverse_trie(
        pool, nodes, root_trie_id, root_scale,
    )
    with_stats || return result

    stats = (
        states=state_count,
        transition_edges=transition_edges,
        trie_states_before_minimization=trie_states_before,
        trie_states=length(nodes),
        trie_edges_before_minimization=trie_edges_before,
        trie_edges=trie_edges,
        max_subset_width=max_subset_width,
        suffix_series_merges=suffix_merges,
        coefficient_backend=(C === Int128 ? :int128 : :bigint),
        output_terms=length(result),
    )
    return result, stats
end

"""
    drop1_star_output_from_c(c; with_stats=false,
                             coefficient_backend=:auto,
                             minimize_trie=true)

Apply the output-side inverse coarsening transform to the ordinary Drop1
automaton. The input c is not star-summed. This is an experimental
intermediate API used to validate the fused output determinization.
"""
function drop1_star_output_from_c(
    c;
    with_stats::Bool=false,
    coefficient_backend::Symbol=:auto,
    minimize_trie::Bool=true,
)
    weights = pseq_validate_c(c)

    if coefficient_backend === :bigint
        return pseq_run_star_output(
            weights, BigInt; with_stats, minimize_trie,
        )
    elseif coefficient_backend === :int128
        return pseq_run_star_output(
            weights, Int128; with_stats, minimize_trie,
        )
    elseif coefficient_backend !== :auto
        throw(ArgumentError(
            "coefficient_backend must be :auto, :int128, or :bigint",
        ))
    end

    try
        return pseq_run_star_output(
            weights, Int128; with_stats, minimize_trie,
        )
    catch err
        err isa OverflowError || rethrow()
        return pseq_run_star_output(
            weights, BigInt; with_stats, minimize_trie,
        )
    end
end

"""
    drop1_star_reference(index; kwargs...)

Slow exact reference for the star Drop1 expansion. It enumerates all input
coarsenings, runs ordinary drop1, and applies signed output coarsening.
Use this only for correctness checks and small inputs.
"""
function drop1_star_reference(index; kwargs...)
    entries = pseq_collect_positive(index, "index")
    entries[end] >= 2 ||
        throw(ArgumentError("the last index entry must be at least 2"))

    result = Dict{Tuple,BigInt}()
    for contracted_input in pseq_star_coarsenings(entries)
        expansion = drop1(contracted_input; kwargs...)
        for (word, coefficient) in expansion
            for contracted_output in pseq_star_coarsenings(word)
                sign = isodd(length(word) - length(contracted_output)) ? -1 : 1
                pseq_accumulate_signed!(
                    result, contracted_output, coefficient, sign,
                )
            end
        end
    end

    filter!(pair -> !iszero(pair.second), result)
    return result
end


# Input-side star coarsenings as a compact run-length DAG.
#
# The word attached to an admissible index is
#   y*x^(k1-1)*y*x^(k2-1)*...*y*x^(kr-1).
# Star coarsening replaces each separator y (except the first one) by y or x.
# We retain x-blocks as weighted tokens, so even very large entries do not
# create a character-by-character input string.

const PSEQ_STAR_Y = UInt8(0x01)
const PSEQ_STAR_X = UInt8(0x02)
const PSEQ_STAR_OPTIONAL = UInt8(0x03)

struct PSeqStarRunEdge{T<:Integer}
    child_id::Int
    weight::T
end

struct PSeqStarRunNode{T<:Integer}
    previous_start::Int
    start::Int
    symbol::UInt8
    edges::Vector{PSeqStarRunEdge{T}}
end

struct PSeqStarRunDAG{T<:Integer}
    nodes::Vector{PSeqStarRunNode{T}}
    root_id::Int
    terminal_id::Int
    prefix_weights::Vector{T}
    order::Vector{Int}
    edge_count::Int
end

@inline pseq_star_supports(mask::UInt8, symbol::UInt8) =
    (mask & symbol) != 0

@inline pseq_star_opposite(symbol::UInt8) =
    symbol == PSEQ_STAR_Y ? PSEQ_STAR_X : PSEQ_STAR_Y

function pseq_star_run_dag(index)
    entries = pseq_collect_positive(index, "index")
    entries[end] >= 2 ||
        throw(ArgumentError("the last index entry must be at least 2"))

    T = eltype(entries)
    token_weights = T[one(T)]
    token_masks = UInt8[PSEQ_STAR_Y]
    sizehint!(token_weights, 2 * length(entries))
    sizehint!(token_masks, 2 * length(entries))

    for i in eachindex(entries)
        x_length = entries[i] - one(T)
        if x_length > 0
            push!(token_weights, x_length)
            push!(token_masks, PSEQ_STAR_X)
        end
        if i < length(entries)
            push!(token_weights, one(T))
            push!(token_masks, PSEQ_STAR_OPTIONAL)
        end
    end

    token_count = length(token_weights)
    prefix = Vector{T}(undef, token_count + 1)
    prefix[1] = zero(T)
    for i in 1:token_count
        prefix[i+1] = pseq_add_total(
            T, prefix[i], token_weights[i],
        )
    end

    # A state key records the preceding run's start, this run's start,
    # and this run's symbol. The previous start is needed by Drop1's gap term.
    Key = NTuple{3,Int}
    terminal_key = (0, token_count + 1, 0)
    root_key = (0, 1, Int(PSEQ_STAR_Y))

    state_ids = Dict{Key,Int}(
        terminal_key => 1,
        root_key => 2,
    )
    nodes = PSeqStarRunNode{T}[
        PSeqStarRunNode{T}(0, token_count + 1, 0x00, PSeqStarRunEdge{T}[]),
        PSeqStarRunNode{T}(0, 1, PSEQ_STAR_Y, PSeqStarRunEdge{T}[]),
    ]

    edge_count = 0
    cursor = 2
    while cursor <= length(nodes)
        node = @inbounds nodes[cursor]
        q = node.start
        symbol = node.symbol
        opposite = pseq_star_opposite(symbol)
        can_extend = pseq_star_supports(token_masks[q], symbol)
        outgoing = PSeqStarRunEdge{T}[]

        # End the current run before token r, and start the opposite run at r.
        for r in (q + 1):token_count
            if can_extend && pseq_star_supports(token_masks[r], opposite)
                key = (q, r, Int(opposite))
                child_id = get(state_ids, key, 0)
                if child_id == 0
                    child_id = length(nodes) + 1
                    state_ids[key] = child_id
                    push!(nodes, PSeqStarRunNode{T}(
                        q, r, opposite, PSeqStarRunEdge{T}[],
                    ))
                end
                push!(outgoing, PSeqStarRunEdge{T}(
                    child_id, prefix[r] - prefix[q],
                ))
            end
            can_extend &= pseq_star_supports(token_masks[r], symbol)
        end

        # An admissible index ends in x, so only an x-run can terminate.
        if symbol == PSEQ_STAR_X && can_extend
            push!(outgoing, PSeqStarRunEdge{T}(
                1, prefix[token_count + 1] - prefix[q],
            ))
        end

        edge_count += length(outgoing)
        nodes[cursor] = PSeqStarRunNode{T}(
            node.previous_start, node.start, node.symbol, outgoing,
        )
        cursor += 1
    end

    order = sortperm(eachindex(nodes); by=id -> nodes[id].start)
    all(
        nodes[edge.child_id].start > nodes[id].start
        for id in eachindex(nodes) for edge in nodes[id].edges
    ) || error("star input run graph is not acyclic")

    return PSeqStarRunDAG{T}(
        nodes, 2, 1, prefix, order, edge_count,
    )
end

function pseq_star_run_dag_paths(dag::PSeqStarRunDAG{T}) where {T}
    paths = Tuple[]
    prefix = T[]
    stack = Tuple{Int,Int}[(dag.root_id, 1)]

    while !isempty(stack)
        node_id, next_edge = stack[end]
        node = @inbounds dag.nodes[node_id]

        if next_edge > length(node.edges)
            pop!(stack)
            if !isempty(stack)
                resize!(prefix, length(stack) - 1)
            end
            continue
        end

        stack[end] = (node_id, next_edge + 1)
        edge = @inbounds node.edges[next_edge]
        push!(prefix, edge.weight)

        if edge.child_id == dag.terminal_id
            push!(paths, Tuple(prefix))
            pop!(prefix)
        else
            push!(stack, (edge.child_id, 1))
        end
    end

    return paths
end

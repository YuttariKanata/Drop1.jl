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

@inline function pseq_star_state_total(
    pool::PSeqPool{T},
    state_id::Int,
    virtual_root_id::Int,
    virtual_root_total::Union{Nothing,T},
) where {T<:Integer}
    state_id == virtual_root_id && virtual_root_total !== nothing &&
        return virtual_root_total
    return (@inbounds pool.nodes[state_id]).total
end

function pseq_weighted_determinize_star_dict(
    graph::Dict{Int,Vector{PSeqAutomatonEdge{C}}},
    root_id::Int,
    pool::PSeqPool{T},
    ::Type{C};
    virtual_root_total::Union{Nothing,T}=nothing,
) where {T<:Integer,C<:Integer}
    haskey(graph, root_id) || throw(ArgumentError("root state is absent from the automaton"))
    haskey(graph, PSEQ_EMPTY_ID) || throw(ArgumentError("empty state is absent from the automaton"))
    root_id < 1 && virtual_root_total === nothing &&
        throw(ArgumentError("virtual_root_total is required for a virtual root"))

    # Every NFA edge strictly decreases total weight. This global order is a
    # topological order for solving h + hA = vA without constructing A(I+A)^-1.
    state_order = collect(keys(graph))
    sort!(state_order; by=state_id -> (
        -pseq_star_state_total(
            pool, state_id, root_id, virtual_root_total,
        ),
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

        source_weight = pseq_star_state_total(
            pool, first(state_key.entries).first, root_id, virtual_root_total,
        )
        for entry in state_key.entries
            state_weight = pseq_star_state_total(
                pool, entry.first, root_id, virtual_root_total,
            )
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
            target_weight = pseq_star_state_total(
                pool, target_id, root_id, virtual_root_total,
            )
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

    nodes, root_trie_id, root_scale, trie_edges_before, max_subset_width,
    determinize_stats = pseq_weighted_determinize_star_spa(
        graph, root_id, pool, C,
    )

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
        determinize_storage=determinize_stats.storage,
        csr_states=determinize_stats.csr_states,
        csr_edges=determinize_stats.csr_edges,
        determinize_processed_states=determinize_stats.processed_states,
        max_active_width=determinize_stats.max_active_width,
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


function pseq_transitions_star_dag!(
    dag::PSeqStarRunDAG{T},
    pool::PSeqPool{T},
    kernel::PSeqKernel{C},
) where {T<:Integer,C<:Integer}
    total_weight = dag.prefix_weights[end]
    frontiers = [Dict{PSeqStateKey,C}() for _ in dag.nodes]
    frontiers[dag.root_id][PSeqStateKey(PSEQ_EMPTY_ID, 0x00)] = one(C)
    output_edges = Dict{PSeqEdgeKey,C}()
    one_value = one(T)
    zero_value = zero(T)

    for node_id in dag.order
        node = @inbounds dag.nodes[node_id]
        current = @inbounds frontiers[node_id]
        isempty(current) && continue

        if node_id == dag.terminal_id
            for (state_key, coefficient) in current
                iszero(coefficient) && continue
                child_id = state_key.sequence_id
                child_node = @inbounds pool.nodes[child_id]
                final_weight = total_weight - child_node.total
                if final_weight > zero_value
                    final_value_id = pseq_intern_value!(pool, final_weight)
                    pseq_star_accumulate!(
                        output_edges,
                        PSeqEdgeKey(child_id, final_value_id),
                        coefficient,
                        1,
                    )
                end
            end
            continue
        end

        if node.symbol == PSEQ_STAR_Y
            previous_weight = node.previous_start == 0 ? zero_value :
                dag.prefix_weights[node.start] -
                dag.prefix_weights[node.previous_start]

            for (state_key, coefficient) in current
                iszero(coefficient) && continue
                sequence_id = state_key.sequence_id
                previous_bit = state_key.boundary_bit

                gap = if node.previous_start == 0
                    zero_value
                else
                    sequence_node = @inbounds pool.nodes[sequence_id]
                    previous_digit = sequence_node.value_id == 0 ? zero_value :
                        (@inbounds pool.values[sequence_node.value_id])
                    previous_weight - previous_digit - convert(T, previous_bit)
                end

                for first_edge in node.edges
                    current_odd_weight = first_edge.weight
                    next_even_node = @inbounds dag.nodes[first_edge.child_id]
                    next_frontier = @inbounds frontiers[first_edge.child_id]

                    # Retain the current odd run.
                    for digit in one_value:current_odd_weight
                        remainder = current_odd_weight - digit
                        largest_bit = remainder > zero_value ? 1 : 0
                        next_sequence_id = pseq_append_digit!(
                            pool, sequence_id, digit,
                        )

                        for next_bit in 0:largest_bit
                            binomial_u = remainder - convert(T, next_bit)
                            factor = node.previous_start == 0 ? one(C) :
                                pseq_gamma_binomial!(kernel, gap, binomial_u)
                            sign = next_bit == 0 ? 1 : -1
                            pseq_star_accumulate_product!(
                                next_frontier,
                                PSeqStateKey(next_sequence_id, UInt8(next_bit)),
                                coefficient,
                                factor,
                                sign,
                            )
                        end
                    end

                    # Contract the current odd and following even run (OE
                    # domino), then retain the next odd run.
                    for second_edge in next_even_node.edges
                        if second_edge.child_id == dag.terminal_id
                            odd_factor = node.previous_start == 0 ? one(C) :
                                pseq_gamma_binomial!(
                                    kernel, gap, current_odd_weight - one_value,
                                )
                            odd_coefficient = pseq_coeff_mul(
                                C, coefficient, odd_factor,
                            )
                            final_weight = total_weight -
                                (@inbounds pool.nodes[sequence_id]).total

                            if final_weight > zero_value
                                final_value_id = pseq_intern_value!(
                                    pool, final_weight,
                                )
                                pseq_star_accumulate!(
                                    output_edges,
                                    PSeqEdgeKey(sequence_id, final_value_id),
                                    odd_coefficient,
                                    1,
                                )
                            end
                            continue
                        end

                        odd_factor = node.previous_start == 0 ? one(C) :
                            pseq_gamma_binomial!(
                                kernel, gap, current_odd_weight - one_value,
                            )
                        odd_coefficient = pseq_coeff_mul(
                            C, coefficient, odd_factor,
                        )
                        current_even_weight = second_edge.weight
                        next_odd_node = @inbounds dag.nodes[second_edge.child_id]

                        for third_edge in next_odd_node.edges
                            current_following_odd_weight = third_edge.weight
                            target_frontier = @inbounds frontiers[third_edge.child_id]

                            for digit in one_value:current_following_odd_weight
                                remainder = current_following_odd_weight - digit
                                largest_bit = remainder > zero_value ? 1 : 0
                                next_sequence_id = pseq_append_digit!(
                                    pool, sequence_id, digit,
                                )

                                for next_bit in 0:largest_bit
                                    binomial_u = remainder - convert(T, next_bit)
                                    factor = pseq_gamma_binomial!(
                                        kernel,
                                        current_even_weight - one_value,
                                        binomial_u,
                                    )
                                    sign = next_bit == 0 ? 1 : -1
                                    pseq_star_accumulate_product!(
                                        target_frontier,
                                        PSeqStateKey(
                                            next_sequence_id, UInt8(next_bit),
                                        ),
                                        odd_coefficient,
                                        factor,
                                        sign,
                                    )
                                end
                            end
                        end
                    end
                end
            end

        elseif node.symbol == PSEQ_STAR_X
            for (state_key, coefficient) in current
                iszero(coefficient) && continue
                sequence_id = state_key.sequence_id
                previous_bit = state_key.boundary_bit

                for first_edge in node.edges
                    current_even_weight = first_edge.weight
                    next_frontier = @inbounds frontiers[first_edge.child_id]

                    # Retain the current even run.
                    for digit in one_value:current_even_weight
                        remainder = current_even_weight - digit
                        largest_bit = (
                            previous_bit == 0x01 || remainder == zero_value
                        ) ? 0 : 1
                        next_sequence_id = pseq_append_digit!(
                            pool, sequence_id, digit,
                        )

                        for next_bit in 0:largest_bit
                            sign = next_bit == 0 ? 1 : -1
                            pseq_star_accumulate!(
                                next_frontier,
                                PSeqStateKey(next_sequence_id, UInt8(next_bit)),
                                coefficient,
                                sign,
                            )
                        end
                    end

                    # Contract the current even and following odd run (EO
                    # domino). The output sequence itself is not extended.
                    if first_edge.child_id != dag.terminal_id
                        next_odd_node = @inbounds dag.nodes[first_edge.child_id]
                        for second_edge in next_odd_node.edges
                            factor = pseq_gamma_binomial!(
                                kernel,
                                current_even_weight - one_value,
                                second_edge.weight - one_value,
                            )
                            target_frontier = @inbounds frontiers[second_edge.child_id]
                            pseq_star_accumulate_product!(
                                target_frontier,
                                PSeqStateKey(sequence_id, previous_bit),
                                coefficient,
                                factor,
                                -1,
                            )
                        end
                    end
                end
            end
        else
            error("unknown star run-DAG symbol $(node.symbol)")
        end
    end

    filter!(pair -> !iszero(pair.second), output_edges)
    return output_edges
end

const PSEQ_STAR_VIRTUAL_ROOT_ID = -1

function pseq_build_star_input_automaton(
    root_edges::Dict{PSeqEdgeKey,C},
    root_total::T,
    pool::PSeqPool{T},
    kernel::PSeqKernel{C},
) where {T<:Integer,C<:Integer}
    root_id = PSEQ_STAR_VIRTUAL_ROOT_ID
    graph = Dict{Int,Vector{PSeqAutomatonEdge{C}}}()
    root_outgoing = PSeqAutomatonEdge{C}[]
    pending = Int[]
    queued = Set{Int}()

    sizehint!(root_outgoing, length(root_edges))
    for (edge_key, coefficient) in root_edges
        iszero(coefficient) && continue
        child_id = edge_key.child_id
        child_total = (@inbounds pool.nodes[child_id]).total
        child_total < root_total ||
            error("star virtual-root transition did not decrease total weight")
        final_weight = @inbounds pool.values[edge_key.final_value_id]
        final_weight >= convert(T, 2) ||
            error("star virtual-root edge produced a forbidden label")
        push!(root_outgoing, PSeqAutomatonEdge{C}(
            edge_key.final_value_id, child_id, coefficient,
        ))
        if !(child_id in queued)
            push!(queued, child_id)
            push!(pending, child_id)
        end
    end
    sort!(root_outgoing; by=edge -> (edge.label_id, edge.child_id))
    graph[root_id] = root_outgoing

    transition_workspace = PSeqTransitionWorkspace(C)
    weights_buffer = T[]
    transition_edges = length(root_outgoing)

    while !isempty(pending)
        state_id = pop!(pending)

        if state_id == PSEQ_EMPTY_ID
            graph[state_id] = PSeqAutomatonEdge{C}[]
            continue
        end

        state_node = @inbounds pool.nodes[state_id]
        pseq_state_weights!(weights_buffer, pool, state_id)
        transitions = pseq_transitions!(
            transition_workspace, weights_buffer, state_node.total, pool, kernel,
        )

        outgoing = PSeqAutomatonEdge{C}[]
        sizehint!(outgoing, length(transitions))

        for (edge_key, coefficient) in transitions
            iszero(coefficient) && continue
            child_id = edge_key.child_id
            child_total = (@inbounds pool.nodes[child_id]).total
            child_total < state_node.total ||
                error("star automaton transition did not decrease total weight")

            final_weight = @inbounds pool.values[edge_key.final_value_id]
            final_weight >= convert(T, 2) ||
                error("star automaton produced a forbidden output label")

            push!(outgoing, PSeqAutomatonEdge{C}(
                edge_key.final_value_id, child_id, coefficient,
            ))

            if !(child_id in queued)
                push!(queued, child_id)
                push!(pending, child_id)
            end
        end

        sort!(outgoing; by=edge -> (edge.label_id, edge.child_id))
        transition_edges += length(outgoing)
        graph[state_id] = outgoing
    end

    return graph, length(graph), transition_edges
end

function pseq_run_star_input(
    index,
    ::Type{C};
    with_stats::Bool=false,
    minimize_trie::Bool=true,
) where {C<:Integer}
    dag = pseq_star_run_dag(index)
    T = eltype(dag.prefix_weights)
    total_weight = dag.prefix_weights[end]
    pool = PSeqPool{T}(;
        small_value_limit=Int(min(maximum(dag.prefix_weights[2:end]), 16)),
    )
    kernel = PSeqKernel(T, C)

    root_edges = pseq_transitions_star_dag!(dag, pool, kernel)
    graph, state_count, transition_edges =
        pseq_build_star_input_automaton(
            root_edges, total_weight, pool, kernel,
        )

    nodes, root_trie_id, root_scale, trie_edges_before, max_subset_width,
    determinize_stats = pseq_weighted_determinize_star_spa(
        graph, PSEQ_STAR_VIRTUAL_ROOT_ID, pool, C;
        virtual_root_total=total_weight,
    )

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
        input_dag_states=length(dag.nodes),
        input_dag_edges=dag.edge_count,
        root_transition_edges=length(root_edges),
        recursive_states=state_count,
        transition_edges=transition_edges,
        trie_states_before_minimization=trie_states_before,
        trie_states=length(nodes),
        trie_edges_before_minimization=trie_edges_before,
        trie_edges=trie_edges,
        max_subset_width=max_subset_width,
        suffix_series_merges=suffix_merges,
        coefficient_backend=(C === Int128 ? :int128 : :bigint),
        determinize_storage=determinize_stats.storage,
        csr_states=determinize_stats.csr_states,
        csr_edges=determinize_stats.csr_edges,
        determinize_processed_states=determinize_stats.processed_states,
        max_active_width=determinize_stats.max_active_width,
        output_terms=length(result),
    )
    return result, stats
end

"""
    drop1_star(index; with_stats=false, coefficient_backend=:auto,
               minimize_trie=true)

Compute the multiple diamond-zeta star Drop1 expansion using a run-length
input DAG and the fused signed-path output determinizer.
"""
function drop1_star(
    index;
    with_stats::Bool=false,
    coefficient_backend::Symbol=:auto,
    minimize_trie::Bool=true,
)
    if coefficient_backend === :bigint
        return pseq_run_star_input(
            index, BigInt; with_stats, minimize_trie,
        )
    elseif coefficient_backend === :int128
        return pseq_run_star_input(
            index, Int128; with_stats, minimize_trie,
        )
    elseif coefficient_backend !== :auto
        throw(ArgumentError(
            "coefficient_backend must be :auto, :int128, or :bigint",
        ))
    end

    try
        return pseq_run_star_input(
            index, Int128; with_stats, minimize_trie,
        )
    catch err
        err isa OverflowError || rethrow()
        return pseq_run_star_input(
            index, BigInt; with_stats, minimize_trie,
        )
    end
end


# CSR representation and sparse active-state solver for the star transform.
# This is the SPA-style path: only touched NFA states are processed, ordered
# by descending remaining weight. No dense transitive-closure matrix is built.

struct PSeqStarCsrEdge{C<:Integer}
    child_slot::Int
    coefficient::C
end

struct PSeqStarCsr{T<:Integer,C<:Integer}
    state_ids::Vector{Int}
    state_totals::Vector{T}
    offsets::Vector{Int}
    edges::Vector{PSeqStarCsrEdge{C}}
    root_slot::Int
    terminal_slot::Int
end

mutable struct PSeqStarDeterminizeWorkspace{C<:Integer}
    values::Vector{C}
    stamps::Vector{UInt32}
    touched::Vector{Int}
    heap::Vector{Int}
    epoch::UInt32
end

function PSeqStarDeterminizeWorkspace(::Type{C}, state_count::Int) where {C<:Integer}
    return PSeqStarDeterminizeWorkspace{C}(
        Vector{C}(undef, state_count),
        zeros(UInt32, state_count),
        Int[],
        Int[],
        UInt32(1),
    )
end

function pseq_build_star_csr(
    graph::Dict{Int,Vector{PSeqAutomatonEdge{C}}},
    root_id::Int,
    pool::PSeqPool{T};
    virtual_root_total::Union{Nothing,T}=nothing,
) where {T<:Integer,C<:Integer}
    state_ids = sort!(collect(keys(graph)))
    state_slots = Dict{Int,Int}()
    sizehint!(state_slots, length(state_ids))
    for (slot, state_id) in enumerate(state_ids)
        state_slots[state_id] = slot
    end

    state_totals = Vector{T}(undef, length(state_ids))
    for (slot, state_id) in enumerate(state_ids)
        state_totals[slot] = pseq_star_state_total(
            pool, state_id, root_id, virtual_root_total,
        )
    end

    offsets = Vector{Int}(undef, length(state_ids) + 1)
    edges = PSeqStarCsrEdge{C}[]
    edge_count = sum(length, values(graph); init=0)
    sizehint!(edges, edge_count)

    for (slot, state_id) in enumerate(state_ids)
        offsets[slot] = length(edges) + 1
        source_total = @inbounds state_totals[slot]

        for edge in (@inbounds graph[state_id])
            child_slot = get(state_slots, edge.child_id, 0)
            child_slot != 0 ||
                error("star CSR edge points to an unknown state")
            child_total = @inbounds state_totals[child_slot]
            label = @inbounds pool.values[edge.label_id]
            source_total - child_total == label ||
                error("star NFA edge label does not equal the total-weight drop")
            label >= convert(T, 2) ||
                error("star NFA contains a forbidden edge label")
            push!(edges, PSeqStarCsrEdge{C}(
                child_slot, edge.coefficient,
            ))
        end
    end
    offsets[end] = length(edges) + 1

    root_slot = get(state_slots, root_id, 0)
    root_slot != 0 || error("star CSR root is missing")
    terminal_slot = get(state_slots, PSEQ_EMPTY_ID, 0)
    terminal_slot != 0 || error("star CSR terminal state is missing")

    return PSeqStarCsr{T,C}(
        state_ids, state_totals, offsets, edges, root_slot, terminal_slot,
    )
end

@inline function pseq_star_higher_priority(
    a::Int,
    b::Int,
    totals::Vector{T},
) where {T<:Integer}
    wa = @inbounds totals[a]
    wb = @inbounds totals[b]
    return wa > wb || (wa == wb && a < b)
end

function pseq_star_heap_push!(
    heap::Vector{Int},
    slot::Int,
    totals::Vector{T},
) where {T<:Integer}
    push!(heap, slot)
    child = length(heap)
    while child > 1
        parent = child >>> 1
        pseq_star_higher_priority(
            @inbounds(heap[child]), @inbounds(heap[parent]), totals,
        ) || break
        heap[child], heap[parent] = heap[parent], heap[child]
        child = parent
    end
    return nothing
end

function pseq_star_heap_pop!(
    heap::Vector{Int},
    totals::Vector{T},
) where {T<:Integer}
    isempty(heap) && throw(ArgumentError("cannot pop an empty star heap"))
    result = @inbounds heap[1]
    last_slot = pop!(heap)

    if !isempty(heap)
        @inbounds heap[1] = last_slot
        parent = 1
        while true
            left = parent << 1
            left > length(heap) && break
            right = left + 1
            best = right <= length(heap) &&
                pseq_star_higher_priority(
                    @inbounds(heap[right]), @inbounds(heap[left]), totals,
                ) ? right : left
            pseq_star_higher_priority(
                @inbounds(heap[best]), @inbounds(heap[parent]), totals,
            ) || break
            heap[parent], heap[best] = heap[best], heap[parent]
            parent = best
        end
    end
    return result
end

function pseq_star_workspace_reset!(workspace::PSeqStarDeterminizeWorkspace)
    if workspace.epoch == typemax(UInt32)
        fill!(workspace.stamps, zero(UInt32))
        workspace.epoch = one(UInt32)
    else
        workspace.epoch += one(UInt32)
    end
    empty!(workspace.touched)
    empty!(workspace.heap)
    return nothing
end

@inline function pseq_star_workspace_slot!(
    workspace::PSeqStarDeterminizeWorkspace,
    slot::Int,
    totals::Vector{T},
) where {T<:Integer}
    fresh = (@inbounds workspace.stamps[slot]) != workspace.epoch
    if fresh
        @inbounds workspace.stamps[slot] = workspace.epoch
        push!(workspace.touched, slot)
        pseq_star_heap_push!(workspace.heap, slot, totals)
    end
    return fresh
end

@inline function pseq_star_workspace_accumulate!(
    workspace::PSeqStarDeterminizeWorkspace{C},
    slot::Int,
    value::C,
    sign::Int,
    totals::Vector{T},
) where {C<:Integer,T<:Integer}
    iszero(value) && return nothing
    fresh = pseq_star_workspace_slot!(workspace, slot, totals)

    if C === BigInt
        if fresh
            owned = deepcopy(value)
            sign == -1 && InPlace.neg!(owned, owned)
            @inbounds workspace.values[slot] = owned
        elseif sign == 1
            accumulator = @inbounds workspace.values[slot]
            InPlace.add!(accumulator, accumulator, value)
        else
            accumulator = @inbounds workspace.values[slot]
            InPlace.sub!(accumulator, accumulator, value)
        end
    else
        if fresh
            @inbounds workspace.values[slot] = sign == 1 ? value :
                Base.Checked.checked_sub(zero(C), value)
        elseif sign == 1
            @inbounds workspace.values[slot] =
                Base.Checked.checked_add(workspace.values[slot], value)
        else
            @inbounds workspace.values[slot] =
                Base.Checked.checked_sub(workspace.values[slot], value)
        end
    end
    return nothing
end

@inline function pseq_star_workspace_accumulate_product!(
    workspace::PSeqStarDeterminizeWorkspace{C},
    slot::Int,
    x::C,
    y::C,
    sign::Int,
    totals::Vector{T},
) where {C<:Integer,T<:Integer}
    (iszero(x) || iszero(y)) && return nothing
    fresh = pseq_star_workspace_slot!(workspace, slot, totals)

    if C === BigInt
        if fresh
            product = BigInt(0)
            InPlace.mul!(product, x, y)
            sign == -1 && InPlace.neg!(product, product)
            @inbounds workspace.values[slot] = product
        elseif sign == 1
            accumulator = @inbounds workspace.values[slot]
            InPlace.addmul!(accumulator, x, y)
        else
            accumulator = @inbounds workspace.values[slot]
            InPlace.submul!(accumulator, x, y)
        end
    else
        product = pseq_checked_mul_int128(x, y)
        if fresh
            @inbounds workspace.values[slot] = sign == 1 ? product :
                Base.Checked.checked_sub(zero(C), product)
        elseif sign == 1
            @inbounds workspace.values[slot] =
                Base.Checked.checked_add(workspace.values[slot], product)
        else
            @inbounds workspace.values[slot] =
                Base.Checked.checked_sub(workspace.values[slot], product)
        end
    end
    return nothing
end

function pseq_weighted_determinize_star_spa(
    graph::Dict{Int,Vector{PSeqAutomatonEdge{C}}},
    root_id::Int,
    pool::PSeqPool{T},
    ::Type{C};
    virtual_root_total::Union{Nothing,T}=nothing,
    state_keys_out=nothing,
    state_totals_out=nothing,
) where {T<:Integer,C<:Integer}
    root_id < 1 && virtual_root_total === nothing &&
        throw(ArgumentError("virtual_root_total is required for a virtual root"))
    csr = pseq_build_star_csr(
        graph, root_id, pool; virtual_root_total,
    )
    workspace = PSeqStarDeterminizeWorkspace(C, length(csr.state_ids))

    initial_key = pseq_weighted_state_key(
        Pair{Int,C}[csr.root_slot => one(C)],
    )
    state_keys = PSeqWeightedStateKey{C}[initial_key]
    state_ids = Dict{PSeqWeightedStateKey{C},Int}(initial_key => 1)
    trie_nodes = PSeqTrieNode{C}[]
    trie_edges = 0
    max_subset_width = 1
    processed_states = 0
    max_active_width = 0

    cursor = 1
    while cursor <= length(state_keys)
        state_key = state_keys[cursor]
        max_subset_width = max(max_subset_width, length(state_key.entries))
        source_weight = @inbounds csr.state_totals[first(state_key.entries).first]

        for entry in state_key.entries
            state_weight = @inbounds csr.state_totals[entry.first]
            state_weight == source_weight ||
                error("star SPA subset mixes different total weights")
        end

        terminal = zero(C)
        pseq_star_workspace_reset!(workspace)

        # Form rhs = vA in the sparse stamped accumulator.
        for entry in state_key.entries
            source_slot = entry.first
            source_coefficient = entry.second
            source_slot == csr.terminal_slot && (terminal = source_coefficient)

            first_edge = @inbounds csr.offsets[source_slot]
            last_edge = @inbounds csr.offsets[source_slot + 1] - 1
            @inbounds for edge_index in first_edge:last_edge
                edge = csr.edges[edge_index]
                pseq_star_workspace_accumulate_product!(
                    workspace,
                    edge.child_slot,
                    source_coefficient,
                    edge.coefficient,
                    1,
                    csr.state_totals,
                )
            end
        end

        # Sparse topological substitution for h + hA = vA.
        # Every edge strictly decreases total weight, so max-heap order is
        # sufficient; a popped state's coefficient can no longer change.
        max_active_width = max(max_active_width, length(workspace.heap))
        while !isempty(workspace.heap)
            max_active_width = max(max_active_width, length(workspace.heap))
            source_slot = pseq_star_heap_pop!(
                workspace.heap, csr.state_totals,
            )
            coefficient = @inbounds workspace.values[source_slot]
            iszero(coefficient) && continue
            processed_states += 1

            first_edge = @inbounds csr.offsets[source_slot]
            last_edge = @inbounds csr.offsets[source_slot + 1] - 1
            @inbounds for edge_index in first_edge:last_edge
                edge = csr.edges[edge_index]
                pseq_star_workspace_accumulate_product!(
                    workspace,
                    edge.child_slot,
                    coefficient,
                    edge.coefficient,
                    -1,
                    csr.state_totals,
                )
            end
        end

        groups = Dict{T,Vector{Pair{Int,C}}}()
        for slot in workspace.touched
            coefficient = @inbounds workspace.values[slot]
            iszero(coefficient) && continue
            target_weight = @inbounds csr.state_totals[slot]
            label = source_weight - target_weight
            label >= convert(T, 2) ||
                error("star SPA closure produced a forbidden output label $label")
            group = get!(groups, label, Pair{Int,C}[])
            push!(group, slot => coefficient)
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

        sort!(branches; by=branch -> branch.label_id)
        trie_edges += length(branches)
        push!(trie_nodes, PSeqTrieNode{C}(terminal, branches))
        cursor += 1
    end

    if (state_keys_out === nothing) != (state_totals_out === nothing)
        throw(ArgumentError(
            "state_keys_out and state_totals_out must be provided together",
        ))
    end

    if state_keys_out !== nothing
        empty!(state_keys_out)
        empty!(state_totals_out)
        sizehint!(state_keys_out, length(state_keys))
        sizehint!(state_totals_out, length(state_keys))

        for state_key in state_keys
            isempty(state_key.entries) &&
                error("star determinization produced an empty state vector")
            total = @inbounds csr.state_totals[first(state_key.entries).first]
            push!(state_keys_out, state_key)
            push!(state_totals_out, total)
        end
    end

    return trie_nodes, 1, one(C), trie_edges, max_subset_width, (
        storage=:star_sparse_spa,
        csr_states=length(csr.state_ids),
        csr_edges=length(csr.edges),
        processed_states,
        max_active_width,
    )
end

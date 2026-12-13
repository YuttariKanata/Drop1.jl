# Weighted reverse-trie solver.
#
# The recurrence
#   F(s) = sum_{(t,m,a) in E(s)} a * append_m(F(t))
# is viewed as a weighted acyclic NFA:
#   state s --(m,a)--> state t.
#
# Reading emitted labels from last to first, weighted subset construction
# combines all paths with the same output prefix into one coefficient vector
# over NFA states. The resulting deterministic reverse trie is a DAG because
# identical normalized coefficient vectors are hash-consed.
#
# Unlike the dictionary solver, this does not materialize F(s) for every state.

struct PSeqAutomatonEdge{C<:Integer}
    label_id::Int
    child_id::Int
    coefficient::C
end

# Compact CSR edge used by the SPA determinizer. During direct NFA construction,
# label_slot temporarily stores the pool's value ID; it is remapped to a dense
# label slot once all reachable transitions have been collected.
struct PSeqSPACsrEdge{C<:Integer}
    label_slot::Int
    child_slot::Int
    coefficient::C
end

struct PSeqWeightedStateKey{C<:Integer}
    entries::Vector{Pair{Int,C}}
    fingerprint::UInt
end

function pseq_weighted_state_key(entries::Vector{Pair{Int,C}}) where {C<:Integer}
    fingerprint = hash(length(entries))
    for entry in entries
        fingerprint = hash(entry.second, hash(entry.first, fingerprint))
    end
    return PSeqWeightedStateKey{C}(entries, fingerprint)
end

Base.hash(key::PSeqWeightedStateKey, h::UInt) = hash(key.fingerprint, h)

function Base.isequal(a::PSeqWeightedStateKey{C},
                      b::PSeqWeightedStateKey{C}) where {C}
    a.fingerprint == b.fingerprint || return false
    length(a.entries) == length(b.entries) || return false
    @inbounds for i in eachindex(a.entries)
        isequal(a.entries[i].first, b.entries[i].first) || return false
        isequal(a.entries[i].second, b.entries[i].second) || return false
    end
    return true
end

@inline pseq_coeff_add(::Type{Int128}, x::Int128, y::Int128) =
    Base.Checked.checked_add(x, y)
@inline pseq_coeff_add(::Type{BigInt}, x::BigInt, y::BigInt) = x + y

@inline pseq_coeff_mul(::Type{Int128}, x::Int128, y::Int128) =
    Base.Checked.checked_mul(x, y)
@inline pseq_coeff_mul(::Type{BigInt}, x::BigInt, y::BigInt) = x * y

@inline pseq_coeff_sub(::Type{Int128}, x::Int128, y::Int128) =
    Base.Checked.checked_sub(x, y)
@inline pseq_coeff_sub(::Type{BigInt}, x::BigInt, y::BigInt) = x - y

@inline function pseq_coeff_abs(::Type{Int128}, x::Int128)
    x == typemin(Int128) && throw(OverflowError("cannot normalize typemin(Int128)"))
    return abs(x)
end
@inline pseq_coeff_abs(::Type{BigInt}, x::BigInt) = abs(x)

function pseq_normalize_weighted_state(accumulator::Dict{Int,C}) where {C<:Integer}
    entries = Pair{Int,C}[]
    sizehint!(entries, length(accumulator))

    for (state_id, coefficient) in accumulator
        iszero(coefficient) || push!(entries, state_id => coefficient)
    end

    isempty(entries) && return zero(C), nothing
    sort!(entries; by=first)

    divisor = zero(C)
    for entry in entries
        divisor = gcd(divisor, pseq_coeff_abs(C, entry.second))
    end

    first_is_negative = first(entries).second < zero(C)
    scale = first_is_negative ?
            pseq_coeff_sub(C, zero(C), divisor) : divisor

    normalized = Vector{Pair{Int,C}}(undef, length(entries))
    for i in eachindex(entries)
        entry = entries[i]
        normalized[i] = entry.first => div(entry.second, scale)
    end

    return scale, pseq_weighted_state_key(normalized)
end


# The vector overload is used by the reusable sparse accumulator. The caller
# owns and may reuse `entries`; the returned key owns a separate frozen vector.
function pseq_normalize_weighted_state(entries::Vector{Pair{Int,C}}) where {C<:Integer}
    filter!(entry -> !iszero(entry.second), entries)
    isempty(entries) && return zero(C), nothing
    sort!(entries; by=first)

    divisor = zero(C)
    for entry in entries
        divisor = gcd(divisor, pseq_coeff_abs(C, entry.second))
    end

    first_is_negative = first(entries).second < zero(C)
    scale = first_is_negative ?
            pseq_coeff_sub(C, zero(C), divisor) : divisor

    normalized = Vector{Pair{Int,C}}(undef, length(entries))
    @inbounds for i in eachindex(entries)
        entry = entries[i]
        normalized[i] = entry.first => div(entry.second, scale)
    end

    return scale, pseq_weighted_state_key(normalized)
end

function pseq_state_weights!(output::Vector{T}, pool::PSeqPool{T},
                             state_id::Int) where {T}
    1 <= state_id <= length(pool.nodes) ||
        throw(BoundsError(pool.nodes, state_id))
    depth = (@inbounds pool.nodes[state_id]).depth
    resize!(output, depth)
    position = depth
    cursor = state_id

    while cursor != PSEQ_EMPTY_ID
        current = @inbounds pool.nodes[cursor]
        output[position] = @inbounds pool.values[current.value_id]
        position -= 1
        cursor = current.parent_id
    end
    return output
end

function pseq_state_weights(pool::PSeqPool{T}, state_id::Int) where {T}
    return pseq_state_weights!(T[], pool, state_id)
end

function pseq_build_state_automaton(root_id::Int, pool::PSeqPool{T},
                                    kernel::PSeqKernel{C}) where {T,C}
    graph = Dict{Int,Vector{PSeqAutomatonEdge{C}}}()
    transition_workspace = PSeqTransitionWorkspace(C)
    weights_buffer = T[]
    pending = Int[root_id]
    queued = Set{Int}((root_id,))
    transition_edges = 0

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
            child_id = edge_key.child_id
            child_total = (@inbounds pool.nodes[child_id]).total
            child_total < state_node.total ||
                error("automaton transition did not decrease the state measure")

            final_weight = @inbounds pool.values[edge_key.final_value_id]
            final_weight >= 2 || error("Drop1 produced a forbidden b_$final_weight term")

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

# Build the NFA directly into CSR storage. Unlike
# pseq_build_state_automaton, this path never creates a Dict of per-state
# outgoing vectors and never needs a second graph-to-CSR conversion.
function pseq_build_state_automaton_csr(
    root_id::Int,
    pool::PSeqPool{T},
    kernel::PSeqKernel{C},
) where {T,C}
    state_slots = Dict{Int,Int}(root_id => 1)
    state_ids = Int[root_id]
    offsets = Int[1]
    edges = PSeqSPACsrEdge{C}[]
    label_ids = Int[]
    label_seen = zeros(UInt8, length(pool.values))

    transition_workspace = PSeqTransitionWorkspace(C)
    weights_buffer = T[]
    cursor = 1

    while cursor <= length(state_ids)
        state_id = @inbounds state_ids[cursor]

        if state_id != PSEQ_EMPTY_ID
            state_node = @inbounds pool.nodes[state_id]
            pseq_state_weights!(weights_buffer, pool, state_id)
            transitions = pseq_transitions!(
                transition_workspace, weights_buffer, state_node.total, pool, kernel;
                filter_zeros=false,
            )

            if length(label_seen) < length(pool.values)
                old_length = length(label_seen)
                resize!(label_seen, length(pool.values))
                fill!(@view(label_seen[old_length+1:end]), 0x00)
            end

            for (edge_key, coefficient) in transitions
                iszero(coefficient) && continue

                child_id = edge_key.child_id
                child_total = (@inbounds pool.nodes[child_id]).total
                child_total < state_node.total ||
                    error("automaton transition did not decrease the state measure")

                final_weight = @inbounds pool.values[edge_key.final_value_id]
                final_weight >= 2 ||
                    error("Drop1 produced a forbidden b_$final_weight term")

                child_slot = get(state_slots, child_id, 0)
                if child_slot == 0
                    child_slot = length(state_ids) + 1
                    state_slots[child_id] = child_slot
                    push!(state_ids, child_id)
                end

                label_id = edge_key.final_value_id
                if label_seen[label_id] == 0x00
                    label_seen[label_id] = 0x01
                    push!(label_ids, label_id)
                end

                # The first field is remapped from value ID to compact label
                # slot after the traversal has discovered every used label.
                push!(edges, PSeqSPACsrEdge{C}(
                    label_id, child_slot, coefficient,
                ))
            end
        end

        push!(offsets, length(edges) + 1)
        cursor += 1
    end

    sort!(label_ids)
    label_slots = zeros(Int, length(pool.values))
    for (slot, label_id) in enumerate(label_ids)
        label_slots[label_id] = slot
    end

    @inbounds for i in eachindex(edges)
        edge = edges[i]
        edges[i] = PSeqSPACsrEdge{C}(
            label_slots[edge.label_slot], edge.child_slot, edge.coefficient,
        )
    end

    terminal_slot = get(state_slots, PSEQ_EMPTY_ID, 0)
    return label_ids, offsets, edges, 1, terminal_slot,
           length(state_ids), length(edges)
end

struct PSeqTrieBranch{C<:Integer}
    label_id::Int
    scale::C
    child_id::Int
end

struct PSeqTrieNode{C<:Integer}
    terminal::C
    branches::Vector{PSeqTrieBranch{C}}
end

function pseq_intern_weighted_state!(
    key::PSeqWeightedStateKey{C},
    state_ids::Dict{PSeqWeightedStateKey{C},Int},
    state_keys::Vector{PSeqWeightedStateKey{C}},
) where {C<:Integer}
    existing = get(state_ids, key, 0)
    existing != 0 && return existing

    new_id = length(state_keys) + 1
    push!(state_keys, key)
    state_ids[key] = new_id
    return new_id
end

function pseq_weighted_determinize_dict(
    graph::Dict{Int,Vector{PSeqAutomatonEdge{C}}},
    root_id::Int,
    ::Type{C},
) where {C<:Integer}
    initial_entries = Pair{Int,C}[root_id => one(C)]
    initial_key = pseq_weighted_state_key(initial_entries)

    state_keys = PSeqWeightedStateKey{C}[initial_key]
    state_ids = Dict{PSeqWeightedStateKey{C},Int}(initial_key => 1)
    trie_nodes = PSeqTrieNode{C}[]
    trie_edges = 0
    max_subset_width = 1

    cursor = 1
    while cursor <= length(state_keys)
        state_key = state_keys[cursor]
        max_subset_width = max(max_subset_width, length(state_key.entries))

        groups = Dict{Int,Dict{Int,C}}()

        for state_entry in state_key.entries
            state_id = state_entry.first
            state_coefficient = state_entry.second
            outgoing = get(graph, state_id, nothing)
            outgoing === nothing && error("missing state in transition automaton")

            for edge in outgoing
                contribution = pseq_coeff_mul(C, state_coefficient, edge.coefficient)
                iszero(contribution) && continue

                group = get(groups, edge.label_id, nothing)
                if group === nothing
                    group = Dict{Int,C}()
                    groups[edge.label_id] = group
                end

                old = get(group, edge.child_id, nothing)
                if old === nothing
                    group[edge.child_id] = contribution
                else
                    group[edge.child_id] = pseq_coeff_add(C, old, contribution)
                end
            end
        end

        terminal = zero(C)
        for state_entry in state_key.entries
            if state_entry.first == PSEQ_EMPTY_ID
                terminal = state_entry.second
                break
            end
        end

        labels = collect(keys(groups))
        sort!(labels)
        branches = PSeqTrieBranch{C}[]
        sizehint!(branches, length(labels))

        for label_id in labels
            scale, child_key = pseq_normalize_weighted_state(groups[label_id])
            child_key === nothing && continue

            child_id = pseq_intern_weighted_state!(
                child_key, state_ids, state_keys,
            )
            push!(branches, PSeqTrieBranch{C}(label_id, scale, child_id))
        end

        trie_edges += length(branches)
        push!(trie_nodes, PSeqTrieNode{C}(terminal, branches))
        cursor += 1
    end

    return trie_nodes, 1, one(C), trie_edges, max_subset_width
end

struct PSeqTrieWalkFrame{C<:Integer}
    node_id::Int
    next_branch::Int
    prefix_length::Int
    scale::C
    terminal_processed::Bool
end

function pseq_materialize_reverse_trie(
    pool::PSeqPool{T},
    nodes::Vector{PSeqTrieNode{C}},
    root_id::Int,
    root_scale::C,
) where {T,C<:Integer}
    result = Dict{Tuple,BigInt}()
    prefix = Int[]
    stack = PSeqTrieWalkFrame{C}[
        PSeqTrieWalkFrame{C}(root_id, 1, 0, root_scale, false)
    ]

    while !isempty(stack)
        frame = stack[end]
        node = @inbounds nodes[frame.node_id]

        if !frame.terminal_processed
            # Immutable frames are stored inline in the Vector. Replace the top
            # value instead of mutating a separately allocated heap object.
            stack[end] = PSeqTrieWalkFrame{C}(
                frame.node_id, frame.next_branch, frame.prefix_length,
                frame.scale, true,
            )

            if !iszero(node.terminal)
                coefficient = pseq_coeff_mul(C, frame.scale, node.terminal)
                word_values = Vector{T}(undef, length(prefix))

                for i in eachindex(prefix)
                    value_id = @inbounds prefix[length(prefix) - i + 1]
                    value = @inbounds pool.values[value_id]
                    word_values[i] = pseq_copy_value(T, value)
                end

                result[Tuple(word_values)] = pseq_output_coefficient(C, coefficient)
            end
            continue
        end

        if frame.next_branch <= length(node.branches)
            branch = @inbounds node.branches[frame.next_branch]
            stack[end] = PSeqTrieWalkFrame{C}(
                frame.node_id, frame.next_branch + 1, frame.prefix_length,
                frame.scale, true,
            )

            next_scale = pseq_coeff_mul(C, frame.scale, branch.scale)
            push!(prefix, branch.label_id)
            push!(stack, PSeqTrieWalkFrame{C}(
                branch.child_id, 1, length(prefix), next_scale, false,
            ))
        else
            pop!(stack)
            if isempty(stack)
                empty!(prefix)
            else
                resize!(prefix, stack[end].prefix_length)
            end
        end
    end

    return result
end

function pseq_reverse_trie_solve(
    root_id::Int,
    pool::PSeqPool{T},
    kernel::PSeqKernel{C};
    determinize_backend::Symbol=:spa,
    minimize_trie::Bool=true,
) where {T,C}
    if determinize_backend === :spa
        label_ids, offsets, automaton_edges, root_slot, terminal_slot,
        state_count, transition_edges =
            pseq_build_state_automaton_csr(root_id, pool, kernel)

        nodes, root_trie_id, root_scale, trie_edges_before, max_width,
        determinize_stats = pseq_weighted_determinize_spa(
            label_ids, offsets, automaton_edges, root_slot, terminal_slot, C;
            with_backend_stats=true,
        )
    elseif determinize_backend === :dict
        graph, state_count, transition_edges =
            pseq_build_state_automaton(root_id, pool, kernel)

        nodes, root_trie_id, root_scale, trie_edges_before, max_width,
        determinize_stats = pseq_weighted_determinize(
            graph, root_id, C;
            backend=:dict,
            with_backend_stats=true,
        )
    else
        throw(ArgumentError("determinize backend must be :spa or :dict"))
    end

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

    stats = (
        states=state_count,
        transition_edges=transition_edges,
        trie_states_before_minimization=trie_states_before,
        trie_states=length(nodes),
        trie_edges_before_minimization=trie_edges_before,
        trie_edges=trie_edges,
        max_subset_width=max_width,
        suffix_series_merges=suffix_merges,
        determinize_backend=determinize_backend,
        determinize_storage=determinize_stats.storage,
        determinize_accumulator_slots=determinize_stats.accumulator_slots,
    )
    return result, stats
end

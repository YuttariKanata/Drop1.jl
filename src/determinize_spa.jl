# Weighted subset construction using a Gustavson-style sparse accumulator.
#
# The NFA is converted once to a compact CSR-like adjacency representation.
# A dense accumulator indexed by (label_slot, state_slot) is used when its
# footprint is bounded; otherwise reusable per-label Dicts provide a sparse
# fallback. Neither path allocates one nested Dict per determinized state.

function pseq_build_spa_csr(
    graph::Dict{Int,Vector{PSeqAutomatonEdge{C}}},
    root_id::Int,
) where {C<:Integer}
    state_ids = sort!(collect(keys(graph)))
    state_slots = Dict{Int,Int}()
    sizehint!(state_slots, length(state_ids))
    for (slot, state_id) in enumerate(state_ids)
        state_slots[state_id] = slot
    end

    label_ids = Int[]
    edge_count = 0
    for outgoing in values(graph)
        edge_count += length(outgoing)
        for edge in outgoing
            push!(label_ids, edge.label_id)
        end
    end
    sort!(label_ids)
    unique!(label_ids)

    label_slots = Dict{Int,Int}()
    sizehint!(label_slots, length(label_ids))
    for (slot, label_id) in enumerate(label_ids)
        label_slots[label_id] = slot
    end

    offsets = Vector{Int}(undef, length(state_ids) + 1)
    edges = Vector{PSeqSPACsrEdge{C}}()
    sizehint!(edges, edge_count)
    for (state_slot, state_id) in enumerate(state_ids)
        offsets[state_slot] = length(edges) + 1
        for edge in graph[state_id]
            child_slot = get(state_slots, edge.child_id, 0)
            child_slot != 0 || error("automaton edge points to an unknown child state")
            label_slot = get(label_slots, edge.label_id, 0)
            label_slot != 0 || error("automaton edge has an unknown label")
            push!(edges, PSeqSPACsrEdge{C}(
                label_slot, child_slot, edge.coefficient,
            ))
        end
    end
    offsets[end] = length(edges) + 1

    root_slot = get(state_slots, root_id, 0)
    root_slot != 0 || error("root state is missing from the automaton")
    terminal_slot = get(state_slots, PSEQ_EMPTY_ID, 0)

    return label_ids, offsets, edges, root_slot, terminal_slot
end

function pseq_weighted_determinize_spa_csr(
    label_ids::Vector{Int},
    offsets::Vector{Int},
    automaton_edges::Vector{PSeqSPACsrEdge{C}},
    root_slot::Int,
    terminal_slot::Int,
    ::Type{C};
    max_dense_slots::Int=8_000_000,
    with_backend_stats::Bool=false,
) where {C<:Integer}
    max_dense_slots >= 0 ||
        throw(ArgumentError("max_dense_slots must be nonnegative"))

    nstates = length(offsets) - 1
    nlabels = length(label_ids)
    length(offsets) == nstates + 1 ||
        error("invalid CSR offset count")
    offsets[1] == 1 && offsets[end] == length(automaton_edges) + 1 ||
        error("invalid CSR edge offsets")
    1 <= root_slot <= nstates ||
        throw(BoundsError(1:nstates, root_slot))

    slot_count = try
        Base.Checked.checked_mul(nstates, nlabels)
    catch err
        err isa OverflowError || rethrow()
        typemax(Int)
    end
    use_dense = slot_count <= max_dense_slots

    accumulator = use_dense ? Vector{C}(undef, slot_count) : C[]
    stamps = use_dense ? zeros(UInt32, slot_count) : UInt32[]
    active_targets = use_dense ? [Int[] for _ in 1:nlabels] : Vector{Vector{Int}}()
    sparse_groups = use_dense ? Vector{Dict{Int,C}}() :
        [Dict{Int,C}() for _ in 1:nlabels]
    active_labels = Int[]
    scratch = Pair{Int,C}[]
    sizehint!(scratch, min(nstates, 256))
    epoch = UInt32(0)

    initial_key = pseq_weighted_state_key(Pair{Int,C}[root_slot => one(C)])
    state_keys = PSeqWeightedStateKey{C}[initial_key]
    state_ids_map = Dict{PSeqWeightedStateKey{C},Int}(initial_key => 1)
    trie_nodes = PSeqTrieNode{C}[]
    trie_edges = 0
    max_subset_width = 1

    cursor = 1
    while cursor <= length(state_keys)
        state_key = state_keys[cursor]
        max_subset_width = max(max_subset_width, length(state_key.entries))

        if epoch == typemax(UInt32)
            use_dense && fill!(stamps, 0)
            epoch = one(UInt32)
        else
            epoch += one(UInt32)
        end
        empty!(active_labels)

        terminal = zero(C)
        for state_entry in state_key.entries
            state_slot = state_entry.first
            state_coefficient = state_entry.second
            state_slot == terminal_slot && (terminal = state_coefficient)

            first_edge = @inbounds offsets[state_slot]
            last_edge = @inbounds offsets[state_slot + 1] - 1
            @inbounds for edge_index in first_edge:last_edge
                edge = automaton_edges[edge_index]
                contribution = pseq_coeff_mul(C, state_coefficient, edge.coefficient)
                iszero(contribution) && continue

                label_slot = edge.label_slot
                child_slot = edge.child_slot
                if use_dense
                    slot = (label_slot - 1) * nstates + child_slot
                    targets = active_targets[label_slot]
                    if stamps[slot] != epoch
                        was_empty = isempty(targets)
                        stamps[slot] = epoch
                        accumulator[slot] = contribution
                        push!(targets, child_slot)
                        was_empty && push!(active_labels, label_slot)
                    else
                        accumulator[slot] = pseq_coeff_add(
                            C, accumulator[slot], contribution,
                        )
                    end
                else
                    group = sparse_groups[label_slot]
                    if isempty(group)
                        push!(active_labels, label_slot)
                    end
                    old = get(group, child_slot, nothing)
                    if old === nothing
                        group[child_slot] = contribution
                    else
                        group[child_slot] = pseq_coeff_add(C, old, contribution)
                    end
                end
            end
        end

        sort!(active_labels)
        branches = PSeqTrieBranch{C}[]
        sizehint!(branches, length(active_labels))
        for label_slot in active_labels
            empty!(scratch)
            if use_dense
                targets = active_targets[label_slot]
                base = (label_slot - 1) * nstates
                @inbounds for child_slot in targets
                    value = accumulator[base + child_slot]
                    iszero(value) || push!(scratch, child_slot => value)
                end
                empty!(targets)
            else
                group = sparse_groups[label_slot]
                for (child_slot, value) in group
                    iszero(value) || push!(scratch, child_slot => value)
                end
                empty!(group)
            end

            scale, child_key = pseq_normalize_weighted_state(scratch)
            child_key === nothing && continue
            child_id = pseq_intern_weighted_state!(
                child_key, state_ids_map, state_keys,
            )
            push!(branches, PSeqTrieBranch{C}(
                label_ids[label_slot], scale, child_id,
            ))
        end

        trie_edges += length(branches)
        push!(trie_nodes, PSeqTrieNode{C}(terminal, branches))
        cursor += 1
    end

    result = (trie_nodes, 1, one(C), trie_edges, max_subset_width)
    if with_backend_stats
        return (result..., (
            storage=use_dense ? :dense_spa : :sparse_spa,
            accumulator_slots=use_dense ? slot_count : 0,
            csr_states=nstates,
            csr_edges=length(automaton_edges),
        ))
    end
    return result
end

function pseq_weighted_determinize_spa(
    graph::Dict{Int,Vector{PSeqAutomatonEdge{C}}},
    root_id::Int,
    ::Type{C};
    max_dense_slots::Int=8_000_000,
    with_backend_stats::Bool=false,
) where {C<:Integer}
    label_ids, offsets, automaton_edges, root_slot, terminal_slot =
        pseq_build_spa_csr(graph, root_id)
    return pseq_weighted_determinize_spa_csr(
        label_ids, offsets, automaton_edges, root_slot, terminal_slot, C;
        max_dense_slots, with_backend_stats,
    )
end

function pseq_weighted_determinize_spa(
    label_ids::Vector{Int},
    offsets::Vector{Int},
    automaton_edges::Vector{PSeqSPACsrEdge{C}},
    root_slot::Int,
    terminal_slot::Int,
    ::Type{C};
    max_dense_slots::Int=8_000_000,
    with_backend_stats::Bool=false,
) where {C<:Integer}
    return pseq_weighted_determinize_spa_csr(
        label_ids, offsets, automaton_edges, root_slot, terminal_slot, C;
        max_dense_slots, with_backend_stats,
    )
end

function pseq_weighted_determinize(
    graph::Dict{Int,Vector{PSeqAutomatonEdge{C}}},
    root_id::Int,
    ::Type{C};
    backend::Symbol=:spa,
    with_backend_stats::Bool=false,
) where {C<:Integer}
    if backend === :spa
        return pseq_weighted_determinize_spa(
            graph, root_id, C; with_backend_stats=with_backend_stats,
        )
    elseif backend === :dict
        result = pseq_weighted_determinize_dict(graph, root_id, C)
        if with_backend_stats
            return (result..., (
                storage=:nested_dict,
                accumulator_slots=0,
                csr_states=0,
                csr_edges=0,
            ))
        end
        return result
    end
    throw(ArgumentError("determinize backend must be :spa or :dict"))
end

mutable struct PSeqSolveFrame{C<:Integer}
    state_id::Int
    edges::Dict{PSeqEdgeKey,C}
    iterator_state::Int
    started::Bool
    current_edge::Union{Nothing,Pair{PSeqEdgeKey,C}}
    result::Dict{Int,C}
end

function pseq_start_frame(state_id::Int, pool::PSeqPool{T},
                          kernel::PSeqKernel{C},
                          workspace::PSeqTransitionWorkspace{C},
                          weights::Vector{T}) where {T,C}
    node = @inbounds pool.nodes[state_id]
    pseq_state_weights!(weights, pool, state_id)

    # pseq_transitions! reuses workspace.edges. A solve frame must own its
    # edge dictionary because its iterator remains live while descendants run.
    transitions = pseq_transitions!(
        workspace, weights, node.total, pool, kernel,
    )
    edges = copy(transitions)
    return PSeqSolveFrame{C}(
        state_id, edges, 0, false, nothing, Dict{Int,C}()
    )
end

function pseq_solve(root_id::Int, pool::PSeqPool{T},
                    kernel::PSeqKernel{C}) where {T,C}
    memo = Dict{Int,Dict{Int,C}}()
    memo[PSEQ_EMPTY_ID] = Dict{Int,C}(PSEQ_EMPTY_ID => one(C))
    root_id == PSEQ_EMPTY_ID && return memo[root_id], length(memo)

    transition_workspace = PSeqTransitionWorkspace(C)
    weights_buffer = T[]
    stack = PSeqSolveFrame{C}[
        pseq_start_frame(
            root_id, pool, kernel, transition_workspace, weights_buffer,
        )
    ]
    active = Set{Int}((root_id,))

    while !isempty(stack)
        frame = stack[end]

        if frame.current_edge === nothing
            item = frame.started ? iterate(frame.edges, frame.iterator_state) : iterate(frame.edges)
            if item === nothing
                filter!(pair -> !iszero(pair.second), frame.result)
                memo[frame.state_id] = frame.result
                delete!(active, frame.state_id)
                pop!(stack)
                continue
            end
            frame.current_edge = item[1]
            frame.iterator_state = item[2]
            frame.started = true
        end

        edge_pair = frame.current_edge::Pair{PSeqEdgeKey,C}
        edge_key = edge_pair.first
        child_id = edge_key.child_id

        if !haskey(memo, child_id)
            child_total = (@inbounds pool.nodes[child_id]).total
            parent_total = (@inbounds pool.nodes[frame.state_id]).total
            child_total < parent_total || error("recursive state measure did not decrease")
            child_id in active && error("cycle detected in persistent-state dependency graph")
            push!(active, child_id)
            push!(stack, pseq_start_frame(
                child_id, pool, kernel, transition_workspace, weights_buffer,
            ))
            continue
        end

        final_weight = @inbounds pool.values[edge_key.final_value_id]
        final_weight >= 2 || error("Drop1 produced a forbidden b_$final_weight term")
        edge_coefficient = edge_pair.second
        child_result = memo[child_id]

        for (child_word_id, child_coefficient) in child_result
            output_word_id = pseq_append_value_id!(pool, child_word_id, edge_key.final_value_id)
            pseq_accumulate_product!(frame.result, output_word_id,
                                     edge_coefficient, child_coefficient, 1)
        end

        frame.current_edge = nothing
    end

    return memo[root_id], length(memo)
end

function pseq_materialize_result(pool::PSeqPool,
                                 result_ids::Dict{Int,C}) where {C<:Integer}
    result = Dict{Tuple,BigInt}()
    sizehint!(result, length(result_ids))
    for (word_id, coefficient) in result_ids
        word = pseq_materialize_tuple(pool, word_id)
        result[word] = pseq_output_coefficient(C, coefficient)
    end
    return result
end

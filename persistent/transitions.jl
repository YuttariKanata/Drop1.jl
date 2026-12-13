mutable struct PSeqTransitionWorkspace{C<:Integer}
    layers::Vector{Dict{PSeqStateKey,C}}
    edges::Dict{PSeqEdgeKey,C}
end

PSeqTransitionWorkspace(::Type{C}) where {C<:Integer} =
    PSeqTransitionWorkspace(
        [Dict{PSeqStateKey,C}() for _ in 1:4],
        Dict{PSeqEdgeKey,C}(),
    )

function pseq_transitions!(workspace::PSeqTransitionWorkspace{C},
                           weights::Vector{T}, total_weight::T,
                           pool::PSeqPool{T},
                           kernel::PSeqKernel{C}) where {T<:Integer,C<:Integer}
    position_count = length(weights)
    layers = workspace.layers
    foreach(empty!, layers)
    layers[1][PSeqStateKey(PSEQ_EMPTY_ID, 0x00)] = one(C)
    edges = workspace.edges
    empty!(edges)
    one_value = one(T)
    zero_value = zero(T)

    for step in 0:position_count
        current_layer = layers[mod(step, 4) + 1]

        if step == position_count
            for (state_key, coefficient) in current_layer
                child_id = state_key.sequence_id
                child_node = @inbounds pool.nodes[child_id]
                final_weight = total_weight - child_node.total
                if child_node.depth < position_count || final_weight > zero_value
                    final_value_id = pseq_intern_value!(pool, final_weight)
                    edge_key = PSeqEdgeKey(child_id, final_value_id)
                    pseq_accumulate_borrowed!(edges, edge_key, coefficient)
                end
            end
            break
        end

        current_weight = @inbounds weights[step+1]
        if iseven(step)
            next_layer = layers[mod(step+1, 4) + 1]
            domino_layer = layers[mod(step+3, 4) + 1]

            for (state_key, coefficient) in current_layer
                iszero(coefficient) && continue
                child_id = state_key.sequence_id

                gap = if step == 0
                    zero_value
                else
                    child_node = @inbounds pool.nodes[child_id]
                    previous_digit = child_node.value_id == 0 ? zero_value :
                                     (@inbounds pool.values[child_node.value_id])
                    current_previous_weight = @inbounds weights[step]
                    current_previous_weight - previous_digit - convert(T, state_key.boundary_bit)
                end

                for child_digit in one_value:current_weight
                    remainder = current_weight - child_digit
                    largest_bit = remainder > zero_value ? 1 : 0
                    next_sequence_id = pseq_append_digit!(pool, child_id, child_digit)

                    for boundary_bit in 0:largest_bit
                        binomial_u = remainder - convert(T, boundary_bit)
                        factor = pseq_gamma_binomial!(kernel, gap, binomial_u)
                        sign = boundary_bit == 0 ? 1 : -1
                        next_key = PSeqStateKey(next_sequence_id, UInt8(boundary_bit))
                        pseq_accumulate_product!(next_layer, next_key, coefficient, factor, sign)
                    end
                end

                if step + 1 < position_count
                    odd_domino_u = current_weight - one_value
                    odd_factor = pseq_gamma_binomial!(kernel, gap, odd_domino_u)
                    odd_domino_coefficient = pseq_coefficient_product!(kernel, coefficient, odd_factor)

                    if step + 2 < position_count
                        even_domino_u = weights[step+2] - one_value
                        following_odd_weight = weights[step+3]
                        target_layer = domino_layer

                        for child_digit in one_value:following_odd_weight
                            remainder = following_odd_weight - child_digit
                            largest_bit = remainder > zero_value ? 1 : 0
                            next_sequence_id = pseq_append_digit!(pool, child_id, child_digit)

                            for boundary_bit in 0:largest_bit
                                binomial_u = remainder - convert(T, boundary_bit)
                                factor = pseq_gamma_binomial!(kernel, even_domino_u, binomial_u)
                                sign = boundary_bit == 0 ? 1 : -1
                                next_key = PSeqStateKey(next_sequence_id, UInt8(boundary_bit))
                                pseq_accumulate_product!(target_layer, next_key,
                                                          odd_domino_coefficient, factor, sign)
                            end
                        end
                    else
                        final_weight = total_weight - (@inbounds pool.nodes[child_id]).total
                        final_value_id = pseq_intern_value!(pool, final_weight)
                        edge_key = PSeqEdgeKey(child_id, final_value_id)
                        pseq_accumulate_owned!(edges, edge_key, odd_domino_coefficient)
                    end
                end
            end
        else
            next_layer = layers[mod(step+1, 4) + 1]
            domino_layer = layers[mod(step+2, 4) + 1]

            for (state_key, coefficient) in current_layer
                iszero(coefficient) && continue
                child_id = state_key.sequence_id
                previous_bit = state_key.boundary_bit

                for child_digit in one_value:current_weight
                    remainder = current_weight - child_digit
                    largest_bit = (previous_bit == 0x01 || remainder == zero_value) ? 0 : 1
                    next_sequence_id = pseq_append_digit!(pool, child_id, child_digit)

                    for boundary_bit in 0:largest_bit
                        sign = boundary_bit == 0 ? 1 : -1
                        next_key = PSeqStateKey(next_sequence_id, UInt8(boundary_bit))
                        pseq_accumulate_signed!(next_layer, next_key, coefficient, sign)
                    end
                end

                if step + 1 < position_count
                    even_domino_u = current_weight - one_value
                    odd_domino_u = weights[step+2] - one_value
                    factor = pseq_gamma_binomial!(kernel, even_domino_u, odd_domino_u)
                    pseq_accumulate_product!(domino_layer, state_key, coefficient, factor, -1)
                end
            end
        end

        empty!(current_layer)
    end

    filter!(pair -> !iszero(pair.second), edges)
    return edges
end


# Convenience wrapper for callers that need an independently-owned result.
function pseq_transitions(weights::Vector{T}, total_weight::T,
                          pool::PSeqPool{T}, kernel::PSeqKernel{C}) where {T<:Integer,C<:Integer}
    workspace = PSeqTransitionWorkspace(C)
    return pseq_transitions!(workspace, weights, total_weight, pool, kernel)
end

mutable struct PSeqTransitionLayer{C<:Integer}
    values::Vector{C}
    stamps::Vector{UInt32}
    touched::Vector{Int}
    epoch::UInt32
end

PSeqTransitionLayer(::Type{C}) where {C<:Integer} =
    PSeqTransitionLayer{C}(C[], UInt32[], Int[], one(UInt32))

mutable struct PSeqTransitionWorkspace{C<:Integer}
    layers::Vector{PSeqTransitionLayer{C}}
    edges::Dict{PSeqEdgeKey,C}
    child_edges::Dict{Int,C}
end

PSeqTransitionWorkspace(::Type{C}) where {C<:Integer} =
    PSeqTransitionWorkspace(
        [PSeqTransitionLayer(C) for _ in 1:4],
        Dict{PSeqEdgeKey,C}(),
        Dict{Int,C}(),
    )

@inline pseq_transition_output_edges(
    workspace::PSeqTransitionWorkspace, ::Val{:labeled},
) = workspace.edges

@inline pseq_transition_output_edges(
    workspace::PSeqTransitionWorkspace, ::Val{:children},
) = workspace.child_edges

@inline function pseq_transition_emit_borrowed!(
    workspace::PSeqTransitionWorkspace,
    child_id::Int,
    final_weight::T,
    pool::PSeqPool{T},
    coefficient::C,
    ::Val{:labeled},
) where {T<:Integer,C<:Integer}
    final_value_id = pseq_intern_value!(pool, final_weight)
    pseq_accumulate_borrowed!(
        workspace.edges, PSeqEdgeKey(child_id, final_value_id), coefficient,
    )
    return nothing
end

@inline function pseq_transition_emit_borrowed!(
    workspace::PSeqTransitionWorkspace,
    child_id::Int,
    final_weight::T,
    pool::PSeqPool{T},
    coefficient::C,
    ::Val{:children},
) where {T<:Integer,C<:Integer}
    pseq_accumulate_borrowed!(workspace.child_edges, child_id, coefficient)
    return nothing
end

@inline function pseq_transition_emit_owned!(
    workspace::PSeqTransitionWorkspace,
    child_id::Int,
    final_weight::T,
    pool::PSeqPool{T},
    coefficient::C,
    ::Val{:labeled},
) where {T<:Integer,C<:Integer}
    final_value_id = pseq_intern_value!(pool, final_weight)
    pseq_accumulate_owned!(
        workspace.edges, PSeqEdgeKey(child_id, final_value_id), coefficient,
    )
    return nothing
end

@inline function pseq_transition_emit_owned!(
    workspace::PSeqTransitionWorkspace,
    child_id::Int,
    final_weight::T,
    pool::PSeqPool{T},
    coefficient::C,
    ::Val{:children},
) where {T<:Integer,C<:Integer}
    pseq_accumulate_owned!(workspace.child_edges, child_id, coefficient)
    return nothing
end

@inline function pseq_transition_slot(sequence_id::Int, boundary_bit::UInt8)
    Base.Checked.checked_add(
        Base.Checked.checked_mul(sequence_id - 1, 2),
        Int(boundary_bit) + 1,
    )
end

function pseq_transition_layer_ensure!(layer::PSeqTransitionLayer, slot::Int)
    old_capacity = length(layer.values)
    slot <= old_capacity && return nothing

    grown_capacity = old_capacity <= typemax(Int) ÷ 2 ?
        max(16, 2 * old_capacity) : slot
    new_capacity = max(slot, grown_capacity)
    resize!(layer.values, new_capacity)
    resize!(layer.stamps, new_capacity)

    @inbounds for i in (old_capacity + 1):new_capacity
        layer.stamps[i] = zero(UInt32)
    end
    return nothing
end

function pseq_transition_layer_reset!(layer::PSeqTransitionLayer)
    if layer.epoch == typemax(UInt32)
        fill!(layer.stamps, zero(UInt32))
        layer.epoch = one(UInt32)
    else
        layer.epoch += one(UInt32)
    end
    empty!(layer.touched)
    return nothing
end

@inline function pseq_transition_layer_slot!(
    layer::PSeqTransitionLayer,
    sequence_id::Int,
    boundary_bit::UInt8,
)
    slot = pseq_transition_slot(sequence_id, boundary_bit)
    pseq_transition_layer_ensure!(layer, slot)
    fresh = @inbounds layer.stamps[slot] != layer.epoch
    if fresh
        @inbounds layer.stamps[slot] = layer.epoch
        push!(layer.touched, slot)
    end
    return slot, fresh
end

@inline function pseq_transition_layer_accumulate_borrowed!(
    layer::PSeqTransitionLayer{C},
    sequence_id::Int,
    boundary_bit::UInt8,
    value::C,
) where {C<:Integer}
    slot, fresh = pseq_transition_layer_slot!(
        layer, sequence_id, boundary_bit,
    )
    if fresh
        if C === BigInt
            @inbounds layer.values[slot] = deepcopy(value)
        else
            @inbounds layer.values[slot] = value
        end
    elseif C === BigInt
        accumulator = @inbounds layer.values[slot]
        InPlace.add!(accumulator, accumulator, value)
    else
        @inbounds layer.values[slot] =
            Base.Checked.checked_add(layer.values[slot], value)
    end
    return nothing
end

@inline function pseq_transition_layer_accumulate_signed!(
    layer::PSeqTransitionLayer{C},
    sequence_id::Int,
    boundary_bit::UInt8,
    value::C,
    sign::Int,
) where {C<:Integer}
    (sign == 1 || sign == -1) ||
        throw(ArgumentError("sign must be ±1"))
    slot, fresh = pseq_transition_layer_slot!(
        layer, sequence_id, boundary_bit,
    )

    if C === BigInt
        if fresh
            owned = deepcopy(value)
            sign == -1 && InPlace.neg!(owned, owned)
            @inbounds layer.values[slot] = owned
        elseif sign == 1
            accumulator = @inbounds layer.values[slot]
            InPlace.add!(accumulator, accumulator, value)
        else
            accumulator = @inbounds layer.values[slot]
            InPlace.sub!(accumulator, accumulator, value)
        end
    else
        if fresh
            @inbounds layer.values[slot] = sign == 1 ? value :
                Base.Checked.checked_sub(zero(C), value)
        elseif sign == 1
            @inbounds layer.values[slot] =
                Base.Checked.checked_add(layer.values[slot], value)
        else
            @inbounds layer.values[slot] =
                Base.Checked.checked_sub(layer.values[slot], value)
        end
    end
    return nothing
end

@inline function pseq_transition_layer_accumulate_product!(
    layer::PSeqTransitionLayer{C},
    sequence_id::Int,
    boundary_bit::UInt8,
    x::C,
    y::C,
    sign::Int,
) where {C<:Integer}
    (sign == 1 || sign == -1) ||
        throw(ArgumentError("sign must be ±1"))
    slot, fresh = pseq_transition_layer_slot!(
        layer, sequence_id, boundary_bit,
    )

    if C === BigInt
        if fresh
            product = BigInt(0)
            InPlace.mul!(product, x, y)
            sign == -1 && InPlace.neg!(product, product)
            @inbounds layer.values[slot] = product
        elseif sign == 1
            accumulator = @inbounds layer.values[slot]
            InPlace.addmul!(accumulator, x, y)
        else
            accumulator = @inbounds layer.values[slot]
            InPlace.submul!(accumulator, x, y)
        end
    else
        product = C === Int128 ? pseq_checked_mul_int128(x, y) :
                  Base.Checked.checked_mul(x, y)
        if fresh
            @inbounds layer.values[slot] = sign == 1 ? product :
                Base.Checked.checked_sub(zero(C), product)
        elseif sign == 1
            @inbounds layer.values[slot] =
                Base.Checked.checked_add(layer.values[slot], product)
        else
            @inbounds layer.values[slot] =
                Base.Checked.checked_sub(layer.values[slot], product)
        end
    end
    return nothing
end

@inline function pseq_transition_sequence_id(slot::Int)
    ((slot - 1) >>> 1) + 1
end

@inline function pseq_transition_boundary_bit(slot::Int)
    UInt8((slot - 1) & 1)
end

@inline function pseq_transition_digit_limit(
    limit::T,
    pool::PSeqPool{T},
    child_id::Int,
    target_child_total::Union{Nothing,T},
) where {T<:Integer}
    target_child_total === nothing && return limit
    remaining = target_child_total - (@inbounds pool.nodes[child_id]).total
    return min(limit, remaining)
end

function pseq_transitions!(workspace::PSeqTransitionWorkspace{C},
                           weights::Vector{T}, total_weight::T,
                           pool::PSeqPool{T},
                           kernel::PSeqKernel{C};
                           filter_zeros::Bool=true,
                           target_final_weight::Union{Nothing,T}=nothing,
                           output::Val=Val(:labeled)) where {T<:Integer,C<:Integer}
    position_count = length(weights)
    layers = workspace.layers
    foreach(pseq_transition_layer_reset!, layers)
    pseq_transition_layer_accumulate_borrowed!(
        layers[1], PSEQ_EMPTY_ID, 0x00, one(C),
    )

    edges = pseq_transition_output_edges(workspace, output)
    empty!(edges)
    one_value = one(T)
    zero_value = zero(T)

    target_final_weight === nothing || target_final_weight >= convert(T, 2) ||
        throw(ArgumentError("target_final_weight must be at least 2"))
    target_child_total = target_final_weight === nothing ? nothing :
        total_weight - target_final_weight
    target_child_total === nothing || target_child_total >= zero_value ||
        return edges

    for step in 0:position_count
        current_layer = layers[mod(step, 4) + 1]

        if step == position_count
            for slot in current_layer.touched
                child_id = pseq_transition_sequence_id(slot)
                coefficient = @inbounds current_layer.values[slot]
                child_node = @inbounds pool.nodes[child_id]
                final_weight = total_weight - child_node.total
                if (child_node.depth < position_count || final_weight > zero_value) &&
                   (target_final_weight === nothing || final_weight == target_final_weight)
                    pseq_transition_emit_borrowed!(
                        workspace, child_id, final_weight, pool, coefficient, output,
                    )
                end
            end
            break
        end

        current_weight = @inbounds weights[step+1]
        if iseven(step)
            next_layer = layers[mod(step+1, 4) + 1]
            domino_layer = layers[mod(step+3, 4) + 1]

            for slot in current_layer.touched
                coefficient = @inbounds current_layer.values[slot]
                iszero(coefficient) && continue
                child_id = pseq_transition_sequence_id(slot)
                boundary_bit = pseq_transition_boundary_bit(slot)

                gap = if step == 0
                    zero_value
                else
                    child_node = @inbounds pool.nodes[child_id]
                    previous_digit = child_node.value_id == 0 ? zero_value :
                                     (@inbounds pool.values[child_node.value_id])
                    current_previous_weight = @inbounds weights[step]
                    current_previous_weight - previous_digit - convert(T, boundary_bit)
                end

                for child_digit in one_value:pseq_transition_digit_limit(
                        current_weight, pool, child_id, target_child_total,
                    )
                    remainder = current_weight - child_digit
                    largest_bit = remainder > zero_value ? 1 : 0
                    next_sequence_id = pseq_append_digit!(pool, child_id, child_digit)

                    for next_boundary_bit in 0:largest_bit
                        binomial_u = remainder - convert(T, next_boundary_bit)
                        factor = pseq_gamma_binomial!(kernel, gap, binomial_u)
                        sign = next_boundary_bit == 0 ? 1 : -1
                        pseq_transition_layer_accumulate_product!(
                            next_layer, next_sequence_id,
                            UInt8(next_boundary_bit), coefficient, factor, sign,
                        )
                    end
                end

                if step + 1 < position_count
                    odd_domino_u = current_weight - one_value
                    odd_factor = pseq_gamma_binomial!(kernel, gap, odd_domino_u)
                    odd_domino_coefficient = pseq_coefficient_product!(
                        kernel, coefficient, odd_factor,
                    )

                    if step + 2 < position_count
                        even_domino_u = weights[step+2] - one_value
                        following_odd_weight = weights[step+3]
                        target_layer = domino_layer

                        for child_digit in one_value:pseq_transition_digit_limit(
                                following_odd_weight, pool, child_id, target_child_total,
                            )
                            remainder = following_odd_weight - child_digit
                            largest_bit = remainder > zero_value ? 1 : 0
                            next_sequence_id = pseq_append_digit!(pool, child_id, child_digit)

                            for next_boundary_bit in 0:largest_bit
                                binomial_u = remainder - convert(T, next_boundary_bit)
                                factor = pseq_gamma_binomial!(kernel, even_domino_u, binomial_u)
                                sign = next_boundary_bit == 0 ? 1 : -1
                                pseq_transition_layer_accumulate_product!(
                                    target_layer, next_sequence_id,
                                    UInt8(next_boundary_bit),
                                    odd_domino_coefficient, factor, sign,
                                )
                            end
                        end
                    else
                        final_weight = total_weight - (@inbounds pool.nodes[child_id]).total
                        if target_final_weight === nothing ||
                           final_weight == target_final_weight
                            pseq_transition_emit_owned!(
                                workspace, child_id, final_weight, pool,
                                odd_domino_coefficient, output,
                            )
                        end
                    end
                end
            end
        else
            next_layer = layers[mod(step+1, 4) + 1]
            domino_layer = layers[mod(step+2, 4) + 1]

            for slot in current_layer.touched
                coefficient = @inbounds current_layer.values[slot]
                iszero(coefficient) && continue
                child_id = pseq_transition_sequence_id(slot)
                previous_bit = pseq_transition_boundary_bit(slot)

                for child_digit in one_value:pseq_transition_digit_limit(
                        current_weight, pool, child_id, target_child_total,
                    )
                    remainder = current_weight - child_digit
                    largest_bit = (previous_bit == 0x01 || remainder == zero_value) ? 0 : 1
                    next_sequence_id = pseq_append_digit!(pool, child_id, child_digit)

                    for next_boundary_bit in 0:largest_bit
                        sign = next_boundary_bit == 0 ? 1 : -1
                        pseq_transition_layer_accumulate_signed!(
                            next_layer, next_sequence_id,
                            UInt8(next_boundary_bit), coefficient, sign,
                        )
                    end
                end

                if step + 1 < position_count
                    even_domino_u = current_weight - one_value
                    odd_domino_u = weights[step+2] - one_value
                    factor = pseq_gamma_binomial!(kernel, even_domino_u, odd_domino_u)
                    pseq_transition_layer_accumulate_product!(
                        domino_layer, child_id, previous_bit,
                        coefficient, factor, -1,
                    )
                end
            end
        end

        pseq_transition_layer_reset!(current_layer)
    end

    filter_zeros && filter!(pair -> !iszero(pair.second), edges)
    return edges
end


# Convenience wrapper for callers that need an independently-owned result.
function pseq_transitions(weights::Vector{T}, total_weight::T,
                          pool::PSeqPool{T}, kernel::PSeqKernel{C}) where {T<:Integer,C<:Integer}
    workspace = PSeqTransitionWorkspace(C)
    return pseq_transitions!(workspace, weights, total_weight, pool, kernel)
end

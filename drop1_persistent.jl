import InPlace

struct PSeqLink
    parent_id::Int
    value_id::Int
end

Base.isequal(a::PSeqLink, b::PSeqLink) =
    a.parent_id == b.parent_id && a.value_id == b.value_id
Base.hash(key::PSeqLink, h::UInt) = hash(key.value_id, hash(key.parent_id, h))

struct PSeqNode{T<:Integer}
    parent_id::Int
    value_id::Int
    depth::Int
    total::T
end

# Hash-consed append-only sequence pool.
# BigInt values in `values`, `value_ids`, and node totals are frozen after insertion.
mutable struct PSeqPool{T<:Integer}
    nodes::Vector{PSeqNode{T}}
    values::Vector{T}
    value_ids::Dict{T,Int}
    links::Dict{PSeqLink,Int}
    value_hits::Int
    value_misses::Int
    link_hits::Int
    link_misses::Int
end

function PSeqPool{T}() where {T<:Integer}
    zero_value = zero(T)
    nodes = PSeqNode{T}[PSeqNode{T}(0, 0, 0, zero_value)]
    return PSeqPool{T}(nodes, T[], Dict{T,Int}(), Dict{PSeqLink,Int}(), 0, 0, 0, 0)
end

PSeqPool() = PSeqPool{Int}()
const PSEQ_EMPTY_ID = 1

@inline pseq_freeze_value(::Type{BigInt}, value) = deepcopy(BigInt(value))
@inline pseq_freeze_value(::Type{T}, value) where {T<:Integer} = convert(T, value)
@inline pseq_copy_value(::Type{BigInt}, value::BigInt) = deepcopy(value)
@inline pseq_copy_value(::Type{T}, value::T) where {T<:Integer} = value

@inline function pseq_intern_value!(pool::PSeqPool{T}, raw_value::Integer)::Int where {T}
    value = convert(T, raw_value)
    value_id = get(pool.value_ids, value, 0)
    if value_id != 0
        pool.value_hits += 1
        return value_id
    end

    stored_value = pseq_freeze_value(T, value)
    value_id = length(pool.values) + 1
    push!(pool.values, stored_value)
    pool.value_ids[stored_value] = value_id
    pool.value_misses += 1
    return value_id
end

@inline pseq_add_total(::Type{BigInt}, x::BigInt, y::BigInt) = x + y
@inline pseq_add_total(::Type{Int}, x::Int, y::Int) = Base.Checked.checked_add(x, y)

@inline function pseq_append_value_id!(pool::PSeqPool{T}, parent_id::Int, value_id::Int)::Int where {T}
    1 <= parent_id <= length(pool.nodes) || throw(BoundsError(pool.nodes, parent_id))
    1 <= value_id <= length(pool.values) || throw(BoundsError(pool.values, value_id))

    key = PSeqLink(parent_id, value_id)
    node_id = get(pool.links, key, 0)
    if node_id != 0
        pool.link_hits += 1
        return node_id
    end

    parent = @inbounds pool.nodes[parent_id]
    value = @inbounds pool.values[value_id]
    total = pseq_add_total(T, parent.total, value)
    depth = parent.depth + 1
    node_id = length(pool.nodes) + 1

    push!(pool.nodes, PSeqNode{T}(parent_id, value_id, depth, total))
    pool.links[key] = node_id
    pool.link_misses += 1
    return node_id
end

@inline function pseq_append!(pool::PSeqPool, parent_id::Int, value::Integer)::Int
    value > 0 || throw(ArgumentError("sequence entries must be positive"))
    value_id = pseq_intern_value!(pool, value)
    return pseq_append_value_id!(pool, parent_id, value_id)
end

function pseq_intern_sequence!(pool::PSeqPool, values)::Int
    id = PSEQ_EMPTY_ID
    for value in values
        id = pseq_append!(pool, id, value)
    end
    return id
end

@inline pseq_length(pool::PSeqPool, id::Int) = (@inbounds pool.nodes[id]).depth
@inline function pseq_total(pool::PSeqPool{T}, id::Int) where {T}
    return pseq_copy_value(T, (@inbounds pool.nodes[id]).total)
end

function pseq_materialize_vector(pool::PSeqPool{T}, id::Int) where {T}
    1 <= id <= length(pool.nodes) || throw(BoundsError(pool.nodes, id))
    depth = (@inbounds pool.nodes[id]).depth
    output = Vector{T}(undef, depth)
    position = depth
    cursor = id

    while cursor != PSEQ_EMPTY_ID
        node = @inbounds pool.nodes[cursor]
        value = @inbounds pool.values[node.value_id]
        output[position] = pseq_copy_value(T, value)
        position -= 1
        cursor = node.parent_id
    end
    return output
end

pseq_materialize_tuple(pool::PSeqPool, id::Int) = Tuple(pseq_materialize_vector(pool, id))

function pseq_check_invariants(pool::PSeqPool{T}) where {T}
    length(pool.nodes) == length(pool.links) + 1 || return false
    length(pool.values) == length(pool.value_ids) || return false

    for (value_id, value) in enumerate(pool.values)
        get(pool.value_ids, value, 0) == value_id || return false
    end

    for node_id in 2:length(pool.nodes)
        node = @inbounds pool.nodes[node_id]
        1 <= node.parent_id < node_id || return false
        1 <= node.value_id <= length(pool.values) || return false
        parent = @inbounds pool.nodes[node.parent_id]
        value = @inbounds pool.values[node.value_id]
        node.depth == parent.depth + 1 || return false
        node.total == pseq_add_total(T, parent.total, value) || return false
        get(pool.links, PSeqLink(node.parent_id, node.value_id), 0) == node_id || return false
    end
    return true
end

function pseq_collect_positive(values, label::AbstractString)
    raw = collect(values)
    isempty(raw) && throw(ArgumentError("$label must not be empty"))

    total = BigInt(0)
    has_bigint = false
    for value in raw
        value isa Integer || throw(ArgumentError("$label entries must be integers"))
        value > 0 || throw(ArgumentError("$label entries must be positive"))
        total += BigInt(value)
        has_bigint |= value isa BigInt
    end

    T = has_bigint || total > typemax(Int) ? BigInt : Int
    converted = Vector{T}(undef, length(raw))
    for i in eachindex(raw)
        converted[i] = convert(T, raw[i])
    end
    return converted
end

function pseq_validate_c(c)
    weights = pseq_collect_positive(c, "c")
    iseven(length(weights)) || throw(ArgumentError("length(c) must be even"))
    return weights
end

function pseq_index_to_c(index)
    entries = pseq_collect_positive(index, "index")
    entries[end] >= 2 || throw(ArgumentError("the last index entry must be at least 2"))

    T = eltype(entries)
    weights = T[]
    sizehint!(weights, 2 * count(!=(1), entries))
    consecutive_ones = 0

    for entry in entries
        if entry == 1
            consecutive_ones += 1
        else
            push!(weights, convert(T, consecutive_ones + 1), entry - one(T))
            consecutive_ones = 0
        end
    end
    return weights
end

mutable struct PSeqKernel{T<:Integer}
    binomial_cache::Dict{Tuple{T,T},BigInt}
end

PSeqKernel(::Type{T}) where {T<:Integer} = PSeqKernel{T}(Dict{Tuple{T,T},BigInt}())

@inline function pseq_gamma_binomial!(kernel::PSeqKernel{T}, gap::T, u::T)::BigInt where {T}
    key = (gap, u)
    value = get(kernel.binomial_cache, key, nothing)
    if value === nothing
        value = binomial(BigInt(gap + u), BigInt(gap))
        kernel.binomial_cache[key] = value
    end
    return value
end

struct PSeqStateKey
    sequence_id::Int
    boundary_bit::UInt8
end

Base.isequal(a::PSeqStateKey, b::PSeqStateKey) =
    a.sequence_id == b.sequence_id && a.boundary_bit == b.boundary_bit
Base.hash(key::PSeqStateKey, h::UInt) = hash(key.boundary_bit, hash(key.sequence_id, h))

struct PSeqEdgeKey
    child_id::Int
    final_value_id::Int
end

Base.isequal(a::PSeqEdgeKey, b::PSeqEdgeKey) =
    a.child_id == b.child_id && a.final_value_id == b.final_value_id
Base.hash(key::PSeqEdgeKey, h::UInt) = hash(key.final_value_id, hash(key.child_id, h))

# `value` is borrowed and must remain unchanged; a new dictionary slot gets a deep copy.
@inline function pseq_accumulate_borrowed!(dict::Dict{K,BigInt}, key::K, value::BigInt)::Nothing where {K}
    accumulator = get(dict, key, nothing)
    if accumulator === nothing
        dict[key] = deepcopy(value)
    else
        InPlace.add!(accumulator, accumulator, value)
    end
    return nothing
end

# Ownership of `value` is transferred to `dict` when the key is new.
# The caller must not use or mutate `value` after this call.
@inline function pseq_accumulate_owned!(dict::Dict{K,BigInt}, key::K, value::BigInt)::Nothing where {K}
    accumulator = get(dict, key, nothing)
    if accumulator === nothing
        dict[key] = value
    else
        InPlace.add!(accumulator, accumulator, value)
    end
    return nothing
end

@inline function pseq_accumulate_signed!(dict::Dict{K,BigInt}, key::K,
                                         value::BigInt, sign::Int)::Nothing where {K}
    (sign == 1 || sign == -1) || throw(ArgumentError("sign must be ±1"))
    accumulator = get(dict, key, nothing)
    if accumulator === nothing
        owned = deepcopy(value)
        sign == -1 && InPlace.neg!(owned, owned)
        dict[key] = owned
    elseif sign == 1
        InPlace.add!(accumulator, accumulator, value)
    else
        InPlace.sub!(accumulator, accumulator, value)
    end
    return nothing
end

# `x` and `y` are borrowed read-only inputs. Only the dictionary accumulator is mutated.
@inline function pseq_accumulate_product!(dict::Dict{K,BigInt}, key::K,
                                          x::BigInt, y::BigInt, sign::Int)::Nothing where {K}
    (sign == 1 || sign == -1) || throw(ArgumentError("sign must be ±1"))
    accumulator = get(dict, key, nothing)
    if accumulator === nothing
        product = BigInt(0)
        InPlace.mul!(product, x, y)
        sign == -1 && InPlace.neg!(product, product)
        dict[key] = product
    elseif sign == 1
        InPlace.addmul!(accumulator, x, y)
    else
        InPlace.submul!(accumulator, x, y)
    end
    return nothing
end

function pseq_transitions(weights::Vector{T}, total_weight::T,
                          pool::PSeqPool{T}, kernel::PSeqKernel{T}) where {T<:Integer}
    position_count = length(weights)
    layers = [Dict{PSeqStateKey,BigInt}() for _ in 1:4]
    layers[1][PSeqStateKey(PSEQ_EMPTY_ID, 0x00)] = big(1)
    edges = Dict{PSeqEdgeKey,BigInt}()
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
                    next_sequence_id = pseq_append!(pool, child_id, child_digit)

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
                    odd_domino_coefficient = BigInt(0)
                    InPlace.mul!(odd_domino_coefficient, coefficient, odd_factor)

                    if step + 2 < position_count
                        even_domino_u = weights[step+2] - one_value
                        following_odd_weight = weights[step+3]
                        target_layer = domino_layer

                        for child_digit in one_value:following_odd_weight
                            remainder = following_odd_weight - child_digit
                            largest_bit = remainder > zero_value ? 1 : 0
                            next_sequence_id = pseq_append!(pool, child_id, child_digit)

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
                    next_sequence_id = pseq_append!(pool, child_id, child_digit)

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

mutable struct PSeqSolveFrame
    state_id::Int
    edges::Dict{PSeqEdgeKey,BigInt}
    iterator_state::Int
    started::Bool
    current_edge::Union{Nothing,Pair{PSeqEdgeKey,BigInt}}
    result::Dict{Int,BigInt}
end

function pseq_start_frame(state_id::Int, pool::PSeqPool{T}, kernel::PSeqKernel{T}) where {T}
    node = @inbounds pool.nodes[state_id]
    weights = Vector{T}(undef, node.depth)
    position = node.depth
    cursor = state_id

    while cursor != PSEQ_EMPTY_ID
        current = @inbounds pool.nodes[cursor]
        weights[position] = @inbounds pool.values[current.value_id]
        position -= 1
        cursor = current.parent_id
    end

    edges = pseq_transitions(weights, node.total, pool, kernel)
    return PSeqSolveFrame(state_id, edges, 0, false, nothing, Dict{Int,BigInt}())
end

function pseq_solve(root_id::Int, pool::PSeqPool{T}, kernel::PSeqKernel{T}) where {T}
    memo = Dict{Int,Dict{Int,BigInt}}()
    memo[PSEQ_EMPTY_ID] = Dict{Int,BigInt}(PSEQ_EMPTY_ID => big(1))
    root_id == PSEQ_EMPTY_ID && return memo[root_id], length(memo)

    stack = PSeqSolveFrame[pseq_start_frame(root_id, pool, kernel)]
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

        edge_pair = frame.current_edge::Pair{PSeqEdgeKey,BigInt}
        edge_key = edge_pair.first
        child_id = edge_key.child_id

        if !haskey(memo, child_id)
            child_total = (@inbounds pool.nodes[child_id]).total
            parent_total = (@inbounds pool.nodes[frame.state_id]).total
            child_total < parent_total || error("recursive state measure did not decrease")
            child_id in active && error("cycle detected in persistent-state dependency graph")
            push!(active, child_id)
            push!(stack, pseq_start_frame(child_id, pool, kernel))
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

function pseq_materialize_result(pool::PSeqPool, result_ids::Dict{Int,BigInt})
    result = Dict{Tuple,BigInt}()
    sizehint!(result, length(result_ids))
    for (word_id, coefficient) in result_ids
        word = pseq_materialize_tuple(pool, word_id)
        result[word] = coefficient
    end
    return result
end

function drop1_persistent_from_c(c; with_stats::Bool=false)
    weights = pseq_validate_c(c)
    pool = PSeqPool{eltype(weights)}()
    root_id = pseq_intern_sequence!(pool, weights)
    kernel = PSeqKernel(eltype(weights))
    result_ids, state_count = pseq_solve(root_id, pool, kernel)
    result = pseq_materialize_result(pool, result_ids)

    if !with_stats
        return result
    end

    stats = (
        states=state_count,
        sequence_nodes=length(pool.nodes) - 1,
        unique_integer_values=length(pool.values),
        value_intern_hits=pool.value_hits,
        value_intern_misses=pool.value_misses,
        sequence_intern_hits=pool.link_hits,
        sequence_intern_misses=pool.link_misses,
        binomial_cache_entries=length(kernel.binomial_cache),
        output_terms=length(result),
        max_output_depth=foldl(max, (length(word) for word in keys(result)); init=0),
        output_weight_check=all(word -> sum(word) == sum(weights), keys(result)),
    )
    return result, stats
end

drop1_persistent(index; kwargs...) = drop1_persistent_from_c(pseq_index_to_c(index); kwargs...)

function pseq_self_test()
    pool = PSeqPool{BigInt}()
    source = BigInt(10)^80 + 123
    a = pseq_append!(pool, PSEQ_EMPTY_ID, source)
    b = pseq_append!(pool, a, BigInt(300))
    @assert pseq_append!(pool, a, BigInt(300)) == b
    @assert pseq_materialize_tuple(pool, b) == (source, BigInt(300))

    InPlace.add!(source, source, BigInt(1))
    @assert pseq_materialize_tuple(pool, b) == (BigInt(10)^80 + 123, BigInt(300))

    materialized = pseq_materialize_vector(pool, b)
    InPlace.add!(materialized[1], materialized[1], BigInt(1))
    @assert pseq_materialize_tuple(pool, b) == (BigInt(10)^80 + 123, BigInt(300))

    deep_id = PSEQ_EMPTY_ID
    for i in 1:200
        deep_id = pseq_append!(pool, deep_id, BigInt(i + 300))
    end
    @assert pseq_length(pool, deep_id) == 200
    @assert length(pseq_materialize_tuple(pool, deep_id)) == 200
    @assert pseq_check_invariants(pool)

    known = (
        ((1, 1), Dict{Tuple,BigInt}((2,) => big(1))),
        ((2, 2), Dict{Tuple,BigInt}((4,) => big(1), (2, 2) => big(-1))),
        ((2, 3), Dict{Tuple,BigInt}((5,) => big(1), (2, 3) => big(-1), (3, 2) => big(-1))),
        ((2, 1, 2, 1), Dict{Tuple,BigInt}((3, 3) => big(1))),
        ((1, 1, 2, 2), Dict{Tuple,BigInt}((3, 3) => big(-1), (4, 2) => big(1), (2, 2, 2) => big(-2))),
        ((2, 2, 2, 2), Dict{Tuple,BigInt}(
            (2, 2, 2, 2) => big(5), (2, 2, 4) => big(1), (2, 4, 2) => big(1),
            (3, 3, 2) => big(4), (3, 5) => big(2), (4, 2, 2) => big(-3),
        )),
    )

    for (c, expected) in known
        @assert drop1_persistent_from_c(c) == expected
    end

    large_value_result = drop1_persistent_from_c((257, 1))
    @assert large_value_result == Dict{Tuple,BigInt}((258,) => big(1))

    big_input_result = drop1_persistent_from_c((BigInt(257), BigInt(1)))
    @assert big_input_result == Dict{Tuple,BigInt}((BigInt(258),) => big(1))

    deep_result = drop1_persistent_from_c(ntuple(_ -> 1, 128))
    @assert deep_result == Dict{Tuple,BigInt}(ntuple(_ -> 2, 64) => big(1))
    return true
end

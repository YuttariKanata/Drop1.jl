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
# Small positive values use direct-index caches; larger values use Dict fallbacks.
# BigInt values in `values`, `value_ids`, and node totals are frozen after insertion.
mutable struct PSeqPool{T<:Integer}
    nodes::Vector{PSeqNode{T}}
    values::Vector{T}
    value_ids::Dict{T,Int}
    links::Dict{PSeqLink,Int}
    small_value_ids::Vector{Int}
    small_links::Vector{Vector{Int}}
    collect_stats::Bool
    value_hits::Int
    value_misses::Int
    link_hits::Int
    link_misses::Int
end

function PSeqPool{T}(; small_value_limit::Integer=16,
                     collect_stats::Bool=false) where {T<:Integer}
    small_value_limit >= 0 || throw(ArgumentError("small_value_limit must be nonnegative"))
    limit = Int(min(small_value_limit, 16))
    zero_value = zero(T)
    nodes = PSeqNode{T}[PSeqNode{T}(0, 0, 0, zero_value)]
    small_value_ids = zeros(Int, limit)
    small_links = [zeros(Int, 1) for _ in 1:limit]
    return PSeqPool{T}(
        nodes, T[], Dict{T,Int}(), Dict{PSeqLink,Int}(),
        small_value_ids, small_links, collect_stats, 0, 0, 0, 0,
    )
end

PSeqPool(; kwargs...) = PSeqPool{Int}(; kwargs...)
const PSEQ_EMPTY_ID = 1

@inline pseq_freeze_value(::Type{BigInt}, value) = deepcopy(BigInt(value))
@inline pseq_freeze_value(::Type{T}, value) where {T<:Integer} = convert(T, value)
@inline pseq_copy_value(::Type{BigInt}, value::BigInt) = deepcopy(value)
@inline pseq_copy_value(::Type{T}, value::T) where {T<:Integer} = value

@inline function pseq_intern_value!(pool::PSeqPool{T}, raw_value::Integer)::Int where {T}
    value = convert(T, raw_value)
    small_digit = (value >= one(T) && value <= length(pool.small_value_ids)) ?
                  Int(value) : 0

    if small_digit != 0
        value_id = @inbounds pool.small_value_ids[small_digit]
        if value_id != 0
            pool.collect_stats && (pool.value_hits += 1)
            return value_id
        end
    end

    value_id = get(pool.value_ids, value, 0)
    if value_id != 0
        if small_digit != 0
            @inbounds pool.small_value_ids[small_digit] = value_id
        end
        pool.collect_stats && (pool.value_hits += 1)
        return value_id
    end

    stored_value = pseq_freeze_value(T, value)
    value_id = length(pool.values) + 1
    push!(pool.values, stored_value)
    pool.value_ids[stored_value] = value_id
    if small_digit != 0
        @inbounds pool.small_value_ids[small_digit] = value_id
    end
    pool.collect_stats && (pool.value_misses += 1)
    return value_id
end

@inline pseq_add_total(::Type{BigInt}, x::BigInt, y::BigInt) = x + y
@inline pseq_add_total(::Type{Int}, x::Int, y::Int) = Base.Checked.checked_add(x, y)

@inline function pseq_create_link!(pool::PSeqPool{T}, parent_id::Int,
                                   value_id::Int, key::PSeqLink)::Int where {T}
    parent = @inbounds pool.nodes[parent_id]
    value = @inbounds pool.values[value_id]
    total = pseq_add_total(T, parent.total, value)
    depth = parent.depth + 1
    node_id = length(pool.nodes) + 1

    push!(pool.nodes, PSeqNode{T}(parent_id, value_id, depth, total))
    for links_for_value in pool.small_links
        push!(links_for_value, 0)
    end
    pool.links[key] = node_id
    pool.collect_stats && (pool.link_misses += 1)
    return node_id
end

@inline function pseq_append_small_value_id!(pool::PSeqPool, parent_id::Int,
                                             value_id::Int, digit::Int)::Int
    cached_id = @inbounds pool.small_links[digit][parent_id]
    if cached_id != 0
        pool.collect_stats && (pool.link_hits += 1)
        return cached_id
    end

    key = PSeqLink(parent_id, value_id)
    node_id = get(pool.links, key, 0)
    if node_id != 0
        @inbounds pool.small_links[digit][parent_id] = node_id
        pool.collect_stats && (pool.link_hits += 1)
        return node_id
    end

    node_id = pseq_create_link!(pool, parent_id, value_id, key)
    @inbounds pool.small_links[digit][parent_id] = node_id
    return node_id
end

@inline function pseq_append_value_id!(pool::PSeqPool{T}, parent_id::Int,
                                       value_id::Int)::Int where {T}
    1 <= parent_id <= length(pool.nodes) || throw(BoundsError(pool.nodes, parent_id))
    1 <= value_id <= length(pool.values) || throw(BoundsError(pool.values, value_id))

    value = @inbounds pool.values[value_id]
    if value >= one(T) && value <= length(pool.small_links)
        return pseq_append_small_value_id!(pool, parent_id, value_id, Int(value))
    end

    key = PSeqLink(parent_id, value_id)
    node_id = get(pool.links, key, 0)
    if node_id != 0
        pool.collect_stats && (pool.link_hits += 1)
        return node_id
    end
    return pseq_create_link!(pool, parent_id, value_id, key)
end

@inline function pseq_append_digit!(pool::PSeqPool, parent_id::Int,
                                    digit::Integer)::Int
    if digit >= 1 && digit <= length(pool.small_value_ids)
        d = Int(digit)
        value_id = @inbounds pool.small_value_ids[d]
        if value_id == 0
            value_id = pseq_intern_value!(pool, digit)
        end
        return pseq_append_small_value_id!(pool, parent_id, value_id, d)
    end
    return pseq_append!(pool, parent_id, digit)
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
    all(length(links) == length(pool.nodes) for links in pool.small_links) || return false

    for (value_id, value) in enumerate(pool.values)
        get(pool.value_ids, value, 0) == value_id || return false
    end

    for digit in eachindex(pool.small_value_ids)
        value_id = @inbounds pool.small_value_ids[digit]
        value_id == 0 && continue
        1 <= value_id <= length(pool.values) || return false
        (@inbounds pool.values[value_id]) == digit || return false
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
        if value >= one(T) && value <= length(pool.small_links)
            digit = Int(value)
            (@inbounds pool.small_value_ids[digit]) == node.value_id || return false
            (@inbounds pool.small_links[digit][node.parent_id]) == node_id || return false
        end
    end
    return true
end

function pseq_collect_positive(values, label::AbstractString)
    raw = collect(values)
    isempty(raw) && throw(ArgumentError("$label must not be empty"))

    total = BigInt(0)
    for value in raw
        value isa Integer || throw(ArgumentError("$label entries must be integers"))
        value > 0 || throw(ArgumentError("$label entries must be positive"))
        total += BigInt(value)
    end

    # The internal storage type depends on the magnitude, not the input wrapper.
    # Small BigInt inputs therefore use the fast native-Int path.
    T = total <= typemax(Int) ? Int : BigInt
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

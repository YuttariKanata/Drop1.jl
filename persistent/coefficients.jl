mutable struct PSeqKernel
    # Cache keys are immutable native integers. Coefficients stay BigInt:
    # binomial values can overflow Int64 even when both arguments fit Int64.
    binomial_cache::Dict{Tuple{Int64,Int64},BigInt}
    big_binomial_fallbacks::Int
end

PSeqKernel(::Type{T}) where {T<:Integer} =
    PSeqKernel(Dict{Tuple{Int64,Int64},BigInt}(), 0)

# The returned cached BigInt is shared and must be treated as read-only.
# Accumulation helpers may read it as a factor, but never use it as the destination.
@inline function pseq_gamma_binomial!(kernel::PSeqKernel,
                                      gap::Integer, u::Integer)::BigInt
    (gap >= 0 && u >= 0) ||
        throw(ArgumentError("binomial arguments must be nonnegative"))

    if gap <= typemax(Int64) && u <= typemax(Int64)
        gap64 = Int64(gap)
        u64 = Int64(u)
        key = (gap64, u64)
        value = get(kernel.binomial_cache, key, nothing)

        if value === nothing
            # Convert before addition to avoid native-integer overflow.
            n = BigInt(gap64) + BigInt(u64)
            value = binomial(n, BigInt(gap64))
            kernel.binomial_cache[key] = value
        end
        return value
    end

    # Inputs outside Int64 are handled exactly but are not cached:
    # mutable BigInt values should not be used as long-lived Dict keys.
    kernel.big_binomial_fallbacks += 1
    gap_big = BigInt(gap)
    u_big = BigInt(u)
    return binomial(gap_big + u_big, gap_big)
end

struct PSeqStateKey
    sequence_id::Int
    boundary_bit::UInt8
end

Base.isequal(a::PSeqStateKey, b::PSeqStateKey) =
    a.sequence_id == b.sequence_id && a.boundary_bit == b.boundary_bit
Base.hash(key::PSeqStateKey, h::UInt) =
    hash(key.boundary_bit, hash(key.sequence_id, h))

struct PSeqEdgeKey
    child_id::Int
    final_value_id::Int
end

Base.isequal(a::PSeqEdgeKey, b::PSeqEdgeKey) =
    a.child_id == b.child_id && a.final_value_id == b.final_value_id
Base.hash(key::PSeqEdgeKey, h::UInt) =
    hash(key.final_value_id, hash(key.child_id, h))

# `value` is borrowed and must not be mutated by the caller.
# A fresh copy becomes owned by the destination dictionary on insertion.
@inline function pseq_accumulate_borrowed!(
    dict::Dict{K,BigInt}, key::K, value::BigInt
)::Nothing where {K}
    accumulator = get(dict, key, nothing)
    if accumulator === nothing
        dict[key] = deepcopy(value)
    else
        InPlace.add!(accumulator, accumulator, value)
    end
    return nothing
end

# Ownership of `value` transfers to `dict` only when the key is new.
# The caller must not use or mutate `value` after this call.
@inline function pseq_accumulate_owned!(
    dict::Dict{K,BigInt}, key::K, value::BigInt
)::Nothing where {K}
    accumulator = get(dict, key, nothing)
    if accumulator === nothing
        dict[key] = value
    else
        InPlace.add!(accumulator, accumulator, value)
    end
    return nothing
end

# `value` is borrowed. Only the destination accumulator is mutated.
@inline function pseq_accumulate_signed!(
    dict::Dict{K,BigInt}, key::K, value::BigInt, sign::Int
)::Nothing where {K}
    (sign == 1 || sign == -1) ||
        throw(ArgumentError("sign must be ±1"))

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

# `x` and `y` are borrowed read-only factors.
# Only the destination accumulator is mutated.
@inline function pseq_accumulate_product!(
    dict::Dict{K,BigInt}, key::K, x::BigInt, y::BigInt, sign::Int
)::Nothing where {K}
    (sign == 1 || sign == -1) ||
        throw(ArgumentError("sign must be ±1"))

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

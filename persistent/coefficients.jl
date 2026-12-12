const PSEQ_INT128_MAX_BIG = BigInt(typemax(Int128))

mutable struct PSeqKernel{C<:Integer}
    # Cache keys are immutable native integers. Coefficients use either Int128
    # for the fast path or BigInt for the exact fallback.
    binomial_cache::Dict{Tuple{Int64,Int64},C}
    big_binomial_fallbacks::Int
end

# Preserve the original constructor as the explicit BigInt kernel.
PSeqKernel(::Type{T}) where {T<:Integer} =
    PSeqKernel{BigInt}(Dict{Tuple{Int64,Int64},BigInt}(), 0)

PSeqKernel(::Type{T}, ::Type{BigInt}) where {T<:Integer} = PSeqKernel(T)
PSeqKernel(::Type{T}, ::Type{Int128}) where {T<:Integer} =
    PSeqKernel{Int128}(Dict{Tuple{Int64,Int64},Int128}(), 0)

@inline pseq_binomial_coefficient(::Type{BigInt}, value::BigInt) = value

@inline function pseq_binomial_coefficient(::Type{Int128}, value::BigInt)
    value <= PSEQ_INT128_MAX_BIG ||
        throw(OverflowError("Drop1 coefficient exceeds Int128"))
    return Int128(value)
end

# Cached factors are immutable from the solver's point of view. In particular,
# BigInt cache entries are only read, never used as an InPlace destination.
@inline function pseq_gamma_binomial!(kernel::PSeqKernel{C},
                                      gap::Integer, u::Integer)::C where {C}
    (gap >= 0 && u >= 0) ||
        throw(ArgumentError("binomial arguments must be nonnegative"))

    if gap <= typemax(Int64) && u <= typemax(Int64)
        gap64 = Int64(gap)
        u64 = Int64(u)
        key = (gap64, u64)
        value = get(kernel.binomial_cache, key, nothing)

        if value === nothing
            # Compute exactly once, then store in the selected coefficient type.
            n = BigInt(gap64) + BigInt(u64)
            value_big = binomial(n, BigInt(gap64))
            value = pseq_binomial_coefficient(C, value_big)
            kernel.binomial_cache[key] = value
        end
        return value
    end

    # Inputs outside Int64 are evaluated exactly but are not used as Dict keys.
    kernel.big_binomial_fallbacks += 1
    gap_big = BigInt(gap)
    u_big = BigInt(u)
    value_big = binomial(gap_big + u_big, gap_big)
    return pseq_binomial_coefficient(C, value_big)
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

# BigInt accumulation: value is borrowed and must not be mutated by the caller.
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

# BigInt ownership transfers to the dictionary only when the key is new.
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

# BigInt value is borrowed. Only the destination accumulator is mutated.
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

# BigInt factors are borrowed read-only; only the destination is mutated.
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

# Int128 variants keep coefficients as isbits values: no BigInt copies,
# GMP calls, or heap allocation for intermediate coefficient arithmetic.
@inline function pseq_accumulate_borrowed!(
    dict::Dict{K,Int128}, key::K, value::Int128
)::Nothing where {K}
    accumulator = get(dict, key, nothing)
    if accumulator === nothing
        dict[key] = value
    else
        dict[key] = Base.Checked.checked_add(accumulator, value)
    end
    return nothing
end

@inline function pseq_accumulate_owned!(
    dict::Dict{K,Int128}, key::K, value::Int128
)::Nothing where {K}
    accumulator = get(dict, key, nothing)
    if accumulator === nothing
        dict[key] = value
    else
        dict[key] = Base.Checked.checked_add(accumulator, value)
    end
    return nothing
end

@inline function pseq_accumulate_signed!(
    dict::Dict{K,Int128}, key::K, value::Int128, sign::Int
)::Nothing where {K}
    (sign == 1 || sign == -1) ||
        throw(ArgumentError("sign must be ±1"))

    accumulator = get(dict, key, nothing)
    if accumulator === nothing
        dict[key] = sign == 1 ? value : Base.Checked.checked_sub(Int128(0), value)
    elseif sign == 1
        dict[key] = Base.Checked.checked_add(accumulator, value)
    else
        dict[key] = Base.Checked.checked_sub(accumulator, value)
    end
    return nothing
end

@inline function pseq_accumulate_product!(
    dict::Dict{K,Int128}, key::K, x::Int128, y::Int128, sign::Int
)::Nothing where {K}
    (sign == 1 || sign == -1) ||
        throw(ArgumentError("sign must be ±1"))

    accumulator = get(dict, key, nothing)
    product = Base.Checked.checked_mul(x, y)

    if accumulator === nothing
        dict[key] = sign == 1 ? product : Base.Checked.checked_sub(Int128(0), product)
    elseif sign == 1
        dict[key] = Base.Checked.checked_add(accumulator, product)
    else
        dict[key] = Base.Checked.checked_sub(accumulator, product)
    end
    return nothing
end

@inline function pseq_coefficient_product!(
    kernel::PSeqKernel{BigInt}, x::BigInt, y::BigInt
)::BigInt
    product = BigInt(0)
    InPlace.mul!(product, x, y)
    return product
end

@inline pseq_coefficient_product!(
    ::PSeqKernel{Int128}, x::Int128, y::Int128
)::Int128 = Base.Checked.checked_mul(x, y)

@inline pseq_output_coefficient(::Type{BigInt}, value::BigInt) = deepcopy(value)
@inline pseq_output_coefficient(::Type{Int128}, value::Int128) = BigInt(value)

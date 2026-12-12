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

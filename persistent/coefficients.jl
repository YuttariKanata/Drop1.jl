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


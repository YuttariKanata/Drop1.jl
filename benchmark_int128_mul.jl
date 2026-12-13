using BenchmarkTools
using Random
using Statistics

if !isdefined(@__MODULE__, :pseq_checked_mul_int128)
    include(joinpath(@__DIR__, "drop1_persistent.jl"))
end

function pseq_mul_loop_checked(xs::Vector{Int128}, ys::Vector{Int128})
    accumulator = zero(UInt128)
    @inbounds for i in eachindex(xs, ys)
        product = Base.Checked.checked_mul(xs[i], ys[i])
        accumulator ⊻= reinterpret(UInt128, product)
    end
    return accumulator
end

function pseq_mul_loop_fast(xs::Vector{Int128}, ys::Vector{Int128})
    accumulator = zero(UInt128)
    @inbounds for i in eachindex(xs, ys)
        product = pseq_checked_mul_int128(xs[i], ys[i])
        accumulator ⊻= reinterpret(UInt128, product)
    end
    return accumulator
end

function benchmark_int128_mul(; n::Int=50_000, seed::Integer=0x128D09F)
    n > 0 || throw(ArgumentError("n must be positive"))
    rng = MersenneTwister(seed)
    xs = Vector{Int128}(undef, n)
    ys = Vector{Int128}(undef, n)

    for i in 1:n
        xmag = (UInt128(rand(rng, UInt32)) << 64) |
               UInt128(rand(rng, UInt64))
        ymag = UInt128(rand(rng, UInt32) & UInt32(0x7fffffff))
        x = Int128(xmag)
        y = Int128(ymag)
        isodd(rand(rng, UInt8)) && (x = -x)
        isodd(rand(rng, UInt8)) && (y = -y)
        xs[i] = x
        ys[i] = y
    end

    old_result = pseq_mul_loop_checked(xs, ys)
    new_result = pseq_mul_loop_fast(xs, ys)
    old_result == new_result || error("checked-multiplication benchmark mismatch")

    old_trial = @benchmark pseq_mul_loop_checked($xs, $ys) evals=1 samples=50 seconds=2
    new_trial = @benchmark pseq_mul_loop_fast($xs, $ys) evals=1 samples=50 seconds=2

    old_time = median(old_trial).time
    new_time = median(new_trial).time
    return (
        products=n,
        checked_median_seconds=old_time / 1.0e9,
        fast_median_seconds=new_time / 1.0e9,
        speedup=old_time / new_time,
        checked_allocations=median(old_trial).allocs,
        fast_allocations=median(new_trial).allocs,
    )
end

println("Int128 multiplication benchmark loaded.")
println("Run benchmark_int128_mul() after loading drop1_persistent.jl.")

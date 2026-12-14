using BenchmarkTools
using Drop1
using Profile
using Statistics

function main()
    m = parse(Int, get(ARGS, 1, "6"))
    sample_rate = parse(Float64, get(ARGS, 2, "0.01"))
    m >= 1 || error("m must be positive")
    0.0 < sample_rate <= 1.0 || error("sample_rate must lie in (0, 1]")

    index = Tuple(repeat([1, 3], m))
    mkpath("profile-results")

    # Compile and verify both implementations before measuring.
    ordinary_result = drop1_star(index)
    linear_result, linear_stats = drop1_star_linear(index; with_stats=true)
    ordinary_result == linear_result ||
        error("ordinary and linear outputs differ for m=$m")
    output_terms = length(linear_result)
    ordinary_result = nothing
    linear_result = nothing
    GC.gc()

    ordinary_trial = @benchmark drop1_star($index) samples=7 evals=1
    linear_trial = @benchmark drop1_star_linear($index) samples=7 evals=1
    ordinary_median = median(ordinary_trial)
    linear_median = median(linear_trial)

    open(joinpath("profile-results", "summary.txt"), "w") do io
        println(io, "Drop1 Star Linear Profile")
        println(io, "commit = ", get(ENV, "GITHUB_SHA", "local"))
        println(io, "runner_os = ", get(ENV, "RUNNER_OS", string(Sys.KERNEL)))
        println(io, "kernel = ", Sys.KERNEL)
        println(io, "architecture = ", Sys.ARCH)
        println(io, "julia_version = ", VERSION)
        println(io, "threads = ", Threads.nthreads())
        println(io, "m = ", m)
        println(io, "index = ", index)
        println(io, "sample_rate = ", sample_rate)
        println(io, "benchmark_samples = 7")
        println(io, "cpu_profile_repeats = 5")
        println(io, "output_terms = ", output_terms)
        println(io, "ordinary_median_ns = ", ordinary_median.time)
        println(io, "ordinary_memory_bytes = ", ordinary_median.memory)
        println(io, "linear_median_ns = ", linear_median.time)
        println(io, "linear_memory_bytes = ", linear_median.memory)
        println(io, "linear_over_ordinary = ", linear_median.time / ordinary_median.time)
        println(io, "linear_stats = ", linear_stats)
    end

    cpu_repeats = 5
    function write_cpu_profile(path, f)
        Profile.clear()
        Profile.@profile begin
            for _ in 1:cpu_repeats
                f()
            end
        end
        open(path, "w") do io
            Profile.print(io; format=:flat, sortedby=:count, C=true)
        end
    end

    function write_alloc_profile(path, f)
        Profile.Allocs.clear()
        Profile.Allocs.@profile sample_rate=sample_rate f()
        open(path, "w") do io
            Profile.Allocs.print(io; format=:flat, sortedby=:count)
        end
    end

    GC.gc()
    write_cpu_profile(
        joinpath("profile-results", "ordinary_cpu.txt"),
        () -> drop1_star(index),
    )
    GC.gc()
    write_cpu_profile(
        joinpath("profile-results", "linear_cpu.txt"),
        () -> drop1_star_linear(index),
    )
    GC.gc()
    write_alloc_profile(
        joinpath("profile-results", "ordinary_alloc.txt"),
        () -> drop1_star(index),
    )
    GC.gc()
    write_alloc_profile(
        joinpath("profile-results", "linear_alloc.txt"),
        () -> drop1_star_linear(index),
    )

    println("Profile results written to profile-results/")
    println("m=$m, sample_rate=$sample_rate")
    println("ordinary median: ", round(ordinary_median.time / 1e6; digits=3), " ms")
    println("linear median: ", round(linear_median.time / 1e6; digits=3), " ms")
end

main()

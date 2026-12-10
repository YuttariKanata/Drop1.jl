using Combinatorics
using BenchmarkTools
using Dates
using Printf
using Statistics

# Load the implementation only when it has not already been loaded in this REPL.
if !isdefined(@__MODULE__, :drop1)
    include(joinpath(@__DIR__, "drop1_packed.jl"))
end

drop1_benchmark_index() = (3, 1, 4, 1, 1, 1, 1, 5, 1, 1, 3)

function admissible_indexes(n::Int)
    n >= 3 || throw(ArgumentError("n must be at least 3"))

    indexes = Tuple[]
    for partition in partitions(n)
        1 in partition || continue
        for permutation in multiset_permutations(partition, length(partition))
            permutation[end] >= 2 || continue
            push!(indexes, Tuple(permutation))
        end
    end
    sort!(indexes)
    return indexes
end

function run_drop1_batch(indexes)
    for index in indexes
        drop1(index)
    end
    return nothing
end

seconds_string(time_ns::Real) = @sprintf("%.6f s", time_ns / 1.0e9)
mib_string(bytes::Integer) = @sprintf("%.2f MiB", bytes / 2.0^20)
gc_percent(stats) = 100 * stats.gc_time / max(stats.median_time, 1)
gc_percent_string(stats) = @sprintf("%.2f%%", gc_percent(stats))

function benchmark_summary(trial)
    low = minimum(trial)
    middle = median(trial)
    high = maximum(trial)

    return (
        minimum_time=low.time,
        median_time=middle.time,
        maximum_time=high.time,
        memory=middle.memory,
        allocations=middle.allocs,
        gc_time=middle.gctime,
    )
end

function append_benchmark_record!(;
    n::Int,
    index_count::Int,
    samples::Int,
    suite,
    fixed,
)
    path = joinpath(@__DIR__, "records.md")
    version = isdefined(@__MODULE__, :DROP1VER) ? getfield(@__MODULE__, :DROP1VER) : "unknown"
    suite_stats = benchmark_summary(suite)
    fixed_stats = benchmark_summary(fixed)
    timestamp = Dates.format(now(), dateformat"yyyy-mm-dd HH:MM:SS")

    open(path, "a") do io
        println(io, "\n## Benchmark: $timestamp")
        println(io)
        println(io, "- Drop1 version: `$(version)`")
        println(io, "- Julia: `$(VERSION)`")
        println(io, "- CPU: `$(Sys.CPU_NAME)`")
        println(io, "- Threads: `$(Threads.nthreads())`")
        println(io, "- BenchmarkTools samples: `$(samples)`; evaluations per sample: `1`")
        println(io)
        println(io, "### All admissible indexes, weight $n")
        println(io)
        println(io, "- Number of indexes: **$index_count**")
        println(io, "- Minimum / median / maximum: $(seconds_string(suite_stats.minimum_time)) / $(seconds_string(suite_stats.median_time)) / $(seconds_string(suite_stats.maximum_time))")
        println(io, "- Median allocated memory: $(mib_string(suite_stats.memory))")
        println(io, "- Median allocations: $(suite_stats.allocations)")
        println(io, "- Median GC time: $(seconds_string(suite_stats.gc_time)) ($(gc_percent_string(suite_stats)))")
        println(io)
        println(io, "### Fixed baseline index")
        println(io)
        println(io, "```julia")
        println(io, drop1_benchmark_index())
        println(io, "```")
        println(io)
        println(io, "- Minimum / median / maximum: $(seconds_string(fixed_stats.minimum_time)) / $(seconds_string(fixed_stats.median_time)) / $(seconds_string(fixed_stats.maximum_time))")
        println(io, "- Median allocated memory: $(mib_string(fixed_stats.memory))")
        println(io, "- Median allocations: $(fixed_stats.allocations)")
        println(io, "- Median GC time: $(seconds_string(fixed_stats.gc_time)) ($(gc_percent_string(fixed_stats)))")
    end

    return path
end

function bench_all10(; n::Int=12, samples::Int=3)
    samples >= 1 || throw(ArgumentError("samples must be positive"))

    indexes = admissible_indexes(n)
    isempty(indexes) && throw(ArgumentError("no admissible indexes found for n=$n"))

    println("Drop1 benchmark")
    println("  admissible indexes: $n (weight), $(length(indexes)) cases")
    println("  fixed baseline: $(drop1_benchmark_index())")
    println("  warm-up: running all cases once...")

    # Compile all tuple-length specializations before measuring.
    run_drop1_batch(indexes)
    drop1(drop1_benchmark_index())
    GC.gc()

    println("  measuring the full admissible-index set...")
    suite_benchmark = @benchmarkable run_drop1_batch($indexes)
    suite_trial = BenchmarkTools.run(suite_benchmark; samples=samples, evals=1)

    GC.gc()
    println("  measuring the fixed baseline...")
    fixed_index = drop1_benchmark_index()
    fixed_benchmark = @benchmarkable drop1($fixed_index)
    fixed_trial = BenchmarkTools.run(fixed_benchmark; samples=samples, evals=1)

    record_path = append_benchmark_record!(;
        n=n,
        index_count=length(indexes),
        samples=samples,
        suite=suite_trial,
        fixed=fixed_trial,
    )

    suite_stats = benchmark_summary(suite_trial)
    fixed_stats = benchmark_summary(fixed_trial)

    println()
    println("All admissible indexes:")
    println("  median:      $(seconds_string(suite_stats.median_time))")
    println("  memory:      $(mib_string(suite_stats.memory))")
    println("  allocations: $(suite_stats.allocations)")
    println("  GC:          $(gc_percent_string(suite_stats))")
    println("Fixed baseline:")
    println("  median:      $(seconds_string(fixed_stats.median_time))")
    println("  memory:      $(mib_string(fixed_stats.memory))")
    println("  allocations: $(fixed_stats.allocations)")
    println("  GC:          $(gc_percent_string(fixed_stats))")
    println("Appended results to: $record_path")

    return nothing
end

# Including this file runs the default benchmark and appends its results to records.md.
bench_all10()

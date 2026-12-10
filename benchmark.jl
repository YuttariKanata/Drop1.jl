using Combinatorics
using BenchmarkTools
using Dates
using Printf
using Statistics

include("drop1_packed.jl")

drop1_benchmark_index() = (3, 1, 4, 1, 1, 1, 1, 5, 1, 1, 3)
global LAST_BENCHMARK_REPORT = nothing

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
    minimum_sample = minimum(trial)
    median_sample = median(trial)
    maximum_sample = maximum(trial)

    return (
        minimum_time=minimum_sample.time,
        median_time=median_sample.time,
        maximum_time=maximum_sample.time,
        memory=median_sample.memory,
        allocations=median_sample.allocs,
        gc_time=median_sample.gctime,
    )
end

function run_benchmark(; n::Int=12, samples::Int=3)
    samples >= 1 || throw(ArgumentError("samples must be positive"))

    indexes = admissible_indexes(n)
    isempty(indexes) && throw(ArgumentError("no admissible indexes found for n=$n"))

    println("Drop1 benchmark")
    println("  admissible indexes: weight $n, $(length(indexes)) cases")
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

    version = isdefined(@__MODULE__, :DROP1VER) ? getfield(@__MODULE__, :DROP1VER) : "unknown"

    return (
        timestamp=now(),
        version=version,
        julia_version=VERSION,
        cpu=Sys.CPU_NAME,
        threads=Threads.nthreads(),
        n=n,
        index_count=length(indexes),
        samples=samples,
        suite=suite_trial,
        fixed=fixed_trial,
    )
end

function print_benchmark_report(report)
    suite_stats = benchmark_summary(report.suite)
    fixed_stats = benchmark_summary(report.fixed)

    println()
    println("All admissible indexes (weight $(report.n), $(report.index_count) cases):")
    println("  minimum:    $(seconds_string(suite_stats.minimum_time))")
    println("  median:     $(seconds_string(suite_stats.median_time))")
    println("  maximum:    $(seconds_string(suite_stats.maximum_time))")
    println("  memory:     $(mib_string(suite_stats.memory))")
    println("  allocations: $(suite_stats.allocations)")
    println("  GC:         $(seconds_string(suite_stats.gc_time)) ($(gc_percent_string(suite_stats)))")

    println()
    println("Fixed baseline index $(drop1_benchmark_index()):")
    println("  minimum:    $(seconds_string(fixed_stats.minimum_time))")
    println("  median:     $(seconds_string(fixed_stats.median_time))")
    println("  maximum:    $(seconds_string(fixed_stats.maximum_time))")
    println("  memory:     $(mib_string(fixed_stats.memory))")
    println("  allocations: $(fixed_stats.allocations)")
    println("  GC:         $(seconds_string(fixed_stats.gc_time)) ($(gc_percent_string(fixed_stats)))")

    return nothing
end

"""Run the benchmark, print results, and keep them in LAST_BENCHMARK_REPORT.
This function does not write to records.md."""
function bench_all10(; n::Int=12, samples::Int=3)
    report = run_benchmark(; n=n, samples=samples)
    print_benchmark_report(report)
    global LAST_BENCHMARK_REPORT = report
    println()
    println("Results are only in this REPL. Run record_benchmark!() to append them to records.md.")
    return report
end

function append_benchmark_record!(report)
    path = joinpath(@__DIR__, "records.md")
    suite_stats = benchmark_summary(report.suite)
    fixed_stats = benchmark_summary(report.fixed)
    timestamp = Dates.format(report.timestamp, dateformat"yyyy-mm-dd HH:MM:SS")

    open(path, "a") do io
        println(io, "\n## Benchmark: $timestamp")
        println(io)
        println(io, "- Drop1 version: `$(report.version)`")
        println(io, "- Julia: `$(report.julia_version)`")
        println(io, "- CPU: `$(report.cpu)`")
        println(io, "- Threads: `$(report.threads)`")
        println(io, "- BenchmarkTools samples: `$(report.samples)`; evaluations per sample: `1`")
        println(io)
        println(io, "### All admissible indexes, weight $(report.n)")
        println(io)
        println(io, "- Number of indexes: **$(report.index_count)**")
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
        println(io)
    end

    return path
end

"""Append the most recent bench_all10() result to records.md.
No benchmark is rerun. Pass a report explicitly to record an older/custom run."""
function record_benchmark!(report=LAST_BENCHMARK_REPORT)
    report === nothing && throw(ArgumentError("No benchmark result is available. Run bench_all10() first."))
    path = append_benchmark_record!(report)
    println("Appended benchmark results to: $path")
    return path
end

# Including benchmark.jl runs the benchmark and prints to the REPL only.
# To append that result to records.md, call record_benchmark!() explicitly.
global LAST_BENCHMARK_REPORT = bench_all10()

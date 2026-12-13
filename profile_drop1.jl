# Profiling helpers for the persistent Drop1 implementation.
#
# Intended for the integrated Julia REPL in VS Code, where the Julia extension
# provides @profview and @profview_allocs.
#
# Usage:
#   include("profile_drop1.jl")
#   prof()                           # CPU flame graph, baseline index
#   alloc_prof()                     # allocation flame graph
#   prof_stress(warmup=false)        # CPU flame graph for index (1,3)^7
#   alloc_prof_stress(warmup=false)  # allocation flame graph for index (1,3)^7
#
# For a fresh Julia session, use warmup=true (the default for prof/alloc_prof)
# to keep compilation out of the profile. The stress case is expensive, so its
# helpers default to warmup=false to avoid running a 5-minute workload twice.
# If it has not been compiled in the current session, call
# prepare_prof!(; index=drop1_profile_stress_index()) first.

if !isdefined(@__MODULE__, :drop1_persistent)
    include(joinpath(@__DIR__, "drop1_persistent.jl"))
end

drop1_profile_default_index() =
    (3, 1, 4, 1, 1, 1, 1, 5, 1, 1, 3)

drop1_profile_stress_index() =
    ntuple(i -> isodd(i) ? 1 : 3, 16)

drop1_profile_stress_c() = ntuple(_ -> 2, 16)

function prepare_prof!(; index=drop1_profile_default_index())
    drop1_persistent(index)
    return nothing
end

function prepare_prof_c!(; c=(13, 13))
    drop1_persistent_from_c(c)
    return nothing
end

function prof(; index=drop1_profile_default_index(), warmup::Bool=true)
    warmup && prepare_prof!(; index)
    return @profview drop1_persistent(index; solver_backend=:reverse_trie)
end

function prof_c(; c=(13, 13), warmup::Bool=true)
    warmup && prepare_prof_c!(; c)
    return @profview drop1_persistent_from_c(c; solver_backend=:reverse_trie)
end

function alloc_prof(; index=drop1_profile_default_index(),
                    sample_rate::Float64=0.0001,
                    warmup::Bool=true)
    0.0 <= sample_rate <= 1.0 ||
        throw(ArgumentError("sample_rate must be between 0.0 and 1.0"))

    warmup && prepare_prof!(; index)
    return @profview_allocs drop1_persistent(index) sample_rate=sample_rate
end

function alloc_prof_c(; c=(13, 13),
                      sample_rate::Float64=0.0001,
                      warmup::Bool=true)
    0.0 <= sample_rate <= 1.0 ||
        throw(ArgumentError("sample_rate must be between 0.0 and 1.0"))

    warmup && prepare_prof_c!(; c)
    return @profview_allocs drop1_persistent_from_c(c) sample_rate=sample_rate
end

# The stress helpers intentionally default to warmup=false. If this is a new
# Julia session, set warmup=true to include compilation separately from profiling.
prof_stress(; warmup::Bool=false) =
    prof(; index=drop1_profile_stress_index(), warmup)

alloc_prof_stress(; sample_rate::Float64=0.0001, warmup::Bool=false) =
    alloc_prof(; index=drop1_profile_stress_index(), sample_rate, warmup)

println("Persistent Drop1 profiler helpers loaded.")
println("CPU: prof() / prof_c() / prof_stress()")
println("Allocations: alloc_prof() / alloc_prof_c() / alloc_prof_stress()")

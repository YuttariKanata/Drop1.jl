# This file is intended to be included from the Julia REPL started by the VS Code Julia extension.
# The VS Code extension provides @profview and @profview_allocs in that REPL.

if !isdefined(@__MODULE__, :drop1)
    include(joinpath(@__DIR__, "drop1_packed.jl"))
end

drop1_profile_index() = (3, 1, 4, 1, 1, 1, 1, 5, 1, 1, 3)

function prof(; index=drop1_profile_index())
    # Compile/warm up first so the profile focuses on runtime work.
    drop1(index)
    return @profview drop1(index)
end

function alloc_prof(; index=drop1_profile_index(), sample_rate::Float64=0.0013)
    0.0 <= sample_rate <= 1.0 ||
        throw(ArgumentError("sample_rate must be between 0.0 and 1.0"))

    # Compile/warm up first; increase sample_rate if too few allocations are shown.
    drop1(index)
    return @profview_allocs drop1(index) sample_rate=sample_rate
end

println("Drop1 profiler helpers loaded.")
println("Run prof() for CPU time or alloc_prof() for allocations.")

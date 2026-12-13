# Compatibility loader for the former include-based entry point.
# New projects should use: using Drop1
if !isdefined(@__MODULE__, :Drop1)
    include(joinpath(@__DIR__, "src", "Drop1.jl"))
end
using .Drop1

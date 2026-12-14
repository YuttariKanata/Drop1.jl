using Test
using Drop1

include("test_helpers.jl")
include("core.jl")
include("star.jl")
include("star_input_transitions.jl")
include("reverse_trie_stress.jl")

if "--slow" in ARGS
    include(joinpath("slow", "deep_representation.jl"))
    include(joinpath("slow", "full_equivalence.jl"))
end

println("\nDrop1 test suite passed.")

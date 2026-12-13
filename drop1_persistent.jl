# Public entry point for the persistent Drop1 implementation.
# Definitions are kept in focused files under persistent/.

import InPlace

include(joinpath(@__DIR__, "persistent", "sequence_pool.jl"))
include(joinpath(@__DIR__, "persistent", "coefficients.jl"))
include(joinpath(@__DIR__, "persistent", "transitions.jl"))
include(joinpath(@__DIR__, "persistent", "reverse_trie.jl"))
include(joinpath(@__DIR__, "persistent", "determinize_spa.jl"))
include(joinpath(@__DIR__, "persistent", "series_minimize.jl"))
include(joinpath(@__DIR__, "persistent", "solver.jl"))
include(joinpath(@__DIR__, "persistent", "api.jl"))
include(joinpath(@__DIR__, "persistent", "self_test.jl"))

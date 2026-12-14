module Drop1

import InPlace

include("sequence_pool.jl")
include("coefficients.jl")
include("transitions.jl")
include("reverse_trie.jl")
include("determinize_spa.jl")
include("series_minimize.jl")
include("solver.jl")
include("target_coefficient.jl")
include("matrix_target_coefficient.jl")
include("api.jl")
include("star.jl")
include("star_linear.jl")
include("star_linear_materialize.jl")
include("self_test.jl")

export drop1, drop1_from_c, show_drop1
export drop1_coefficient, drop1_coefficient_from_c
export drop1_star_reference, drop1_star_output_from_c, drop1_star, drop1_star_linear_diagnostics, drop1_star_linear

end # module Drop1

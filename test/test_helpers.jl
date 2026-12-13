using Test
using Random
using InPlace
using Drop1

# The core tests intentionally exercise private implementation invariants.
# Import those bindings into the test namespace without exporting them publicly.
for name in names(Drop1; all=true)
    symbol = String(name)
    if startswith(symbol, "pseq_") ||
       startswith(symbol, "PSeq") ||
       name === :PSEQ_EMPTY_ID
        @eval const $(name) = getfield(Drop1, $(QuoteNode(name)))
    end
end

if !isdefined(@__MODULE__, :Drop1Fast)
    include(joinpath(@__DIR__, "reference", "drop1_fast.jl"))
end

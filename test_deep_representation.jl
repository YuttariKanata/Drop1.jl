using Test

if !isdefined(@__MODULE__, :PSeqPool)
    include(joinpath(@__DIR__, "drop1_persistent.jl"))
end
if !isdefined(@__MODULE__, :Drop1Fast)
    include(joinpath(@__DIR__, "old_implement", "drop1_fast.jl"))
end

@testset "Deep representation limit regression: 128 ones" begin
    index = ntuple(_ -> 1, 128)

    actual = drop1_persistent_from_c(
        index;
        solver_backend=:reverse_trie,
        coefficient_backend=:int128,
    )
    expected = Dict{Tuple,BigInt}(ntuple(_ -> 2, 64) => big(1))

    @test actual == expected
    @test length(first(keys(actual))) == 64
    @test actual == Drop1Fast.drop1_from_c(index; backend=:tuple)
end

println("\nAll deep representation-limit tests passed.")

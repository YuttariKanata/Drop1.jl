using Test

if !isdefined(@__MODULE__, :drop1_persistent)
    include(joinpath(@__DIR__, "drop1_persistent.jl"))
end

# This is intentionally a long-running test (roughly 3-4 minutes on the
# reference machine). It compares every coefficient from both solver backends.
@testset "Full reverse-trie equivalence: (1,3)^8" begin
    index = ntuple(i -> isodd(i) ? 1 : 3, 16)
    all_twos = ntuple(_ -> 2, 16)

    reference = drop1_persistent(
        index;
        solver_backend=:dict,
        coefficient_backend=:int128,
    )
    @test length(reference) == 588_088

    GC.gc()
    candidate = drop1_persistent(
        index;
        solver_backend=:reverse_trie,
        coefficient_backend=:int128,
    )

    @test length(candidate) == 588_088
    @test candidate[all_twos] == big(19_391_512_145)
    @test reference == candidate

    println("All 588,088 coefficients agree.")
end

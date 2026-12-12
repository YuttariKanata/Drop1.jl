using Test

if !isdefined(@__MODULE__, :PSeqPool)
    include(joinpath(@__DIR__, "drop1_persistent.jl"))
end

@testset "Persistent Drop1 stress cases" begin
    # The explicit output itself is large; this is an output-cardinality test.
    many_terms = drop1_persistent_from_c((13, 13))
    @test length(many_terms) == 75_026
    @test all(word -> sum(word) == 26, keys(many_terms))
    @test all(word -> all(>=(2), word), keys(many_terms))

    # Coefficient-growth regression case reported for the alternating input.
    coefficient_input = (1, 3, 1, 3, 1, 3, 1, 3,
                         1, 3, 1, 3, 1, 3, 1, 3)
    all_twos = ntuple(_ -> 2, 16)
    expansion = drop1_persistent_from_c(coefficient_input)
    @test get(expansion, all_twos, big(0)) == big(19_391_512_145)
    @test all(word -> sum(word) == 32, keys(expansion))
end

println("\nAll persistent Drop1 stress tests passed.")

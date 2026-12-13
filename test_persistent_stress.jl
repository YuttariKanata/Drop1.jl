using Test

if !isdefined(@__MODULE__, :PSeqPool)
    include(joinpath(@__DIR__, "drop1_persistent.jl"))
end

@testset "Persistent Drop1 stress cases" begin
    # The explicit output itself is large; this is an output-cardinality test.
    many_terms = drop1_persistent_from_c(
        (13, 13);
        solver_backend=:reverse_trie,
        coefficient_backend=:int128,
    )
    @test length(many_terms) == 75_025
    @test all(word -> sum(word) == 26, keys(many_terms))
    @test all(word -> all(>=(2), word), keys(many_terms))

    # This regression input is an index, not a c-sequence.
    coefficient_index = (1, 3, 1, 3, 1, 3, 1, 3,
                         1, 3, 1, 3, 1, 3, 1, 3)
    expected_c = ntuple(_ -> 2, 16)
    @test Tuple(pseq_index_to_c(coefficient_index)) == expected_c

    all_twos = ntuple(_ -> 2, 16)
    expansion = drop1_persistent(
        coefficient_index;
        solver_backend=:reverse_trie,
        coefficient_backend=:int128,
    )
    @test get(expansion, all_twos, big(0)) == big(19_391_512_145)
    @test all(word -> sum(word) == 32, keys(expansion))
end

println("\nAll persistent Drop1 stress tests passed.")

using Test

if !isdefined(@__MODULE__, :PSeqPool)
    include(joinpath(@__DIR__, "drop1_persistent.jl"))
end

@testset "Weighted reverse-trie stress cases" begin
    many_terms, many_stats = drop1_persistent_from_c(
        (13, 13);
        solver_backend=:reverse_trie,
        with_stats=true,
    )
    @test length(many_terms) == 75_025
    @test all(word -> sum(word) == 26, keys(many_terms))
    @test all(word -> all(>=(2), word), keys(many_terms))
    @test many_stats.solver_backend == :reverse_trie
    @test many_stats.coefficient_backend == :int128
    @test many_stats.determinize_backend == :spa
    @test many_stats.determinize_storage == :dense_spa
    @test many_stats.trie_states <= many_stats.trie_states_before_minimization
    @test many_stats.trie_edges <= many_stats.trie_edges_before_minimization

    coefficient_index = ntuple(i -> isodd(i) ? 1 : 3, 16)
    all_twos = ntuple(_ -> 2, 16)
    expansion, coefficient_stats = drop1_persistent(
        coefficient_index;
        solver_backend=:reverse_trie,
        with_stats=true,
    )

    @test length(expansion) == 588_088
    @test expansion[all_twos] == big(19_391_512_145)
    @test all(word -> sum(word) == 32, keys(expansion))
    @test coefficient_stats.solver_backend == :reverse_trie
    @test coefficient_stats.coefficient_backend == :int128
    @test coefficient_stats.output_terms == 588_088
    @test coefficient_stats.determinize_backend == :spa
    @test coefficient_stats.determinize_storage == :dense_spa
    @test coefficient_stats.trie_states <= coefficient_stats.trie_states_before_minimization
    @test coefficient_stats.trie_edges <= coefficient_stats.trie_edges_before_minimization

    println("\n(c=(13,13)) reverse-trie stats: ", many_stats)
    println("\n(index=(1,3)^8) reverse-trie stats: ", coefficient_stats)
end

println("\nAll weighted reverse-trie stress tests passed.")

@testset "Star coarsening transform" begin
    @test Drop1.pseq_star_coarsenings((3, 1, 2)) ==
          [(3, 1, 2), (3, 3), (4, 2), (6,)]
    @test Drop1.pseq_star_coarsenings((big(3), big(1), big(2))) ==
          [(big(3), big(1), big(2)), (big(3), big(3)),
           (big(4), big(2)), (big(6),)]

    @test_throws ArgumentError drop1_star_reference(())
    @test_throws ArgumentError drop1_star_reference((2, 1))

    # Signed output coarsening:
    # D(2,2) = (4) - (2,2), hence D_star = 2*(4) - (2,2).
    @test drop1_star_output_from_c((2, 2)) ==
          Dict{Tuple,BigInt}(
              (4,) => big(2),
              (2, 2) => big(-1),
          )

    # D(2,3) = (5) - (2,3) - (3,2).
    @test drop1_star_output_from_c((2, 3)) ==
          Dict{Tuple,BigInt}(
              (5,) => big(3),
              (2, 3) => big(-1),
              (3, 2) => big(-1),
          )

    @test drop1_star_output_from_c(
        (2, 2); coefficient_backend=:bigint,
    ) == drop1_star_output_from_c((2, 2); coefficient_backend=:int128)

    minimized = drop1_star_output_from_c((2, 2, 2, 2))
    unminimized = drop1_star_output_from_c(
        (2, 2, 2, 2); minimize_trie=false,
    )
    @test minimized == unminimized

    _, stats = drop1_star_output_from_c((2, 2); with_stats=true)
    @test stats.states > 0
    @test stats.transition_edges > 0
    @test stats.trie_states > 0
    @test stats.output_terms == 2

    # Exhaustively compare the fused output transform with the slow signed
    # coarsening transform of the ordinary Drop1 result on small c inputs.
    for c in pseq_even_c_inputs(6)
        ordinary = drop1_from_c(c)
        expected = Dict{Tuple,BigInt}()
        for (word, coefficient) in ordinary
            for contracted in Drop1.pseq_star_coarsenings(word)
                sign = isodd(length(word) - length(contracted)) ? -1 : 1
                Drop1.pseq_accumulate_signed!(
                    expected, contracted, coefficient, sign,
                )
            end
        end
        filter!(pair -> !iszero(pair.second), expected)
        @test drop1_star_output_from_c(c) == expected
    end

    # The full reference performs the input star-sum as well. Cross-check it
    # against the independently fused output-side implementation.
    index = (3, 1, 2)
    expected = Dict{Tuple,BigInt}()
    for contracted_input in Drop1.pseq_star_coarsenings(index)
        c = Drop1.pseq_index_to_c(contracted_input)
        partial = drop1_star_output_from_c(c)
        for (word, coefficient) in partial
            Drop1.pseq_accumulate_borrowed!(expected, word, coefficient)
        end
    end
    filter!(pair -> !iszero(pair.second), expected)
    @test drop1_star_reference(index) == expected
end


@testset "Star input run-length DAG" begin
    examples = (
        (2,),
        (3, 1, 2),
        (1, 1, 2),
        (2, 1, 1, 2),
        (2, 2, 2, 2),
        (1, 1, 1, 2),
        (4, 1, 3, 1, 2),
    )

    for index in examples
        dag = Drop1.pseq_star_run_dag(index)
        actual = Drop1.pseq_star_run_dag_paths(dag)
        expected = [
            Tuple(Drop1.pseq_index_to_c(coarsened))
            for coarsened in Drop1.pseq_star_coarsenings(index)
        ]
        sort!(actual)
        sort!(expected)
        @test actual == expected
        @test length(actual) == 2^(length(index) - 1)
        @test all(sum(path) == sum(index) for path in actual)
        @test dag.edge_count == sum(length(node.edges) for node in dag.nodes)
    end

    for total in 3:9
        candidates = Tuple[]
        pseq_positive_compositions!(
            candidates, Int[], total,
            prefix -> prefix[end] >= 2,
        )
        for index in candidates
            dag = Drop1.pseq_star_run_dag(index)
            actual = Drop1.pseq_star_run_dag_paths(dag)
            expected = [
                Tuple(Drop1.pseq_index_to_c(coarsened))
                for coarsened in Drop1.pseq_star_coarsenings(index)
            ]
            sort!(actual)
            sort!(expected)
            @test actual == expected
        end
    end
end


@testset "Fused star input DAG and output determinization" begin
    examples = (
        (2,),
        (3, 1, 2),
        (1, 1, 2),
        (2, 1, 1, 2),
        (2, 2, 2, 2),
        (1, 1, 1, 2),
        (4, 1, 3, 1, 2),
        (2, 1, 3, 1, 1, 2),
    )

    for index in examples
        fused = drop1_star(index)
        reference = drop1_star_reference(index)
        @test fused == reference
        @test all(all(>=(2), term) for term in keys(fused))
        @test all(sum(term) == sum(index) for term in keys(fused))
    end

    for total in 3:8
        candidates = Tuple[]
        pseq_positive_compositions!(
            candidates, Int[], total,
            prefix -> prefix[end] >= 2,
        )
        for index in candidates
            @test drop1_star(index) == drop1_star_reference(index)
        end
    end

    _, stats = drop1_star((3, 1, 2); with_stats=true)
    @test stats.input_dag_states > 0
    @test stats.input_dag_edges > 0
    @test stats.root_transition_edges > 0
    @test stats.recursive_states > 0
    @test stats.trie_states > 0
    @test stats.determinize_storage == :star_sparse_spa
    @test stats.csr_states > 0
    @test stats.csr_edges > 0
    @test stats.determinize_processed_states > 0
    @test stats.max_active_width > 0
end


@testset "Known star Drop1 expansion" begin
    expected = Dict{Tuple,BigInt}(
        (6,) => big(-2),
        (3, 3) => big(3),
        (2, 4) => big(-1),
        (2, 2, 2) => big(1),
    )
    @test drop1_star((3, 1, 2)) == expected
    @test drop1_star(
        (3, 1, 2); coefficient_backend=:bigint,
    ) == drop1_star(
        (3, 1, 2); coefficient_backend=:int128,
    )
end


@testset "Star forward-space modular rank diagnostics" begin
    p = Int64(1_000_000_007)
    v1 = Drop1.pseq_weighted_state_key(
        Pair{Int,Int128}[1 => 1, 2 => 2],
    )
    v2 = Drop1.pseq_weighted_state_key(
        Pair{Int,Int128}[1 => 3, 2 => 6],
    )
    v3 = Drop1.pseq_weighted_state_key(
        Pair{Int,Int128}[2 => 1],
    )
    @test Drop1.pseq_star_sparse_mod_rank([v1, v2, v3], p) == 2
    @test_throws ArgumentError Drop1.pseq_star_validate_primes((9,))

    diagnostic = drop1_star_linear_diagnostics(
        (3, 1, 2); primes=(1_000_000_007, 1_000_000_009),
    )
    @test diagnostic.rank_kind == :forward_reachable_space
    @test diagnostic.determinized_states > 0
    @test sum(layer.states for layer in diagnostic.layers) ==
          diagnostic.determinized_states
    @test all(
        item.rank <= diagnostic.determinized_states
        for item in diagnostic.total_rank_by_prime
    )
    @test all(item.rank > 0 for item in diagnostic.total_rank_by_prime)
end

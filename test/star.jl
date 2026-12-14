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
    @test sum(pair.second for pair in diagnostic.nfa_layer_state_counts) ==
          diagnostic.nfa_states
    nfa_counts = Dict(diagnostic.nfa_layer_state_counts)
    @test all(
        layer.ambient_nfa_states == get(nfa_counts, layer.total_weight, 0)
        for layer in diagnostic.layers
    )
    @test all(
        item.rank <= diagnostic.determinized_states
        for item in diagnostic.total_rank_by_prime
    )
    @test all(item.rank > 0 for item in diagnostic.total_rank_by_prime)
end


@testset "Exact star forward-space rank certificate" begin
    v1 = Drop1.pseq_weighted_state_key(
        Pair{Int,Int128}[1 => 1, 2 => 2],
    )
    v2 = Drop1.pseq_weighted_state_key(
        Pair{Int,Int128}[1 => 3, 2 => 6],
    )
    v3 = Drop1.pseq_weighted_state_key(
        Pair{Int,Int128}[2 => 1],
    )
    v4 = Drop1.pseq_weighted_state_key(
        Pair{Int,Int128}[3 => 1],
    )

    rows = [v1, v2, v3]
    basis = Drop1.pseq_star_sparse_mod_basis(rows, Int64(1_000_000_007))
    @test basis.rank == 2
    check = Drop1.pseq_star_exact_span_check(
        rows, basis.basis_indices, basis.pivot_columns,
    )
    @test check.verified
    @test check.rank == 2

    independent_rows = [v1, v3, v4]
    independent_basis = Drop1.pseq_star_sparse_mod_basis(
        independent_rows, Int64(1_000_000_007),
    )
    check = Drop1.pseq_star_exact_span_check(
        independent_rows, [1, 2], [1, 2],
    )
    @test !check.verified
    @test independent_basis.rank == 3
    @test check.counterexample !== nothing

    diagnostic = drop1_star_linear_diagnostics(
        (3, 1, 2);
        primes=(1_000_000_007, 1_000_000_009),
        verify_exact=true,
    )
    @test diagnostic.exact_rank_verified
    @test diagnostic.exact_rank_total !== nothing
    @test all(layer.exact_span_verified for layer in diagnostic.layers)
    @test all(layer.ambient_nfa_states > 0 for layer in diagnostic.layers)
end



@testset "Direct star CSR construction" begin
    function csr_edge_map(csr)
        result = Dict{Tuple{Int,Int},Int128}()
        for source_slot in eachindex(csr.state_ids)
            source_id = csr.state_ids[source_slot]
            for edge_index in csr.offsets[source_slot]:(csr.offsets[source_slot + 1] - 1)
                edge = csr.edges[edge_index]
                key = (source_id, csr.state_ids[edge.child_slot])
                result[key] = get(result, key, Int128(0)) + edge.coefficient
            end
        end
        return result
    end

    for index in (
        (3, 1, 2),
        (2, 1, 1, 2),
        (2, 2, 2, 2),
        (4, 1, 3, 1, 2),
        (2, 1, 3, 1, 1, 2),
    )
        dag = Drop1.pseq_star_run_dag(index)
        total_weight = dag.prefix_weights[end]
        pool = Drop1.PSeqPool{Int}(;
            small_value_limit=Int(min(maximum(dag.prefix_weights[2:end]), 16)),
        )
        kernel = Drop1.PSeqKernel(Int, Int128)
        root_edges = Drop1.pseq_transitions_star_dag!(dag, pool, kernel)

        graph, graph_states, graph_edges =
            Drop1.pseq_build_star_input_automaton(
                root_edges, total_weight, pool, kernel,
            )
        graph_csr = Drop1.pseq_build_star_csr(
            graph, Drop1.PSEQ_STAR_VIRTUAL_ROOT_ID, pool;
            virtual_root_total=total_weight,
        )
        direct_csr, direct_states, direct_edges =
            Drop1.pseq_build_star_input_csr(
                root_edges, total_weight, pool, kernel,
            )

        lazy_nfa = Drop1.pseq_star_build_lazy_nfa(
            root_edges, total_weight, pool, kernel,
        )
        cursor = 1
        while cursor <= length(lazy_nfa.state_ids)
            Drop1.pseq_star_lazy_edges!(lazy_nfa, cursor, pool)
            cursor += 1
        end

        lazy_edge_map = Dict{Tuple{Int,Int},Int128}()
        for source_slot in eachindex(lazy_nfa.state_ids)
            source_id = lazy_nfa.state_ids[source_slot]
            for edge in lazy_nfa.outgoing[source_slot]
                key = (source_id, lazy_nfa.state_ids[edge.child_slot])
                lazy_edge_map[key] =
                    get(lazy_edge_map, key, Int128(0)) + edge.coefficient
            end
        end

        @test direct_states == graph_states == length(direct_csr.state_ids)
        @test direct_edges == graph_edges == length(direct_csr.edges)
        @test Set(direct_csr.state_ids) == Set(graph_csr.state_ids)
        @test csr_edge_map(direct_csr) == csr_edge_map(graph_csr)
        @test lazy_nfa.terminal_slot > 0
        @test length(lazy_nfa.state_ids) == graph_states
        @test lazy_nfa.edges_generated == graph_edges
        @test lazy_edge_map == csr_edge_map(graph_csr)

        graph_totals = Dict(zip(graph_csr.state_ids, graph_csr.state_totals))
        direct_totals = Dict(zip(direct_csr.state_ids, direct_csr.state_totals))
        lazy_totals = Dict(zip(lazy_nfa.state_ids, lazy_nfa.state_totals))
        @test direct_totals == graph_totals == lazy_totals
    end
end


@testset "Exact basis-compressed star weighted automaton" begin
    examples = (
        (3, 1, 2),
        (2, 1, 1, 2),
        (2, 2, 2, 2),
        (4, 1, 3, 1, 2),
        (2, 1, 3, 1, 1, 2),
    )

    for index in examples
        @test drop1_star_linear(index) == drop1_star(index)
        @test drop1_star_linear(
            index; coefficient_backend=:bigint,
        ) == drop1_star_linear(
            index; coefficient_backend=:int128,
        )
    end

    for total in 3:8
        candidates = Tuple[]
        pseq_positive_compositions!(
            candidates, Int[], total,
            prefix -> prefix[end] >= 2,
        )
        for index in candidates
            @test drop1_star_linear(index) == drop1_star(index)
        end
    end

    result, stats = drop1_star_linear((3, 1, 2); with_stats=true)
    @test result == drop1_star((3, 1, 2))
    @test stats.linear_states == stats.exact_rank
    @test stats.linear_states == 5
    @test stats.linear_edges > 0
    @test stats.basis_processed_states == stats.linear_states
    @test stats.output_terms == length(result)
    @test stats.rhs_edge_visits > 0
    @test stats.closure_edge_visits > 0
    @test stats.phase_times_ns.total > 0
    @test stats.nfa_states_expanded > 0
    @test stats.nfa_edges_generated >= stats.root_transition_edges
    @test stats.nfa_peak_cached_edges > 0
    @test stats.phase_times_ns.lazy_nfa_init > 0
    @test stats.phase_times_ns.lazy_transitions > 0
    @test stats.phase_times_ns.linear_basis > 0
    @test stats.phase_times_ns.materialize > 0
end


@testset "Incremental exact star row-space basis" begin
    layer = Drop1.PSeqStarLinearLayer(Int128)

    v1 = Drop1.pseq_weighted_state_key(
        Pair{Int,Int128}[1 => 1, 2 => 2],
    )
    v2 = Drop1.pseq_weighted_state_key(
        Pair{Int,Int128}[1 => 3, 2 => 6],
    )
    v3 = Drop1.pseq_weighted_state_key(
        Pair{Int,Int128}[2 => 1],
    )
    v4 = Drop1.pseq_weighted_state_key(
        Pair{Int,Int128}[1 => 5, 2 => 12],
    )
    v5 = Drop1.pseq_weighted_state_key(
        Pair{Int,Int128}[1 => 2, 2 => 5],
    )

    c1, new1 = Drop1.pseq_star_linear_layer_insert!(layer, v1, 1)
    c2, new2 = Drop1.pseq_star_linear_layer_insert!(layer, v2, 2)
    c3, new3 = Drop1.pseq_star_linear_layer_insert!(layer, v3, 3)
    c4, new4 = Drop1.pseq_star_linear_layer_insert!(layer, v4, 4)
    c5, new5 = Drop1.pseq_star_linear_layer_insert!(layer, v5, 5)

    @test new1
    @test !new2
    @test new3
    @test !new4
    @test !new5
    @test c1 == [1 => 1//1]
    @test c2 == [1 => 3//1]
    @test c3 == [2 => 1//1]
    @test c4 == [1 => 5//1, 2 => 2//1]
    @test c5 == [1 => 2//1, 2 => 1//1]
    @test length(layer.basis_keys) == 2

    # A non-unit determinant exercises the common-denominator inverse update.
    fractional_layer = Drop1.PSeqStarLinearLayer(Int128)
    f1 = Drop1.pseq_weighted_state_key(Pair{Int,Int128}[1 => 2])
    f2 = Drop1.pseq_weighted_state_key(
        Pair{Int,Int128}[1 => 1, 2 => 1],
    )
    f3 = Drop1.pseq_weighted_state_key(Pair{Int,Int128}[2 => 1])
    _, f1_new = Drop1.pseq_star_linear_layer_insert!(fractional_layer, f1, 1)
    _, f2_new = Drop1.pseq_star_linear_layer_insert!(fractional_layer, f2, 2)
    f3_coordinates, f3_new =
        Drop1.pseq_star_linear_layer_insert!(fractional_layer, f3, 3)

    @test f1_new
    @test f2_new
    @test !f3_new
    @test f3_coordinates == [1 => -1//2, 2 => 1//1]
    @test fractional_layer.inverse_denominator == 2
    @test fractional_layer.inverse_numerator == BigInt[1 -1; 0 2]

    # Keep the adjugate/determinant scale intact. The first two basis rows
    # produce A = 2I, whose adjugate and determinant share a factor 2.
    # Reducing that factor would make the next block update non-integral.
    determinant_layer = Drop1.PSeqStarLinearLayer(Int128)
    d1 = Drop1.pseq_weighted_state_key(
        Pair{Int,Int128}[1 => 2, 3 => 1],
    )
    d2 = Drop1.pseq_weighted_state_key(Pair{Int,Int128}[2 => 2])
    d3 = Drop1.pseq_weighted_state_key(
        Pair{Int,Int128}[1 => 1, 3 => 1],
    )
    _, d1_new = Drop1.pseq_star_linear_layer_insert!(determinant_layer, d1, 1)
    _, d2_new = Drop1.pseq_star_linear_layer_insert!(determinant_layer, d2, 2)
    @test d1_new
    @test d2_new
    @test determinant_layer.inverse_denominator == 4
    @test determinant_layer.inverse_numerator == BigInt[2 0; 0 2]

    d3_coordinates, d3_new =
        Drop1.pseq_star_linear_layer_insert!(determinant_layer, d3, 3)
    @test d3_new
    @test d3_coordinates == [3 => 1//1]
    @test determinant_layer.inverse_denominator == 2
    @test determinant_layer.inverse_numerator ==
          BigInt[2 0 -2; 0 1 0; -2 0 4]
end


@testset "DAG-DP star linear materializer" begin
    Q = Rational{BigInt}
    pool = Drop1.PSeqPool{Int}()
    label2 = Drop1.pseq_intern_value!(pool, 2)
    label4 = Drop1.pseq_intern_value!(pool, 4)

    # Two paths share the output word (2,), while a third-level path
    # contributes (4,2). This also exercises common-denominator scaling:
    # the second child has denominator 3 and the root branches have 1/2.
    nodes = Drop1.PSeqStarLinearNode[
        Drop1.PSeqStarLinearNode(
            zero(Q),
            Drop1.PSeqStarLinearBranch[
                Drop1.PSeqStarLinearBranch(label2, 2, BigInt(1) // BigInt(2)),
                Drop1.PSeqStarLinearBranch(label2, 3, BigInt(1) // BigInt(2)),
            ],
        ),
        Drop1.PSeqStarLinearNode(one(Q), Drop1.PSeqStarLinearBranch[]),
        Drop1.PSeqStarLinearNode(
            Q(3),
            Drop1.PSeqStarLinearBranch[
                Drop1.PSeqStarLinearBranch(label4, 4, -BigInt(1) // BigInt(3)),
            ],
        ),
        Drop1.PSeqStarLinearNode(Q(6), Drop1.PSeqStarLinearBranch[]),
    ]
    totals = [8, 6, 5, 3]
    root_ids = [1]
    root_weights = Q[one(Q)]

    actual, stats = Drop1.pseq_star_materialize_linear_automaton(
        pool, nodes, root_ids, root_weights, totals,
    )
    reference = Drop1.pseq_star_materialize_linear_automaton_paths(
        pool, nodes, root_ids, root_weights,
    )
    expected = Dict{Tuple,BigInt}(
        (2,) => big(2),
        (4, 2) => big(-1),
    )

    @test actual == expected
    @test actual == reference
    @test stats.dp_nodes_processed == 4
    @test stats.dp_term_updates > 0
    @test stats.dp_word_ids > 0
    @test stats.dp_peak_live_entries > 0

    # Contributions to the same word may cancel exactly.
    cancel_nodes = Drop1.PSeqStarLinearNode[
        Drop1.PSeqStarLinearNode(
            zero(Q),
            Drop1.PSeqStarLinearBranch[
                Drop1.PSeqStarLinearBranch(label2, 2, one(Q)),
                Drop1.PSeqStarLinearBranch(label2, 3, -one(Q)),
            ],
        ),
        Drop1.PSeqStarLinearNode(one(Q), Drop1.PSeqStarLinearBranch[]),
        Drop1.PSeqStarLinearNode(one(Q), Drop1.PSeqStarLinearBranch[]),
    ]
    cancelled, _ = Drop1.pseq_star_materialize_linear_automaton(
        pool, cancel_nodes, [1], root_weights, [4, 2, 2],
    )
    @test isempty(cancelled)
    @test cancelled == Drop1.pseq_star_materialize_linear_automaton_paths(
        pool, cancel_nodes, [1], root_weights,
    )
end

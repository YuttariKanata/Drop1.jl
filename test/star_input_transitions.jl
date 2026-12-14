

@testset "Input-DAG transitions equal coarsening sum" begin
    for index in (
        (2,),
        (3, 1, 2),
        (1, 1, 2),
        (2, 1, 1, 2),
        (2, 2, 2, 2),
        (4, 1, 3, 1, 2),
    )
        dag = Drop1.pseq_star_run_dag(index)
        actual_pool = Drop1.PSeqPool{Int}()
        actual_kernel = Drop1.PSeqKernel(Int, BigInt)
        actual_edges = Drop1.pseq_transitions_star_dag!(
            dag, actual_pool, actual_kernel,
        )
        actual = Dict{Tuple,BigInt}()
        for (edge, coefficient) in actual_edges
            word = Drop1.pseq_materialize_tuple(actual_pool, edge.child_id)
            final = actual_pool.values[edge.final_value_id]
            key = (word, final)
            Drop1.pseq_star_accumulate!(actual, key, coefficient, 1)
        end

        expected_pool = Drop1.PSeqPool{Int}()
        expected_kernel = Drop1.PSeqKernel(Int, BigInt)
        expected = Dict{Tuple,BigInt}()
        for coarsened in Drop1.pseq_star_coarsenings(index)
            c = Drop1.pseq_index_to_c(coarsened)
            edges = Drop1.pseq_transitions(
                c, sum(c), expected_pool, expected_kernel,
            )
            for (edge, coefficient) in edges
                word = Drop1.pseq_materialize_tuple(
                    expected_pool, edge.child_id,
                )
                final = expected_pool.values[edge.final_value_id]
                key = (word, final)
                Drop1.pseq_star_accumulate!(expected, key, coefficient, 1)
            end
        end
        filter!(pair -> !iszero(pair.second), actual)
        filter!(pair -> !iszero(pair.second), expected)
        @test actual == expected
    end
end

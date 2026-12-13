function pseq_self_test()
    pool = PSeqPool{BigInt}()
    source = BigInt(10)^80 + 123
    a = pseq_append!(pool, PSEQ_EMPTY_ID, source)
    b = pseq_append!(pool, a, BigInt(300))
    @assert pseq_append!(pool, a, BigInt(300)) == b
    @assert pseq_materialize_tuple(pool, b) == (source, BigInt(300))

    InPlace.add!(source, source, BigInt(1))
    @assert pseq_materialize_tuple(pool, b) == (BigInt(10)^80 + 123, BigInt(300))

    materialized = pseq_materialize_vector(pool, b)
    InPlace.add!(materialized[1], materialized[1], BigInt(1))
    @assert pseq_materialize_tuple(pool, b) == (BigInt(10)^80 + 123, BigInt(300))

    deep_id = PSEQ_EMPTY_ID
    for i in 1:200
        deep_id = pseq_append!(pool, deep_id, BigInt(i + 300))
    end
    @assert pseq_length(pool, deep_id) == 200
    @assert length(pseq_materialize_tuple(pool, deep_id)) == 200
    @assert pseq_check_invariants(pool)

    known = (
        ((1, 1), Dict{Tuple,BigInt}((2,) => big(1))),
        ((2, 2), Dict{Tuple,BigInt}((4,) => big(1), (2, 2) => big(-1))),
        ((2, 3), Dict{Tuple,BigInt}((5,) => big(1), (2, 3) => big(-1), (3, 2) => big(-1))),
        ((2, 1, 2, 1), Dict{Tuple,BigInt}((3, 3) => big(1))),
        ((1, 1, 2, 2), Dict{Tuple,BigInt}((3, 3) => big(-1), (4, 2) => big(1), (2, 2, 2) => big(-2))),
        ((2, 2, 2, 2), Dict{Tuple,BigInt}(
            (2, 2, 2, 2) => big(5), (2, 2, 4) => big(1), (2, 4, 2) => big(1),
            (3, 3, 2) => big(4), (3, 5) => big(2), (4, 2, 2) => big(-3),
        )),
    )

    for (c, expected) in known
        @assert drop1_persistent_from_c(c) == expected
    end

    large_value_result = drop1_persistent_from_c((257, 1))
    @assert large_value_result == Dict{Tuple,BigInt}((258,) => big(1))

    big_input_result = drop1_persistent_from_c((BigInt(257), BigInt(1)))
    @assert big_input_result == Dict{Tuple,BigInt}((BigInt(258),) => big(1))

    deep_result = drop1_persistent_from_c(ntuple(_ -> 1, 128))
    @assert deep_result == Dict{Tuple,BigInt}(ntuple(_ -> 2, 64) => big(1))
    return true
end

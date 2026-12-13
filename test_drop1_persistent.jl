using Test

if !isdefined(@__MODULE__, :PSeqPool)
    include(joinpath(@__DIR__, "drop1_persistent.jl"))
end
if !isdefined(@__MODULE__, :Drop1Fast)
    include(joinpath(@__DIR__, "old_implement", "drop1_fast.jl"))
end

function pseq_positive_compositions!(out::Vector{Tuple}, prefix::Vector{Int},
                                     remaining::Int, accept::F) where {F}
    if remaining == 0
        accept(prefix) && push!(out, Tuple(prefix))
        return nothing
    end
    for value in 1:remaining
        push!(prefix, value)
        pseq_positive_compositions!(out, prefix, remaining - value, accept)
        pop!(prefix)
    end
    return nothing
end

function pseq_even_c_inputs(max_total::Int)
    out = Tuple[]
    for total in 2:max_total
        pseq_positive_compositions!(out, Int[], total,
            prefix -> !isempty(prefix) && iseven(length(prefix)))
    end
    sort!(out)
    return out
end

function pseq_admissible_indexes(total::Int)
    out = Tuple[]
    pseq_positive_compositions!(out, Int[], total,
        prefix -> !isempty(prefix) && prefix[end] >= 2 && any(==(1), prefix))
    sort!(out)
    return out
end

@testset "Persistent sequence pool" begin
    pool = PSeqPool{BigInt}()
    source = BigInt(10)^100 + 77
    first_id = pseq_append!(pool, PSEQ_EMPTY_ID, source)
    second_id = pseq_append!(pool, first_id, BigInt(300))

    @test pseq_append!(pool, first_id, BigInt(300)) == second_id
    @test pseq_materialize_tuple(pool, second_id) == (source, BigInt(300))

    InPlace.add!(source, source, BigInt(1))
    @test pseq_materialize_tuple(pool, second_id) == (BigInt(10)^100 + 77, BigInt(300))

    copy_out = pseq_materialize_vector(pool, second_id)
    InPlace.add!(copy_out[1], copy_out[1], BigInt(1))
    @test pseq_materialize_tuple(pool, second_id) == (BigInt(10)^100 + 77, BigInt(300))

    deep_id = PSEQ_EMPTY_ID
    for i in 1:256
        deep_id = pseq_append!(pool, deep_id, BigInt(300 + i))
    end
    @test pseq_length(pool, deep_id) == 256
    @test length(pseq_materialize_tuple(pool, deep_id)) == 256
    @test pseq_check_invariants(pool)
end

@testset "Direct-index sequence append caches" begin
    pool = PSeqPool{Int}(; small_value_limit=2, collect_stats=true)
    root = PSEQ_EMPTY_ID

    first_id = pseq_append_digit!(pool, root, 2)
    @test pseq_append_digit!(pool, root, 2) == first_id
    @test pseq_append!(pool, root, 2) == first_id

    # Values outside the small cache retain the generic Dict path.
    large_id = pseq_append_digit!(pool, root, 300)
    @test pseq_append_digit!(pool, root, 300) == large_id
    @test pseq_materialize_tuple(pool, first_id) == (2,)
    @test pseq_materialize_tuple(pool, large_id) == (300,)
    @test pool.value_hits == 2
    @test pool.link_hits == 3
    @test pseq_check_invariants(pool)
end

@testset "Binomial cache representation and exactness" begin
    kernel = PSeqKernel(Int)
    @test typeof(kernel.binomial_cache) == Dict{Tuple{Int64,Int64},BigInt}

    # The coefficient itself exceeds Int64, although both arguments fit.
    coefficient = pseq_gamma_binomial!(kernel, 33, 34)
    @test coefficient == binomial(big(67), big(33))
    @test coefficient > typemax(Int64)
    @test length(kernel.binomial_cache) == 1

    # Cached BigInt factors are borrowed read-only by fused accumulation.
    factor_snapshot = deepcopy(coefficient)
    target = Dict{Int,BigInt}()
    pseq_accumulate_product!(target, 1, big(7), coefficient, 1)
    @test target[1] == 7 * coefficient
    @test coefficient == factor_snapshot

    # BigInt arguments that fit Int64 reuse the native cache.
    @test pseq_gamma_binomial!(kernel, big(33), big(34)) == coefficient
    @test length(kernel.binomial_cache) == 1
    @test kernel.big_binomial_fallbacks == 0

    # Truly out-of-range arguments use exact uncached BigInt arithmetic.
    large_gap = big(1) << 80
    @test pseq_gamma_binomial!(kernel, large_gap, big(1)) == large_gap + 1
    @test length(kernel.binomial_cache) == 1
    @test kernel.big_binomial_fallbacks == 1
end

@testset "Int128 coefficient fast path" begin
    kernel = PSeqKernel(Int, Int128)
    @test typeof(kernel.binomial_cache) == Dict{Tuple{Int64,Int64},Int128}

    factor = pseq_gamma_binomial!(kernel, 33, 34)
    @test factor == Int128(binomial(big(67), big(33)))
    @test length(kernel.binomial_cache) == 1

    target = Dict{Int,Int128}()
    pseq_accumulate_product!(target, 1, Int128(7), factor, 1)
    @test target[1] == 7 * factor
    pseq_accumulate_product!(target, 1, Int128(7), factor, -1)
    @test target[1] == 0

    pseq_accumulate_signed!(target, 2, Int128(12), -1)
    @test target[2] == -12
    pseq_accumulate_borrowed!(target, 2, Int128(5))
    @test target[2] == -7

    @test_throws OverflowError pseq_gamma_binomial!(kernel, 1000, 1000)
    @test_throws OverflowError pseq_accumulate_product!(
        target, 3, typemax(Int128), Int128(2), 1,
    )
    @test !haskey(target, 3)

    pseq_accumulate_owned!(target, 4, typemax(Int128))
    @test_throws OverflowError pseq_accumulate_signed!(target, 4, Int128(1), 1)
    @test target[4] == typemax(Int128)
end

@testset "Coefficient backend equivalence" begin
    cases = (
        (1, 1),
        (2, 2),
        (2, 3),
        (2, 2, 2, 2),
        (1, 2, 2, 3, 5, 4, 3, 2),
    )
    for c in cases
        fast = drop1_persistent_from_c(c; coefficient_backend=:int128)
        exact = drop1_persistent_from_c(c; coefficient_backend=:bigint)
        @test fast == exact
    end

    _, stats = drop1_persistent_from_c((2, 2, 2, 2); with_stats=true)
    @test stats.coefficient_backend == :int128
end

@testset "Weighted reverse-trie state normalization" begin
    left = Dict{Int,Int128}(1 => -6, 2 => 12, 3 => 0)
    right = Dict{Int,Int128}(1 => 3, 2 => -6)
    left_scale, left_key = pseq_normalize_weighted_state(left)
    right_scale, right_key = pseq_normalize_weighted_state(right)

    @test left_scale == -6
    @test right_scale == 3
    @test isequal(left_key, right_key)
    @test left_key.entries == [1 => Int128(1), 2 => Int128(-2)]

    big_left = Dict{Int,BigInt}(1 => big(-18), 2 => big(36))
    big_scale, big_key = pseq_normalize_weighted_state(big_left)
    @test big_scale == -18
    @test big_key.entries == [1 => big(1), 2 => big(-2)]

    result = drop1_persistent_from_c(
        (1, 2, 2, 3, 5, 4, 3, 2);
        solver_backend=:reverse_trie,
        coefficient_backend=:bigint,
    )
    reference = drop1_persistent_from_c((1, 2, 2, 3, 5, 4, 3, 2))
    @test result == reference

    _, stats = drop1_persistent_from_c(
        (2, 2, 2, 2);
        solver_backend=:reverse_trie,
        with_stats=true,
    )
    @test stats.solver_backend == :reverse_trie
    @test stats.coefficient_backend == :int128
    @test stats.trie_states > 0
    @test stats.trie_edges > 0
    @test stats.transition_edges > 0
end

@testset "Input integer normalization" begin
    small = pseq_validate_c((big(257), big(1)))
    @test eltype(small) == Int
    @test small == [257, 1]

    large_first = big(typemax(Int)) + 1
    large = pseq_validate_c((large_first, big(1)))
    @test eltype(large) == BigInt
    @test large[1] == large_first
end

@testset "Known Drop1 expansions" begin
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
        @test drop1_persistent_from_c(c) == expected
    end
end

@testset "Representation limits removed" begin
    @test drop1_persistent_from_c((257, 1)) == Dict{Tuple,BigInt}((258,) => big(1))
    @test drop1_persistent_from_c((257, 1)) ==
          Drop1Fast.drop1_from_c((257, 1); backend=:tuple)
    @test drop1_persistent_from_c((BigInt(257), BigInt(1))) ==
          Dict{Tuple,BigInt}((BigInt(258),) => big(1))

    deep = drop1_persistent_from_c(ntuple(_ -> 1, 128))
    @test deep == Dict{Tuple,BigInt}(ntuple(_ -> 2, 64) => big(1))
    @test length(first(keys(deep))) == 64
    @test deep == Drop1Fast.drop1_from_c(ntuple(_ -> 1, 128); backend=:tuple)
end

@testset "Exhaustive comparison with Drop1Fast" begin
    inputs = pseq_even_c_inputs(8)
    @test length(inputs) == 127
    for c in inputs
        reference = Drop1Fast.drop1_from_c(c; backend=:tuple)
        @test drop1_persistent_from_c(c) == reference
        @test drop1_persistent_from_c(c; solver_backend=:reverse_trie) == reference
    end

    indexes = pseq_admissible_indexes(12)
    @test length(indexes) == 935
    for index in indexes
        reference = Drop1Fast.drop1(index; backend=:tuple)
        @test drop1_persistent(index) == reference
        @test drop1_persistent(index; solver_backend=:reverse_trie) == reference
    end
end

println("\nAll persistent Drop1 tests passed.")

using Test
using Random
using InPlace
using Drop1

if !isdefined(@__MODULE__, :Drop1Fast)
    include(joinpath(@__DIR__, "reference", "drop1_fast.jl"))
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


@testset "InPlace dependency" begin
    @test Base.PkgId(InPlace).uuid ==
          Base.UUID("30c0c31a-b6ba-4aed-a015-13f3a1922ad4")

    accumulator = big(0)
    @test InPlace.add!(accumulator, big(10), big(5)) === accumulator
    @test accumulator == 15
    @test InPlace.mul!(accumulator, accumulator, 3) === accumulator
    @test accumulator == 45
    @test InPlace.addmul!(accumulator, big(2), big(4)) === accumulator
    @test accumulator == 53
    @test InPlace.submul!(accumulator, big(2), big(3)) === accumulator
    @test accumulator == 47
end

@testset "Public API and display" begin
    expected = Dict{Tuple,BigInt}((4,) => big(1), (2, 2) => big(-1))
    @test drop1((1, 3)) == expected
    @test drop1_from_c((2, 2)) == expected

    _, stats = drop1((1, 3); with_stats=true)
    @test stats.solver_backend == :reverse_trie
    @test stats.coefficient_backend == :int128

    io = IOBuffer()
    @test show_drop1(io, expected; limit=1) === nothing
    shown = String(take!(io))
    @test occursin("Drop1 展開：2 項", shown)
    @test occursin("残り 1 項を省略", shown)
    @test_throws ArgumentError show_drop1(IOBuffer(), expected; limit=-1)

    @test_throws ArgumentError drop1(())
    @test_throws ArgumentError drop1((2, 1))
    @test_throws ArgumentError drop1_from_c((2,))
end

@testset "Target-only coefficient API" begin
    @test drop1_coefficient((1, 3), (4,)) == big(1)
    @test drop1_coefficient((1, 3), (2, 2)) == big(-1)
    @test drop1_coefficient_from_c((2, 2), (4,)) == big(1)
    @test drop1_coefficient_from_c((2, 2), (2, 2)) == big(-1)
    @test drop1_coefficient((1, 3), (3,)) == big(0)
    @test drop1_coefficient((1, 3), (2, 2, 2)) == big(0)

    @test drop1_coefficient((1, 3), (4,); coefficient_backend=:int128) == big(1)
    @test drop1_coefficient((1, 3), (4,); coefficient_backend=:bigint) == big(1)
    @test_throws ArgumentError drop1_coefficient((1, 3), ())
    @test_throws ArgumentError drop1_coefficient((1, 3), (1, 3))
    @test_throws ArgumentError drop1_coefficient((1, 3), (0, 4))
    @test_throws ArgumentError drop1_coefficient((1, 3), (4,); coefficient_backend=:unknown)
    @test_throws ArgumentError drop1_coefficient(
        (1, 3), (3,); coefficient_backend=:unknown,
    )

    cases = (
        (1, 1),
        (2, 2),
        (2, 3),
        (1, 1, 2, 2),
        (2, 2, 2, 2),
    )
    for c in cases
        reference = drop1_from_c(c)
        candidates = Tuple[]
        pseq_positive_compositions!(
            candidates,
            Int[],
            sum(c),
            word -> all(value -> value >= 2, word),
        )
        for term in candidates
            expected_coefficient = get(reference, term, big(0))
            @test drop1_coefficient_from_c(c, term) == expected_coefficient
            @test drop1_coefficient_from_c(
                c, term; coefficient_backend=:bigint,
            ) == expected_coefficient
        end
    end
end

@testset "Direct D(c) coefficient recurrence exhaustive check" begin
    for c in pseq_even_c_inputs(8)
        reference = drop1_from_c(c)
        candidates = Tuple[]
        pseq_positive_compositions!(
            candidates,
            Int[],
            sum(c),
            word -> all(value -> value >= 2, word),
        )
        for term in candidates
            expected_coefficient = get(reference, term, big(0))
            @test drop1_coefficient_from_c(c, term) == expected_coefficient
        end
    end
end

@testset "Matrix-form generic target coefficient recurrence" begin
    for c in pseq_even_c_inputs(8)
        candidates = Tuple[]
        pseq_positive_compositions!(
            candidates,
            Int[],
            sum(c),
            word -> all(value -> value >= 2, word),
        )
        for term in candidates
            reference = Drop1.pseq_target_coefficient_recursive(
                c, term, Int, Int128,
                Dict{Tuple,Int128}(),
                Dict{Tuple,Dict{Tuple,Int}}(),
            )
            matrix_value = Drop1.pseq_matrix_target_coefficient(
                collect(c), collect(term), Int128,
            )
            forward_matrix_value = Drop1.pseq_matrix_target_coefficient(
                collect(c), collect(term), Int128; algorithm=:forward,
            )
            @test matrix_value == forward_matrix_value == reference
            @test drop1_coefficient_from_c(c, term) == reference
        end
    end

    for (c, term) in (
        ((2, 2), (4,)),
        ((2, 2), (2, 2)),
        ((2, 3), (2, 3)),
        ((1, 1, 2, 2), (2, 2, 2)),
        ((2, 2, 2, 2), (3, 3, 2)),
    )
        matrix_value = Drop1.pseq_matrix_target_coefficient(
            collect(c), collect(term), BigInt,
        )
        forward_matrix_value = Drop1.pseq_matrix_target_coefficient(
            collect(c), collect(term), BigInt; algorithm=:forward,
        )
        reference = Drop1.pseq_target_coefficient_recursive(
            c, term, Int, BigInt,
            Dict{Tuple,BigInt}(),
            Dict{Tuple,Dict{Tuple,Int}}(),
        )
        @test matrix_value == forward_matrix_value == reference
    end
end

@testset "Packed states for general matrix targets" begin
    weights = [3, 1, 7, 2, 5, 4]
    parameters = Drop1.pseq_matrix_pack_parameters(weights)
    @test parameters !== nothing
    width, digit_mask = parameters
    state = Drop1.pseq_matrix_pack_state(weights, width)
    @test Drop1.pseq_matrix_packed_length(state, width) == length(weights)
    @test Drop1.pseq_matrix_unpack_state(state, width, digit_mask) == weights
    @test Drop1.pseq_matrix_packed_length(one(UInt128), width) == 0

    reversed_state = Drop1.pseq_matrix_pack_state(reverse(weights), width)
    @test Drop1.pseq_matrix_canonical_packed_state(
        state, width, digit_mask,
    ) == Drop1.pseq_matrix_canonical_packed_state(
        reversed_state, width, digit_mask,
    )

    c = [2, 3, 4, 5]
    a = [0, 1, 0, 2]
    positions = [1, 2, 4]
    tuple_child = Drop1.pseq_matrix_make_child_key(
        Tuple, c, positions, a, 0,
    )
    packed_child = Drop1.pseq_matrix_make_child_key(
        UInt128, c, positions, a, 2,
    )
    @test tuple_child == (2, 2, 3)
    @test Drop1.pseq_matrix_unpack_state(
        packed_child, 2, UInt128(3),
    ) == collect(tuple_child)

    @test Drop1.pseq_matrix_pack_parameters(fill(128, 20)) === nothing
    @test Drop1.pseq_matrix_pack_parameters(
        BigInt[big(1) << 80, 1],
    ) === nothing

    cases = (
        ((2, 2, 2, 2), (3, 5)),
        ((2, 3, 2, 3), (4, 6)),
        ((1, 2, 3, 2, 2, 2), (3, 3, 6)),
        ((2, 2, 2, 2, 2, 2), (3, 3, 3, 3)),
        ((1, 1, 2, 2, 3, 3), (4, 4, 4)),
    )

    for (c, term) in cases
        auto_value, auto_stats = Drop1.pseq_matrix_target_coefficient(
            collect(c), collect(term), Int128; with_stats=true,
        )
        packed_value, packed_stats = Drop1.pseq_matrix_target_coefficient(
            collect(c), collect(term), Int128;
            with_stats=true, state_backend=:packed,
        )
        tuple_value, tuple_stats = Drop1.pseq_matrix_target_coefficient(
            collect(c), collect(term), Int128;
            with_stats=true, state_backend=:tuple,
        )
        @test auto_value == packed_value == tuple_value == drop1_coefficient_from_c(c, term)
        @test auto_stats.state_backend === :packed
        @test packed_stats.state_backend === :packed
        @test tuple_stats.state_backend === :tuple
        @test packed_stats.packed_width > 0
        @test packed_stats.unique_states == tuple_stats.unique_states
    end

    big_value = Drop1.pseq_matrix_target_coefficient(
        BigInt[2, 3, 2, 3], BigInt[4, 6], BigInt;
        state_backend=:packed,
    )
    tuple_big_value = Drop1.pseq_matrix_target_coefficient(
        BigInt[2, 3, 2, 3], BigInt[4, 6], BigInt;
        state_backend=:tuple,
    )
    @test big_value == tuple_big_value
    @test_throws ArgumentError Drop1.pseq_matrix_target_coefficient(
        fill(128, 20), fill(128, 20), Int128;
        state_backend=:packed,
    )
end

@testset "Matrix target state folding" begin
    cases = (
        ((1, 2, 2, 3), (2, 3, 3)),
        ((1, 1, 2, 2), (2, 2, 2)),
        ((1, 2, 2, 3, 1, 3), (2, 2, 3, 5)),
    )

    for (c, term) in cases
        canonical_value, canonical_stats =
            Drop1.pseq_matrix_target_coefficient(
                collect(c), collect(term), Int128; with_stats=true,
            )
        raw_value, raw_stats =
            Drop1.pseq_matrix_target_coefficient(
                collect(c), collect(term), Int128;
                with_stats=true, canonicalize=false,
            )
        unpruned_value, unpruned_stats =
            Drop1.pseq_matrix_target_coefficient(
                collect(c), collect(term), Int128;
                with_stats=true, prune_support=false,
            )
        forward_value, forward_stats =
            Drop1.pseq_matrix_target_coefficient(
                collect(c), collect(term), Int128;
                with_stats=true, algorithm=:forward,
            )

        @test canonical_value == raw_value == unpruned_value == forward_value
        @test canonical_stats.algorithm === :recursive
        @test canonical_stats.recursive_calls > 0
        @test canonical_stats.frontier_states == 0
        @test canonical_stats.unique_states <= raw_stats.unique_states
        @test forward_stats.algorithm === :forward
        @test forward_stats.recursive_calls == 0
        @test forward_stats.memo_hits == 0
        @test forward_stats.frontier_states == forward_stats.unique_states
        @test forward_stats.frontier_peak > 0
        @test forward_stats.frontier_cancelled_states >= 0
        @test forward_stats.frontier_collisions >= 0
        @test canonical_value == drop1_coefficient_from_c(c, term)
        @test canonical_stats.unique_states <= raw_stats.unique_states
        @test canonical_stats.recursive_edges <= raw_stats.recursive_edges
        @test canonical_stats.child_candidates >= canonical_stats.child_collisions
        @test canonical_stats.allocation_nodes <= unpruned_stats.allocation_nodes
        @test raw_stats.unique_states > 0
    end

    c = (1, 2, 2, 3, 1, 3)
    term = (2, 2, 3, 5)
    @test drop1_coefficient_from_c(reverse(c), term) ==
          drop1_coefficient_from_c(c, term)

    all_twos_c = (1, 2, 3, 4)
    all_twos_term = ntuple(_ -> 2, 5)
    @test drop1_coefficient_from_c(reverse(all_twos_c), all_twos_term) ==
          drop1_coefficient_from_c(all_twos_c, all_twos_term)
end

@testset "All-2 adjacent-pair coefficient recurrence" begin
    index = ntuple(i -> isodd(i) ? 1 : 3, 18)
    target = ntuple(_ -> 2, 18)
    @test drop1_coefficient(index, target) == big(-2404879675441)
    @test drop1_coefficient_from_c((2, 2), (2, 2)) == big(-1)
    @test drop1_coefficient_from_c((1, 1, 2, 2), (2, 2, 2)) == big(-2)
    @test drop1_coefficient_from_c((2, 2, 2, 2), (2, 2, 2, 2)) == big(5)
    @test drop1_coefficient_from_c(
        (2, 2, 2, 2), (2, 2, 2, 2); coefficient_backend=:bigint,
    ) == big(5)

    for c in pseq_even_c_inputs(8)
        iseven(sum(c)) || continue
        reference = drop1_from_c(c)
        term = ntuple(_ -> 2, sum(c) ÷ 2)
        @test drop1_coefficient_from_c(c, term) == get(reference, term, big(0))
    end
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

@testset "Reusable sequence weights and transition SPA" begin
    pool = PSeqPool{Int}()
    sequence_id = pseq_intern_sequence!(pool, (3, 1, 4, 2))
    buffer = Int[]
    @test pseq_state_weights!(buffer, pool, sequence_id) === buffer
    @test buffer == [3, 1, 4, 2]

    shorter_id = pseq_intern_sequence!(pool, (2, 1))
    @test pseq_state_weights!(buffer, pool, shorter_id) === buffer
    @test buffer == [2, 1]
    @test pseq_state_weights(pool, sequence_id) == [3, 1, 4, 2]

    cases = (
        (2, 2),
        (2, 3),
        (2, 2, 2, 2),
        (1, 1, 2, 2),
        (1, 2, 2, 3, 5, 4, 3, 2),
    )

    int_layer = PSeqTransitionLayer(Int128)
    pseq_transition_layer_reset!(int_layer)
    pseq_transition_layer_accumulate_borrowed!(
        int_layer, 1, 0x00, typemax(Int128),
    )
    @test_throws OverflowError pseq_transition_layer_accumulate_signed!(
        int_layer, 1, 0x00, Int128(1), 1,
    )
    @test int_layer.values[1] == typemax(Int128)
    @test_throws OverflowError pseq_transition_layer_accumulate_product!(
        int_layer, 2, 0x00, typemax(Int128), Int128(2), 1,
    )

    big_layer = PSeqTransitionLayer(BigInt)
    pseq_transition_layer_reset!(big_layer)
    borrowed = big(123)
    pseq_transition_layer_accumulate_borrowed!(
        big_layer, 2, 0x00, borrowed,
    )
    InPlace.add!(borrowed, borrowed, big(1))
    slot = pseq_transition_slot(2, 0x00)
    @test big_layer.values[slot] == 123
    pseq_transition_layer_accumulate_signed!(
        big_layer, 2, 0x00, big(3), -1,
    )
    pseq_transition_layer_accumulate_product!(
        big_layer, 2, 0x00, big(2), big(4), 1,
    )
    @test big_layer.values[slot] == 128

    for C in (Int128, BigInt)
        transition_pool = PSeqPool{Int}()
        kernel = PSeqKernel(Int, C)
        workspace = PSeqTransitionWorkspace(C)

        for c in cases
            weights = pseq_validate_c(c)
            total_weight = sum(weights)
            reused = copy(pseq_transitions!(
                workspace, weights, total_weight, transition_pool, kernel,
            ))
            fresh = pseq_transitions(
                weights, total_weight, transition_pool, kernel,
            )
            @test reused == fresh

            unfiltered = copy(pseq_transitions!(
                workspace, weights, total_weight, transition_pool, kernel;
                filter_zeros=false,
            ))
            nonzero_unfiltered = Dict(
                key => value for (key, value) in unfiltered if !iszero(value)
            )
            @test nonzero_unfiltered == fresh
        end
    end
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

@testset "Exact fast Int128 multiplication" begin
    edge_values = Int128[
        0, 1, -1, 2, -2,
        typemax(Int128), typemin(Int128),
        typemax(Int128) - 1, typemin(Int128) + 1,
        Int128(1) << 126, -(Int128(1) << 126),
        Int128(1) << 64, -(Int128(1) << 64),
        Int128(1) << 63, -(Int128(1) << 63),
    ]

    function check_int128_product(x::Int128, y::Int128)
        exact = BigInt(x) * BigInt(y)
        fits = BigInt(typemin(Int128)) <= exact <= BigInt(typemax(Int128))
        if fits
            expected = Int128(exact)
            @test pseq_checked_mul_int128(x, y) == expected
            @test pseq_checked_mul_int128(x, y) == Base.Checked.checked_mul(x, y)
        else
            @test_throws OverflowError pseq_checked_mul_int128(x, y)
            @test_throws OverflowError Base.Checked.checked_mul(x, y)
        end
    end

    for x in edge_values, y in edge_values
        check_int128_product(x, y)
    end

    rng = MersenneTwister(0xD09F_1280)
    for _ in 1:4096
        x = reinterpret(Int128,
            (UInt128(rand(rng, UInt64)) << 64) | UInt128(rand(rng, UInt64)))
        y = reinterpret(Int128,
            (UInt128(rand(rng, UInt64)) << 64) | UInt128(rand(rng, UInt64)))
        check_int128_product(x, y)
    end

    # Random products with roughly 80-bit and 32-bit magnitudes exercise
    # successful products well above the native 64-bit range.
    for _ in 1:1024
        xmag = (UInt128(rand(rng, UInt16)) << 64) | UInt128(rand(rng, UInt64))
        ymag = UInt128(rand(rng, UInt32))
        x = Int128(xmag)
        y = Int128(ymag)
        isodd(rand(rng, UInt8)) && (x = -x)
        isodd(rand(rng, UInt8)) && (y = -y)
        check_int128_product(x, y)
    end

    @test pseq_checked_mul_int128(typemin(Int128), Int128(1)) == typemin(Int128)
    @test_throws OverflowError pseq_checked_mul_int128(typemin(Int128), Int128(-1))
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
        fast = drop1_from_c(c; coefficient_backend=:int128)
        exact = drop1_from_c(c; coefficient_backend=:bigint)
        @test fast == exact
    end

    _, stats = drop1_from_c((2, 2, 2, 2); with_stats=true)
    @test stats.coefficient_backend == :int128
end

@testset "Inline reverse-trie DFS frames" begin
    @test !ismutabletype(PSeqTrieWalkFrame{Int128})
    @test isbitstype(PSeqTrieWalkFrame{Int128})
    @test !ismutabletype(PSeqTrieWalkFrame{BigInt})

    expected = Dict{Tuple,BigInt}(
        (5,) => big(1),
        (2, 3) => big(-1),
        (3, 2) => big(-1),
    )
    @test drop1_from_c(
        (2, 3); solver_backend=:reverse_trie,
    ) == expected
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

    result = drop1_from_c(
        (1, 2, 2, 3, 5, 4, 3, 2);
        solver_backend=:reverse_trie,
        coefficient_backend=:bigint,
    )
    reference = drop1_from_c((1, 2, 2, 3, 5, 4, 3, 2))
    @test result == reference

    _, stats = drop1_from_c(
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

@testset "SPA determinization and suffix-series minimization" begin
    cases = (
        (1, 1),
        (2, 2),
        (2, 3),
        (2, 2, 2, 2),
        (1, 2, 2, 3, 5, 4, 3, 2),
    )

    for c in cases
        reference = drop1_from_c(
            c;
            solver_backend=:reverse_trie,
            determinize_backend=:dict,
            minimize_trie=false,
        )
        spa_unminimized = drop1_from_c(
            c;
            solver_backend=:reverse_trie,
            determinize_backend=:spa,
            minimize_trie=false,
        )
        spa_minimized = drop1_from_c(
            c;
            solver_backend=:reverse_trie,
            determinize_backend=:spa,
            minimize_trie=true,
        )
        @test spa_unminimized == reference
        @test spa_minimized == reference
    end
 
    # Exercise the reusable per-label Dict fallback explicitly.
    weights = pseq_validate_c((2, 2))
    pool = PSeqPool{Int}()
    root_id = pseq_intern_sequence!(pool, weights)
    kernel = PSeqKernel(Int, Int128)
    graph, _, _ = pseq_build_state_automaton(root_id, pool, kernel)
    dense = pseq_weighted_determinize_spa(
        graph, root_id, Int128; with_backend_stats=true,
    )
    sparse = pseq_weighted_determinize_spa(
        graph, root_id, Int128;
        max_dense_slots=0,
        with_backend_stats=true,
    )
    dense_result = pseq_materialize_reverse_trie(pool, dense[1], dense[2], dense[3])
    sparse_result = pseq_materialize_reverse_trie(pool, sparse[1], sparse[2], sparse[3])
    @test dense[6].storage == :dense_spa
    @test sparse[6].storage == :sparse_spa
    @test sparse_result == dense_result

    # Two different subgraphs describe proportional residual series:
    # 2*x_7 and 3*x_7 below their respective parent edges. Bottom-up
    # normalization must merge both leaves and both one-edge residuals.
    pool = PSeqPool{Int}()
    label_1 = pseq_intern_value!(pool, 1)
    label_2 = pseq_intern_value!(pool, 2)
    label_7 = pseq_intern_value!(pool, 7)

    nodes = PSeqTrieNode{Int128}[
        PSeqTrieNode{Int128}(Int128(2), PSeqTrieBranch{Int128}[]),
        PSeqTrieNode{Int128}(Int128(3), PSeqTrieBranch{Int128}[]),
        PSeqTrieNode{Int128}(Int128(0), [PSeqTrieBranch{Int128}(label_7, Int128(5), 1)]),
        PSeqTrieNode{Int128}(Int128(0), [PSeqTrieBranch{Int128}(label_7, Int128(2), 2)]),
        PSeqTrieNode{Int128}(Int128(0), [
            PSeqTrieBranch{Int128}(label_1, Int128(1), 3),
            PSeqTrieBranch{Int128}(label_2, Int128(1), 4),
        ]),
    ]

    before = pseq_materialize_reverse_trie(pool, nodes, 5, Int128(1))
    minimized, root, root_scale, edge_count, merges =
        pseq_minimize_reverse_trie(nodes, 5, Int128(1))
    after = pseq_materialize_reverse_trie(pool, minimized, root, root_scale)

    @test before == Dict{Tuple,BigInt}(
        (7, 1) => big(10),
        (7, 2) => big(6),
    )
    @test after == before
    @test length(minimized) == 3
    @test merges == 2
    @test edge_count == 3
    @test minimized[root].branches[1].child_id ==
          minimized[root].branches[2].child_id

    _, stats = drop1_from_c(
        (2, 2, 2, 2);
        solver_backend=:reverse_trie,
        determinize_backend=:spa,
        minimize_trie=true,
        with_stats=true,
    )
    @test stats.determinize_backend == :spa
    @test stats.determinize_storage == :dense_spa
    @test stats.trie_states <= stats.trie_states_before_minimization
    @test stats.trie_edges <= stats.trie_edges_before_minimization
    @test stats.suffix_series_merges ==
          stats.trie_states_before_minimization - stats.trie_states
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
        @test drop1_from_c(c) == expected
    end
end

@testset "Representation limits removed" begin
    @test drop1_from_c((257, 1)) == Dict{Tuple,BigInt}((258,) => big(1))
    @test drop1_from_c((257, 1)) ==
          Drop1Fast.drop1_from_c((257, 1); backend=:tuple)
    @test drop1_from_c((BigInt(257), BigInt(1))) ==
          Dict{Tuple,BigInt}((BigInt(258),) => big(1))

end

@testset "Exhaustive comparison with Drop1Fast" begin
    inputs = pseq_even_c_inputs(8)
    @test length(inputs) == 127
    for c in inputs
        reference = Drop1Fast.drop1_from_c(c; backend=:tuple)
        @test drop1_from_c(c) == reference
        @test drop1_from_c(c; solver_backend=:reverse_trie) == reference
    end

    indexes = pseq_admissible_indexes(12)
    @test length(indexes) == 935
    for index in indexes
        reference = Drop1Fast.drop1(index; backend=:tuple)
        @test drop1(index) == reference
        @test drop1(index; solver_backend=:reverse_trie) == reference
    end
end

println("\nAll Drop1 tests passed.")

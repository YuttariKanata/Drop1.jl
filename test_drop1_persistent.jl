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
        @test drop1_persistent_from_c(c) == Drop1Fast.drop1_from_c(c; backend=:tuple)
    end

    indexes = pseq_admissible_indexes(12)
    @test length(indexes) == 935
    for index in indexes
        @test drop1_persistent(index) == Drop1Fast.drop1(index; backend=:tuple)
    end
end

println("\nAll persistent Drop1 tests passed.")

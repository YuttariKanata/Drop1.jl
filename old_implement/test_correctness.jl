using Test
import InPlace

const DROP1_ROOT = @__DIR__
const DROP1_SOURCE = joinpath(DROP1_ROOT, "drop1_packed.jl")
const LEGACY_SOURCE = joinpath(DROP1_ROOT, "old_implement", "drop1_fast.jl")

isfile(DROP1_SOURCE) || error("Cannot find current implementation: $DROP1_SOURCE")
isfile(LEGACY_SOURCE) || error("Cannot find legacy implementation: $LEGACY_SOURCE")

include(DROP1_SOURCE)
include(LEGACY_SOURCE) # Defines the independent reference module Drop1Fast.

function _positive_compositions!(out::Vector{Tuple}, prefix::Vector{Int}, remaining::Int,
                                 accept::F) where {F}
    if remaining == 0
        accept(prefix) && push!(out, Tuple(prefix))
        return nothing
    end

    for x in 1:remaining
        push!(prefix, x)
        _positive_compositions!(out, prefix, remaining - x, accept)
        pop!(prefix)
    end
    return nothing
end

function even_c_inputs(max_total::Int)
    result = Tuple[]
    for total in 2:max_total
        _positive_compositions!(result, Int[], total,
                                prefix -> !isempty(prefix) && iseven(length(prefix)))
    end
    sort!(result)
    return result
end

function admissible_indexes(total::Int)
    result = Tuple[]
    _positive_compositions!(result, Int[], total,
                            prefix -> !isempty(prefix) && last(prefix) >= 2 && any(==(1), prefix))
    sort!(result)
    return result
end

function result_invariants(result::AbstractDict, total_weight::Int)
    all(word -> word isa Tuple, keys(result)) || return false
    all(word -> all(x -> x >= 2, word), keys(result)) || return false
    all(word -> sum(word) == total_weight, keys(result)) || return false
    all(value -> !iszero(value), values(result)) || return false
    all(value -> value isa BigInt, values(result)) || return false
    return true
end

function unique_bigint_references(dict::AbstractDict)
    seen = IdDict{BigInt,Nothing}()
    for value in values(dict)
        haskey(seen, value) && return false
        seen[value] = nothing
    end
    return true
end

function unique_memo_bigint_references(memo)
    seen = IdDict{BigInt,Tuple}()
    for (state, result) in memo
        for (word, value) in result
            haskey(seen, value) && return false
            seen[value] = (state, word)
        end
    end
    return true
end

function current_result_with_memo(c)
    weights = validate_c(c)
    kernel = build_kernel(maximum(weights))
    memo = Dict{Tuple,Dict{Tuple,BigInt}}()
    result = solve_recursive(weights, memo, kernel)
    return result, memo
end

@testset "Drop1 correctness" begin
    @testset "legacy implementation self-test" begin
        @test Drop1Fast.self_test()
    end

    @testset "known exact results" begin
        known = (
            ((1, 1), Dict{Tuple,BigInt}((2,) => big(1))),
            ((2, 2), Dict{Tuple,BigInt}((4,) => big(1), (2, 2) => big(-1))),
            ((2, 3), Dict{Tuple,BigInt}(
                (5,) => big(1), (2, 3) => big(-1), (3, 2) => big(-1),
            )),
            ((2, 1, 2, 1), Dict{Tuple,BigInt}((3, 3) => big(1))),
            ((1, 1, 2, 2), Dict{Tuple,BigInt}(
                (3, 3) => big(-1), (4, 2) => big(1), (2, 2, 2) => big(-2),
            )),
            ((2, 2, 2, 2), Dict{Tuple,BigInt}(
                (2, 2, 2, 2) => big(5), (2, 2, 4) => big(1),
                (2, 4, 2) => big(1), (3, 3, 2) => big(4),
                (3, 5) => big(2), (4, 2, 2) => big(-3),
            )),
        )

        for (c, expected) in known
            actual = drop1_from_c(c)
            @test actual == expected
            @test result_invariants(actual, sum(c))
            @test unique_bigint_references(actual)
        end
    end

    @testset "exhaustive even c-tuples, total weight <= 8" begin
        inputs = even_c_inputs(8)
        @test length(inputs) == 127

        for c in inputs
            actual = drop1_from_c(c)
            reference = Drop1Fast.drop1_from_c(c; backend=:tuple)
            @test actual == reference
            @test result_invariants(actual, sum(c))
            @test unique_bigint_references(actual)
        end
    end

    @testset "all admissible indexes of weight 12" begin
        indexes = admissible_indexes(12)
        @test length(indexes) == 935

        for index in indexes
            actual = drop1(index)
            reference = Drop1Fast.drop1(index; backend=:tuple)
            @test actual == reference
            @test result_invariants(actual, sum(index))
            @test unique_bigint_references(actual)
        end
    end

    @testset "memoized result ownership" begin
        c = (1, 2, 2, 3, 5, 4, 3, 2)
        actual, memo = current_result_with_memo(c)
        reference = Drop1Fast.drop1_from_c(c; backend=:tuple)

        @test actual == reference
        @test actual === memo[c]
        @test unique_memo_bigint_references(memo)
    end
end

@testset "BigInt ownership of coefficient helpers" begin
    @testset "deepcopy creates a distinct BigInt" begin
        original = BigInt(123456789)
        duplicate = deepcopy(original)
        @test duplicate == original
        @test duplicate !== original
    end

    @testset "add_coefficient! separates inserted values" begin
        source = BigInt(17)
        coefficients = Dict{Symbol,BigInt}()

        add_coefficient!(coefficients, :a, source)
        add_coefficient!(coefficients, :b, source)

        @test coefficients[:a] == 17
        @test coefficients[:b] == 17
        @test coefficients[:a] !== source
        @test coefficients[:b] !== source
        @test coefficients[:a] !== coefficients[:b]

        a_reference = coefficients[:a]
        increment = BigInt(5)
        add_coefficient!(coefficients, :a, increment)

        @test coefficients[:a] === a_reference
        @test coefficients[:a] == 22
        @test coefficients[:b] == 17
        @test source == 17
        @test increment == 5
    end

    @testset "add_product_coefficient! does not mutate inputs" begin
        x = BigInt(3)
        y = BigInt(-5)
        coefficients = Dict{Symbol,BigInt}()

        add_product_coefficient!(coefficients, :term, x, y)
        accumulator = coefficients[:term]

        @test accumulator == -15
        @test accumulator !== x
        @test accumulator !== y

        add_product_coefficient!(coefficients, :term, x, y)

        @test coefficients[:term] === accumulator
        @test coefficients[:term] == -30
        @test x == 3
        @test y == -5
    end
    @testset "Owned coefficient insertion" begin
        coefficients = Dict{Int,BigInt}()

        value = BigInt(10)
        add_coefficient_owned!(coefficients, 1, value)

        @test coefficients[1] === value
        @test coefficients[1] == 10

        new_value = BigInt(5)
        add_coefficient_owned!(coefficients, 1, new_value)

        @test coefficients[1] == 15
        @test new_value == 5
        @test coefficients[1] !== new_value
    end
end

println("\nAll Drop1 correctness and ownership tests passed.")

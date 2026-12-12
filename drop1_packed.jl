using Printf
import InPlace

global DROP1VER::Int = 3

const EdgeKey = Tuple{Tuple,Int}
const OddOption = NTuple{4,Int}   # (child_digit, boundary_bit, binomial_u, sign)
const EvenOption = NTuple{3,Int}  # (child_digit, boundary_bit, sign)

struct PackedKernel
    odd_options::Vector{Vector{OddOption}}
    even_options_if_zero::Vector{Vector{EvenOption}}
    even_options_if_one::Vector{Vector{EvenOption}}
    binomial_table::Matrix{BigInt}
end

function validate_c(c)
    weights = Tuple(Int(x) for x in c)
    isempty(weights) && throw(ArgumentError("c must not be empty"))
    iseven(length(weights)) || throw(ArgumentError("length(c) must be even"))
    all(x -> x > 0, weights) || throw(ArgumentError("all entries of c must be positive"))
    return weights
end

function index_to_c(index)
    entries = Tuple(Int(x) for x in index)
    isempty(entries) && throw(ArgumentError("index must not be empty"))
    all(x -> x > 0, entries) || throw(ArgumentError("index entries must be positive"))
    entries[end] >= 2 || throw(ArgumentError("the last index entry must be at least 2"))

    weights = Int[]
    consecutive_ones = 0
    for entry in entries
        if entry == 1
            consecutive_ones += 1
        else
            push!(weights, consecutive_ones + 1, entry - 1)
            consecutive_ones = 0
        end
    end
    return Tuple(weights)
end

function fits_packed_state(weights::Tuple)
    maximum_weight = maximum(weights)
    maximum_weight <= 128 || return false

    base = UInt128(maximum_weight + 1)
    capacity_limit = UInt128(1) << 127
    capacity = one(UInt128)

    for _ in eachindex(weights)
        capacity > capacity_limit ÷ base && return false
        capacity *= base
    end
    return capacity <= capacity_limit
end

function build_kernel(maximum_weight::Int)
    1 <= maximum_weight <= 128 ||
        throw(ArgumentError("packed backend requires 1 <= maximum(c) <= 128"))

    odd_options = [OddOption[] for _ in 1:maximum_weight]
    even_options_if_zero = [EvenOption[] for _ in 1:maximum_weight]
    even_options_if_one = [EvenOption[] for _ in 1:maximum_weight]

    for current_weight in 1:maximum_weight
        for child_digit in 1:current_weight
            remainder = current_weight - child_digit
            largest_bit = remainder > 0 ? 1 : 0

            for boundary_bit in 0:largest_bit
                binomial_u = remainder - boundary_bit
                sign = boundary_bit == 0 ? 1 : -1

                push!(odd_options[current_weight],
                      (child_digit, boundary_bit, binomial_u, sign))
                push!(even_options_if_zero[current_weight],
                      (child_digit, boundary_bit, sign))

                if boundary_bit == 0
                    push!(even_options_if_one[current_weight],
                          (child_digit, boundary_bit, sign))
                end
            end
        end
    end

    binomial_table = Matrix{BigInt}(undef, maximum_weight, maximum_weight)
    for gap in 0:maximum_weight-1, u in 0:maximum_weight-1
        binomial_table[gap+1, u+1] = binomial(big(gap + u), gap)
    end

    return PackedKernel(odd_options, even_options_if_zero, even_options_if_one, binomial_table)
end

@inline function add_coefficient!(coefficients::Dict{K,BigInt}, key::K, value::BigInt)::Nothing where {K}
    old_value = get(coefficients, key, nothing)

    if isnothing(old_value)
        coefficients[key] = deepcopy(value)
    else
        InPlace.add!(old_value, old_value, value)
    end

    return nothing
end

# Ownership transfer:
# value must be a fresh BigInt that is not stored elsewhere.
# The caller must not use or mutate value after this call.
@inline function add_coefficient_owned!(coefficients::Dict{K,BigInt}, key::K, value::BigInt)::Nothing where {K}
    accumulator = get(coefficients, key, nothing)

    if accumulator === nothing
        coefficients[key] = value
    else
        InPlace.add!(accumulator, accumulator, value)
    end

    return nothing
end

@inline function add_product_coefficient!(coefficients::Dict{K,BigInt}, key::K, x::BigInt, y::BigInt)::Nothing where {K}
    accumulator = get(coefficients, key, nothing)

    if accumulator === nothing
        coefficients[key] = x * y
    else
        InPlace.addmul!(accumulator, x, y)
    end

    return nothing
end

function remove_zero_coefficients!(coefficients::Dict{K,BigInt})::Dict{K,BigInt} where {K}
    filter!(pair -> !iszero(pair.second), coefficients)
    return coefficients
end

function unpack_child(child_code::UInt128, base::UInt128)
    digits = Int[]
    digit_sum = 0
    remaining_code = child_code

    while remaining_code != 0
        remaining_code, digit = divrem(remaining_code, base)
        digit = Int(digit)
        push!(digits, digit)
        digit_sum += digit
    end

    reverse!(digits)
    return Tuple(digits), digit_sum, length(digits)
end

function packed_transitions(weights::Tuple, kernel::PackedKernel)
    position_count = length(weights)
    total_weight = sum(weights)
    base = UInt128(maximum(weights) + 1)

    # A key stores (child_code << 1) | boundary_bit.
    # Four layers are enough because a transition advances by 1, 2, or 3 positions.
    layers = [Dict{UInt128,BigInt}() for _ in 1:4]
    layers[1][UInt128(0)] = big(1)
    edges = Dict{EdgeKey,BigInt}()

    for step in 0:position_count
        current_layer = layers[mod(step, 4) + 1]

        if step == position_count
            for (state_key, coefficient) in current_layer
                child_code = state_key >> 1
                child, child_sum, child_length = unpack_child(child_code, base)
                final_weight = total_weight - child_sum

                if child_length < position_count || final_weight > 0
                    add_coefficient!(edges, (child, final_weight), coefficient)
                end
            end
            break
        end

        current_weight = weights[step+1]

        if iseven(step)
            # Odd position: either retain it, or remove it together with the next even position.
            for (state_key, coefficient) in current_layer
                iszero(coefficient) && continue
                child_code = state_key >> 1

                if step == 0
                    gap = 0
                else
                    previous_digit = Int(child_code % base)
                    previous_boundary_bit = Int(state_key & UInt128(1))
                    gap = weights[step] - previous_digit - previous_boundary_bit
                end

                # Retain the current odd position.
                for (child_digit, boundary_bit, binomial_u, sign) in kernel.odd_options[current_weight]
                    next_child_code = child_code * base + UInt128(child_digit)
                    next_state_key = (next_child_code << 1) | UInt128(boundary_bit)
                    next_coefficient = coefficient * sign * kernel.binomial_table[gap+1, binomial_u+1]
                    add_coefficient_owned!(layers[mod(step+1, 4)+1], next_state_key, next_coefficient)
                end

                # Remove the current odd and the following even position.
                if step + 1 < position_count
                    odd_domino_u = current_weight - 1
                    odd_domino_coefficient = coefficient * kernel.binomial_table[gap+1, odd_domino_u+1]

                    if step + 2 < position_count
                        even_domino_u = weights[step+2] - 1
                        following_odd_weight = weights[step+3]

                        # The odd position after the domino is retained.
                        for (child_digit, boundary_bit, binomial_u, sign) in kernel.odd_options[following_odd_weight]
                            next_child_code = child_code * base + UInt128(child_digit)
                            next_state_key = (next_child_code << 1) | UInt128(boundary_bit)
                            next_coefficient = odd_domino_coefficient * kernel.binomial_table[even_domino_u+1, binomial_u+1] * sign
                            add_coefficient_owned!(layers[mod(step+3, 4)+1], next_state_key, next_coefficient)
                        end
                    else
                        # The domino is the final pair.
                        child, child_sum, _ = unpack_child(child_code, base)
                        final_weight = total_weight - child_sum
                        add_coefficient_owned!(edges, (child, final_weight), odd_domino_coefficient)
                    end
                end
            end

        else
            # Even position: either retain it, or remove it together with the next odd position.
            for (state_key, coefficient) in current_layer
                iszero(coefficient) && continue
                child_code = state_key >> 1
                previous_boundary_bit = Int(state_key & UInt128(1))

                options = previous_boundary_bit == 0 ?
                    kernel.even_options_if_zero[current_weight] :
                    kernel.even_options_if_one[current_weight]

                # Retain the current even position.
                for (child_digit, boundary_bit, sign) in options
                    next_child_code = child_code * base + UInt128(child_digit)
                    next_state_key = (next_child_code << 1) | UInt128(boundary_bit)
                    next_coefficient = coefficient * sign
                    add_coefficient_owned!(layers[mod(step+1, 4)+1], next_state_key, next_coefficient)
                end

                # Remove the current even and the following odd position.
                if step + 1 < position_count
                    even_domino_u = current_weight - 1
                    odd_domino_u = weights[step+2] - 1
                    factor = kernel.binomial_table[even_domino_u+1, odd_domino_u+1]
                    next_coefficient = -coefficient * factor
                    add_coefficient_owned!(layers[mod(step+2, 4)+1], state_key, next_coefficient)
                end
            end
        end

        empty!(current_layer)
    end

    return remove_zero_coefficients!(edges)
end

function solve_recursive(weights::Tuple,
                         memo::Dict{Tuple,Dict{Tuple,BigInt}},
                         kernel::PackedKernel)
    haskey(memo, weights) && return memo[weights]

    if isempty(weights)
        result = Dict{Tuple,BigInt}(() => big(1))
        memo[weights] = result
        return result
    end

    edges = packed_transitions(weights, kernel)
    result = Dict{Tuple,BigInt}()

    for ((child, final_weight), edge_coefficient) in edges
        final_weight >= 2 || error("Drop1 produced a forbidden b_$final_weight term")
        child_result = solve_recursive(child, memo, kernel)

        for (child_word, child_coefficient) in child_result
            output_word = (child_word..., final_weight)
            add_product_coefficient!(result, output_word, edge_coefficient, child_coefficient)
        end
    end

    result = remove_zero_coefficients!(result)
    memo[weights] = result
    return result
end

function drop1_from_c(c)
    root = validate_c(c)
    fits_packed_state(root) || throw(ArgumentError("this c does not fit the UInt128 packed backend"))

    kernel = build_kernel(maximum(root))
    memo = Dict{Tuple,Dict{Tuple,BigInt}}()
    return solve_recursive(root, memo, kernel)
end

drop1(index) = drop1_from_c(index_to_c(index))


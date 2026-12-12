module Drop1Fast

using Printf

export index_to_c, transitions, drop1_from_c, drop1, format_result,
       self_test, benchmark_backends, benchmark_against

const TupleStateKey = Tuple{Tuple,UInt8}
const EdgeKey = Tuple{Tuple,Int}
const OddOption = NTuple{4,Int}   # (d, bit, u, sign)
const EvenOption = NTuple{3,Int}  # (d, bit, sign)

struct Kernel
    maxc::Int
    odd::Union{Nothing,Vector{Vector{OddOption}}}
    even0::Union{Nothing,Vector{Vector{EvenOption}}}
    even1::Union{Nothing,Vector{Vector{EvenOption}}}
    binom::Union{Nothing,Matrix{BigInt}}
end

mutable struct RunStats
    recursive_states::Int
    memo_hits::Int
    transition_calls::Int
    transition_edges::Int
    total_layer_states::Int
    max_layer_states::Int
    edge_updates::Int
    tuple_calls::Int
    packed_calls::Int
end
RunStats() = RunStats(0, 0, 0, 0, 0, 0, 0, 0, 0)

function validate_c(c)
    cc = Tuple(Int(x) for x in c)
    isempty(cc) && throw(ArgumentError("c must not be empty"))
    iseven(length(cc)) || throw(ArgumentError("length(c) must be even"))
    all(x -> x > 0, cc) || throw(ArgumentError("all entries of c must be positive"))
    return cc
end

function index_to_c(index)
    idx = Tuple(Int(x) for x in index)
    isempty(idx) && throw(ArgumentError("index must not be empty"))
    all(x -> x > 0, idx) || throw(ArgumentError("index entries must be positive"))
    idx[end] >= 2 || throw(ArgumentError("the last index entry must be at least 2"))

    c = Int[]
    ones = 0
    for x in idx
        if x == 1
            ones += 1
        else
            push!(c, ones + 1, x - 1)
            ones = 0
        end
    end
    return Tuple(c)
end

function make_kernel(maxc::Int)
    # Precomputation is worthwhile for the range used by the packed backend.
    # For larger entries, the tuple backend evaluates binomial coefficients on demand.
    maxc <= 128 || return Kernel(maxc, nothing, nothing, nothing, nothing)

    odd = [OddOption[] for _ in 1:maxc]
    even0 = [EvenOption[] for _ in 1:maxc]
    even1 = [EvenOption[] for _ in 1:maxc]

    for ci in 1:maxc
        for d in 1:ci
            a = ci - d
            for bit in 0:(a > 0 ? 1 : 0)
                u = a - bit
                sign = bit == 0 ? 1 : -1
                push!(odd[ci], (d, bit, u, sign))
                push!(even0[ci], (d, bit, sign))
                if bit == 0
                    push!(even1[ci], (d, bit, sign))
                end
            end
        end
    end

    binom = Matrix{BigInt}(undef, maxc, maxc)
    for g in 0:maxc-1, u in 0:maxc-1
        binom[g+1, u+1] = binomial(big(g + u), g)
    end
    return Kernel(maxc, odd, even0, even1, binom)
end

@inline function gamma_binom(kernel::Kernel, g::Int, u::Int)
    if kernel.binom === nothing
        return binomial(big(g + u), g)
    end
    return @inbounds kernel.binom[g+1, u+1]
end

@inline function add_coeff!(dict::Dict{K,BigInt}, key::K, value::BigInt) where {K}
    if haskey(dict, key)
        dict[key] = dict[key] + value
    else
        dict[key] = value
    end
    return nothing
end

@inline tuple_sum(t::Tuple) = foldl(+, t; init=0)

function product_at_least(c::Tuple, limit::Int)
    p = 1
    for x in c
        p >= cld(limit, x) && return true
        p *= x
    end
    return false
end

function can_pack(c::Tuple)
    maxc = maximum(c)
    maxc <= 128 || return false
    base = UInt128(maxc + 1)
    limit = UInt128(1) << 127
    power = one(UInt128)
    for _ in eachindex(c)
        power > limit ÷ base && return false
        power *= base
    end
    return power <= limit
end

function choose_backend(c::Tuple, backend::Symbol, kernel::Kernel)
    backend in (:auto, :tuple, :packed) ||
        throw(ArgumentError("backend must be :auto, :tuple, or :packed"))

    if backend === :tuple
        return :tuple
    elseif backend === :packed
        (kernel.odd !== nothing && can_pack(c)) ||
            throw(ArgumentError("this c does not fit the UInt128 packed backend"))
        return :packed
    end

    return kernel.odd !== nothing && product_at_least(c, 1000) && can_pack(c) ? :packed : :tuple
end

choose_backend(c::Tuple, backend::Symbol) =
    choose_backend(c, backend, make_kernel(maximum(c)))

function clean_edges(out::Dict{EdgeKey,BigInt})
    result = Dict{EdgeKey,BigInt}()
    for (key, value) in out
        iszero(value) || (result[key] = value)
    end
    return result
end

function transitions_tuple(c::Tuple, kernel::Kernel; collect_stats::Bool=false)
    n = length(c)
    total = sum(c)
    layers = [Dict{TupleStateKey,BigInt}() for _ in 1:4]
    layers[1][((), 0x00)] = big(1)
    out = Dict{EdgeKey,BigInt}()
    counts = collect_stats ? zeros(Int, n + 1) : Int[]
    updates = 0

    for p in 0:n
        current = layers[mod(p, 4) + 1]
        collect_stats && (counts[p+1] = length(current))

        if p == n
            for ((child, _), coefficient) in current
                m = total - tuple_sum(child)
                if length(child) < n || m > 0
                    add_coeff!(out, (child, m), coefficient)
                end
            end
            break
        end

        ci = c[p+1]
        if iseven(p)
            # Original position p+1 is odd.
            for ((child, previous_bit), coefficient) in current
                iszero(coefficient) && continue
                g = p == 0 ? 0 : c[p] - child[end] - Int(previous_bit)

                # Choice 1: retain this odd position.
                for d in 1:ci
                    a = ci - d
                    maxbit = a > 0 ? 1 : 0
                    for bit in 0:maxbit
                        u = a - bit
                        value = bit == 0 ? coefficient : -coefficient
                        if p > 0
                            value *= gamma_binom(kernel, g, u)
                        end
                        key = ((child..., d), UInt8(bit))
                        add_coeff!(layers[mod(p+1, 4)+1], key, value)
                        collect_stats && (updates += 1)
                    end
                end

                # Choice 2: OE domino at p+1,p+2.
                # The next odd position p+3 is forced to be retained.
                if p + 1 < n
                    u_odd_domino = ci - 1
                    value0 = p == 0 ? coefficient :
                             coefficient * gamma_binom(kernel, g, u_odd_domino)

                    if p + 2 < n
                        u_even_domino = c[p+2] - 1
                        next_c = c[p+3]
                        for d in 1:next_c
                            a = next_c - d
                            maxbit = a > 0 ? 1 : 0
                            for bit in 0:maxbit
                                u = a - bit
                                value = value0 * gamma_binom(kernel, u_even_domino, u)
                                bit == 1 && (value = -value)
                                key = ((child..., d), UInt8(bit))
                                add_coeff!(layers[mod(p+3, 4)+1], key, value)
                                collect_stats && (updates += 1)
                            end
                        end
                    else
                        # The OE domino is the final pair (n-1,n).
                        m = total - tuple_sum(child)
                        add_coeff!(out, (child, m), value0)
                    end
                end
            end

        else
            # Original position p+1 is even.
            for ((child, first_bit), coefficient) in current
                iszero(coefficient) && continue

                # Choice 1: retain this even position.
                for d in 1:ci
                    a = ci - d
                    maxbit = (first_bit == 0x01 || a == 0) ? 0 : 1
                    for bit in 0:maxbit
                        value = bit == 0 ? coefficient : -coefficient
                        key = ((child..., d), UInt8(bit))
                        add_coeff!(layers[mod(p+1, 4)+1], key, value)
                        collect_stats && (updates += 1)
                    end
                end

                # Choice 2: EO domino at p+1,p+2.
                if p + 1 < n
                    u_even = ci - 1
                    u_odd = c[p+2] - 1
                    value = -coefficient * gamma_binom(kernel, u_even, u_odd)
                    key = (child, first_bit)
                    add_coeff!(layers[mod(p+2, 4)+1], key, value)
                    collect_stats && (updates += 1)
                end
            end
        end

        empty!(current)
    end

    result = clean_edges(out)
    if !collect_stats
        return result
    end

    return result, (
        layer_states=Tuple(counts),
        total_layer_states=sum(counts),
        max_layer_states=maximum(counts),
        edge_updates=updates,
        aggregated_edges=length(result),
        backend=:tuple,
    )
end

function unpack_child(code::UInt128, base::UInt128)
    digits = Int[]
    child_sum = 0
    while code != 0
        code, digit = divrem(code, base)
        d = Int(digit)
        push!(digits, d)
        child_sum += d
    end
    reverse!(digits)
    return Tuple(digits), child_sum, length(digits)
end

function transitions_packed(c::Tuple, kernel::Kernel; collect_stats::Bool=false)
    kernel.odd === nothing && throw(ArgumentError("packed backend requires max(c) <= 128"))

    n = length(c)
    total = sum(c)
    base_int = maximum(c) + 1
    base = UInt128(base_int)
    layers = [Dict{UInt128,BigInt}() for _ in 1:4]
    layers[1][UInt128(0)] = big(1)  # (child code << 1) | boundary bit
    out = Dict{EdgeKey,BigInt}()
    counts = collect_stats ? zeros(Int, n + 1) : Int[]
    updates = 0

    odd_options = kernel.odd::Vector{Vector{OddOption}}
    even0_options = kernel.even0::Vector{Vector{EvenOption}}
    even1_options = kernel.even1::Vector{Vector{EvenOption}}
    binom = kernel.binom::Matrix{BigInt}

    for p in 0:n
        current = layers[mod(p, 4) + 1]
        collect_stats && (counts[p+1] = length(current))

        if p == n
            for (key, coefficient) in current
                code = key >> 1
                child, child_sum, child_length = unpack_child(code, base)
                m = total - child_sum
                if child_length < n || m > 0
                    add_coeff!(out, (child, m), coefficient)
                end
            end
            break
        end

        ci = c[p+1]
        if iseven(p)
            # Original position p+1 is odd.
            if p == 0
                for (key, coefficient) in current
                    iszero(coefficient) && continue
                    code = key >> 1

                    for (d, bit, _u, sign) in odd_options[ci]
                        child_code = code * base + UInt128(d)
                        key2 = (child_code << 1) | UInt128(bit)
                        add_coeff!(layers[2], key2, coefficient * sign)
                        collect_stats && (updates += 1)
                    end

                    if p + 1 < n
                        u_even_domino = c[p+2] - 1
                        if p + 2 < n
                            next_c = c[p+3]
                            for (d, bit, u, sign) in odd_options[next_c]
                                child_code = code * base + UInt128(d)
                                key2 = (child_code << 1) | UInt128(bit)
                                value = coefficient * binom[u_even_domino+1, u+1] * sign
                                add_coeff!(layers[4], key2, value)
                                collect_stats && (updates += 1)
                            end
                        else
                            m = total
                            add_coeff!(out, ((), m), coefficient)
                        end
                    end
                end
            else
                for (key, coefficient) in current
                    iszero(coefficient) && continue
                    code = key >> 1
                    previous_bit = Int(key & UInt128(1))
                    previous_d = Int(code % base)
                    g = c[p] - previous_d - previous_bit

                    for (d, bit, u, sign) in odd_options[ci]
                        child_code = code * base + UInt128(d)
                        key2 = (child_code << 1) | UInt128(bit)
                        value = coefficient * sign * binom[g+1, u+1]
                        add_coeff!(layers[mod(p+1, 4)+1], key2, value)
                        collect_stats && (updates += 1)
                    end

                    if p + 1 < n
                        u_odd_domino = ci - 1
                        value0 = coefficient * binom[g+1, u_odd_domino+1]
                        if p + 2 < n
                            u_even_domino = c[p+2] - 1
                            next_c = c[p+3]
                            for (d, bit, u, sign) in odd_options[next_c]
                                child_code = code * base + UInt128(d)
                                key2 = (child_code << 1) | UInt128(bit)
                                value = value0 * binom[u_even_domino+1, u+1] * sign
                                add_coeff!(layers[mod(p+3, 4)+1], key2, value)
                                collect_stats && (updates += 1)
                            end
                        else
                            child, child_sum, _ = unpack_child(code, base)
                            m = total - child_sum
                            add_coeff!(out, (child, m), value0)
                        end
                    end
                end
            end

        else
            for (key, coefficient) in current
                iszero(coefficient) && continue
                code = key >> 1
                beta = Int(key & UInt128(1))
                options = beta == 0 ? even0_options[ci] : even1_options[ci]

                for (d, bit, sign) in options
                    child_code = code * base + UInt128(d)
                    key2 = (child_code << 1) | UInt128(bit)
                    add_coeff!(layers[mod(p+1, 4)+1], key2, coefficient * sign)
                    collect_stats && (updates += 1)
                end

                if p + 1 < n
                    u_even = ci - 1
                    u_odd = c[p+2] - 1
                    factor = binom[u_even+1, u_odd+1]
                    add_coeff!(layers[mod(p+2, 4)+1], key, -coefficient * factor)
                    collect_stats && (updates += 1)
                end
            end
        end

        empty!(current)
    end

    result = clean_edges(out)
    if !collect_stats
        return result
    end

    return result, (
        layer_states=Tuple(counts),
        total_layer_states=sum(counts),
        max_layer_states=maximum(counts),
        edge_updates=updates,
        aggregated_edges=length(result),
        backend=:packed,
    )
end

function _transitions(c::Tuple, kernel::Kernel, backend::Symbol; collect_stats::Bool=false)
    selected = choose_backend(c, backend, kernel)
    if selected === :packed
        return transitions_packed(c, kernel; collect_stats=collect_stats)
    end
    return transitions_tuple(c, kernel; collect_stats=collect_stats)
end

function transitions(c; with_stats::Bool=false, backend::Symbol=:auto)
    cc = validate_c(c)
    kernel = make_kernel(maximum(cc))
    return _transitions(cc, kernel, backend; collect_stats=with_stats)
end

function finish_stats(stats::RunStats, result::Dict{Tuple,BigInt}, root::Tuple)
    return (
        recursive_states=stats.recursive_states,
        memo_hits=stats.memo_hits,
        transition_calls=stats.transition_calls,
        transition_edges=stats.transition_edges,
        total_layer_states=stats.total_layer_states,
        max_layer_states=stats.max_layer_states,
        edge_updates=stats.edge_updates,
        tuple_calls=stats.tuple_calls,
        packed_calls=stats.packed_calls,
        output_terms=length(result),
        max_output_depth=foldl(max, (length(w) for w in keys(result)); init=0),
        output_weight_check=all(tuple_sum(w) == sum(root) for w in keys(result)),
    )
end

function solve_recursive(c::Tuple, memo::Dict{Tuple,Dict{Tuple,BigInt}},
                         kernel::Kernel, backend::Symbol, stats::Union{Nothing,RunStats})
    if haskey(memo, c)
        stats !== nothing && (stats.memo_hits += 1)
        return memo[c]
    end

    stats !== nothing && (stats.recursive_states += 1)

    if isempty(c)
        result = Dict{Tuple,BigInt}(() => big(1))
        memo[c] = result
        return result
    end

    if stats === nothing
        edges = _transitions(c, kernel, backend)
    else
        edges, layer = _transitions(c, kernel, backend; collect_stats=true)
        stats.transition_calls += 1
        stats.transition_edges += length(edges)
        stats.total_layer_states += layer.total_layer_states
        stats.max_layer_states = max(stats.max_layer_states, layer.max_layer_states)
        stats.edge_updates += layer.edge_updates
        if layer.backend === :packed
            stats.packed_calls += 1
        else
            stats.tuple_calls += 1
        end
    end

    result = Dict{Tuple,BigInt}()
    for ((child, m), edge_coefficient) in edges
        m >= 2 || error("Drop1 produced a forbidden b_$m term")
        child_result = solve_recursive(child, memo, kernel, backend, stats)
        for (word, child_coefficient) in child_result
            add_coeff!(result, (word..., m), edge_coefficient * child_coefficient)
        end
    end

    clean_result = Dict{Tuple,BigInt}()
    for (word, coefficient) in result
        iszero(coefficient) || (clean_result[word] = coefficient)
    end
    memo[c] = clean_result
    return clean_result
end

function drop1_from_c(c; with_stats::Bool=false, backend::Symbol=:auto)
    root = validate_c(c)
    kernel = make_kernel(maximum(root))
    memo = Dict{Tuple,Dict{Tuple,BigInt}}()
    stats = with_stats ? RunStats() : nothing
    result = solve_recursive(root, memo, kernel, backend, stats)
    return with_stats ? (result, finish_stats(stats, result, root)) : result
end

drop1(index; kwargs...) = drop1_from_c(index_to_c(index); kwargs...)

function format_result(result::AbstractDict)
    words = collect(keys(result))
    sort!(words)
    parts = String[]
    for word in words
        coefficient = result[word]
        iszero(coefficient) && continue
        monomial = isempty(word) ? "1" : join(("b$(k)" for k in word), " ")
        body = abs(coefficient) == 1 ? monomial : "$(abs(coefficient))*$(monomial)"
        if isempty(parts)
            push!(parts, coefficient < 0 ? "-" * body : body)
        else
            push!(parts, coefficient < 0 ? " - " * body : " + " * body)
        end
    end
    return isempty(parts) ? "0" : join(parts)
end

function self_test()
    tests = (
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

    for (c, expected) in tests
        tuple_result = drop1_from_c(c; backend=:tuple)
        tuple_result == expected || error("tuple self-test failed for c=$c")
        if can_pack(validate_c(c))
            packed_result = drop1_from_c(c; backend=:packed)
            packed_result == expected || error("packed self-test failed for c=$c")
        end
        auto_result = drop1_from_c(c; backend=:auto)
        auto_result == expected || error("auto self-test failed for c=$c")
    end
    return true
end

function median_time(f, repeats::Int)
    times = Float64[]
    for _ in 1:repeats
        GC.gc()
        t0 = time_ns()
        f()
        push!(times, (time_ns() - t0) / 1.0e9)
    end
    sort!(times)
    return times[(length(times) + 1) ÷ 2]
end

function benchmark_backends(cases=nothing; repeats::Int=3)
    if cases === nothing
        cases = (
            ("uniform-8", (2, 2, 2, 2, 2, 2, 2, 2)),
            ("uniform-10", ntuple(_ -> 2, 10)),
            ("uniform-12", ntuple(_ -> 2, 12)),
            ("periodic-12", (1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3)),
            ("irregular-8", (2, 1, 4, 3, 2, 1, 4, 3)),
            ("sparse-12", (3, 1, 3, 1, 3, 1, 3, 1, 3, 1, 3, 1)),
        )
    end

    println("case | tuple | packed | auto | terms | selected")
    println("--- | ---: | ---: | ---: | ---: | ---")

    for (label, c) in cases
        c = validate_c(c)
        reference = drop1_from_c(c; backend=:tuple)
        t_tuple = median_time(() -> drop1_from_c(c; backend=:tuple), repeats)

        if can_pack(c)
            packed_result = drop1_from_c(c; backend=:packed)
            packed_result == reference || error("packed/tuple mismatch for $label")
            t_packed = median_time(() -> drop1_from_c(c; backend=:packed), repeats)
            packed_text = @sprintf("%.6f s", t_packed)
        else
            t_packed = NaN
            packed_text = "n/a"
        end

        auto_result = drop1_from_c(c; backend=:auto)
        auto_result == reference || error("auto/tuple mismatch for $label")
        t_auto = median_time(() -> drop1_from_c(c; backend=:auto), repeats)
        selected = choose_backend(c, :auto, make_kernel(maximum(c)))
        println("$label | $(round(t_tuple; sigdigits=4)) s | $packed_text | $(round(t_auto; sigdigits=4)) s | $(length(reference)) | $selected")
    end
    return nothing
end


function benchmark_against(reference::Function, cases=nothing; repeats::Int=3)
    if cases === nothing
        cases = (
            ("uniform-8", (2, 2, 2, 2, 2, 2, 2, 2)),
            ("uniform-10", ntuple(_ -> 2, 10)),
            ("uniform-12", ntuple(_ -> 2, 12)),
            ("periodic-12", (1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3)),
            ("irregular-8", (2, 1, 4, 3, 2, 1, 4, 3)),
            ("sparse-12", (3, 1, 3, 1, 3, 1, 3, 1, 3, 1, 3, 1)),
        )
    end

    println("case | reference | Drop1Fast | speedup | terms")
    println("--- | ---: | ---: | ---: | ---:")

    for (label, raw_c) in cases
        c = validate_c(raw_c)
        expected = reference(c)
        actual = drop1_from_c(c; backend=:packed)
        actual == expected || error("reference/Drop1Fast mismatch for $label")

        reference_time = median_time(() -> reference(c), repeats)
        fast_time = median_time(() -> drop1_from_c(c; backend=:packed), repeats)
        println("$label | $(round(reference_time; sigdigits=4)) s | " *
                "$(round(fast_time; sigdigits=4)) s | " *
                "$(round(reference_time / fast_time; sigdigits=4))x | $(length(actual))")
    end
    return nothing
end

end # module Drop1Fast

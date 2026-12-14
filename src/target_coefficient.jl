# Direct coefficient recurrence from the defining recurrence for D(c).
#
# For a target word l, the x^q terms only change its last component, while
# the y*x^(q-1) terms append e_q and therefore require q == last(l).
# A and B are enumerated by their disjoint adjacent-pair blocks, not by masks
# over all subsets of [length(c)].

function pseq_target_ab_walk!(
    contributions::Dict{Tuple,Int},
    child::Vector{T},
    c::Tuple,
    groups::Vector{Tuple{Int,Int}},
    suffix_capacity::Vector{Int},
    group_index::Int,
    selected_count::Int,
    b_count::Int,
    q::Int,
    evenodd::Bool,
) where {T<:Integer}
    selected_count > q && return nothing
    remaining_capacity = group_index <= length(groups) ?
        suffix_capacity[group_index] : 0
    selected_count + remaining_capacity < q && return nothing

    if group_index > length(groups)
        selected_count == q || return nothing
        sign = evenodd ?
            (iseven(b_count) ? -1 : 1) :
            (iseven(b_count) ? 1 : -1)
        key = Tuple(child)
        contributions[key] = Base.Checked.checked_add(
            get(contributions, key, 0), sign,
        )
        return nothing
    end

    left, right = @inbounds groups[group_index]
    old_length = length(child)

    # Select neither A nor B at this block.
    push!(child, @inbounds(c[left]))
    if right != 0
        push!(child, @inbounds(c[right]))
    end
    pseq_target_ab_walk!(
        contributions, child, c, groups, suffix_capacity,
        group_index + 1, selected_count, b_count, q, evenodd,
    )
    resize!(child, old_length)

    if right != 0
        left_value = @inbounds c[left]
        right_value = @inbounds c[right]

        # A can select a whole adjacent pair, and only when both entries are 1.
        if selected_count + 2 <= q &&
           isone(left_value) && isone(right_value)
            pseq_target_ab_walk!(
                contributions, child, c, groups, suffix_capacity,
                group_index + 1, selected_count + 2, b_count, q, evenodd,
            )
        end

        # B may select at most one position in the forbidden adjacent pair.
        if selected_count < q && left_value > one(T)
            push!(child, left_value - one(T))
            push!(child, right_value)
            pseq_target_ab_walk!(
                contributions, child, c, groups, suffix_capacity,
                group_index + 1, selected_count + 1, b_count + 1, q, evenodd,
            )
            resize!(child, old_length)
        end

        if selected_count < q && right_value > one(T)
            push!(child, left_value)
            push!(child, right_value - one(T))
            pseq_target_ab_walk!(
                contributions, child, c, groups, suffix_capacity,
                group_index + 1, selected_count + 1, b_count + 1, q, evenodd,
            )
            resize!(child, old_length)
        end
    else
        value = @inbounds c[left]
        if selected_count < q && value > one(T)
            push!(child, value - one(T))
            pseq_target_ab_walk!(
                contributions, child, c, groups, suffix_capacity,
                group_index + 1, selected_count + 1, b_count + 1, q, evenodd,
            )
            resize!(child, old_length)
        end
    end

    return nothing
end

function pseq_target_predecessors(
    c::Tuple,
    q::Int,
    evenodd::Bool,
    ::Type{T},
) where {T<:Integer}
    q >= 1 || throw(ArgumentError("q must be positive"))
    n = length(c)
    iseven(n) || error("target recurrence received an odd-length c state")

    groups = Tuple{Int,Int}[]
    if evenodd
        # A-pairs and forbidden B-pairs: (2,3), (4,5), ..., (n-2,n-1).
        # Positions 1 and n are singleton B blocks.
        sizehint!(groups, n ÷ 2 + 1)
        if n > 0
            push!(groups, (1, 0))
            for left in 2:2:(n - 2)
                push!(groups, (left, left + 1))
            end
            push!(groups, (n, 0))
        end
    else
        # A-pairs and forbidden B-pairs: (1,2), (3,4), ..., (n-1,n).
        sizehint!(groups, n ÷ 2)
        for left in 1:2:n
            push!(groups, (left, left + 1))
        end
    end

    group_count = length(groups)
    suffix_capacity = zeros(Int, group_count + 1)
    for i in group_count:-1:1
        left, right = @inbounds groups[i]
        capacity = if right == 0
            (@inbounds(c[left])) > one(T) ? 1 : 0
        elseif isone(@inbounds(c[left])) && isone(@inbounds(c[right]))
            2
        elseif (@inbounds(c[left])) > one(T) || (@inbounds(c[right])) > one(T)
            1
        else
            0
        end
        suffix_capacity[i] = suffix_capacity[i + 1] + capacity
    end

    contributions = Dict{Tuple,Int}()
    child = Vector{T}()
    sizehint!(child, n)
    pseq_target_ab_walk!(
        contributions, child, c, groups, suffix_capacity,
        1, 0, 0, q, evenodd,
    )
    filter!(pair -> !iszero(pair.second), contributions)
    return contributions
end

@inline function pseq_target_accumulate(
    ::Type{Int128},
    total::Int128,
    value::Int128,
    multiplicity::Int,
)
    product = Base.Checked.checked_mul(value, Int128(multiplicity))
    return Base.Checked.checked_add(total, product)
end

@inline function pseq_target_accumulate(
    ::Type{BigInt},
    total::BigInt,
    value::BigInt,
    multiplicity::Int,
)
    if multiplicity == 1
        InPlace.add!(total, total, value)
    elseif multiplicity == -1
        InPlace.sub!(total, total, value)
    else
        InPlace.addmul!(total, value, BigInt(multiplicity))
    end
    return total
end

function pseq_target_predecessors_cached!(
    cache::Dict{Tuple,Dict{Tuple,Int}},
    c::Tuple,
    q::Int,
    evenodd::Bool,
    ::Type{T},
) where {T<:Integer}
    key = (c, q, evenodd)
    return get!(cache, key) do
        pseq_target_predecessors(c, q, evenodd, T)
    end
end

function pseq_target_coefficient_recursive(
    c::Tuple,
    term::Tuple,
    ::Type{T},
    ::Type{C},
    coefficient_cache::Dict{Tuple,C},
    predecessor_cache::Dict{Tuple,Dict{Tuple,Int}},
) where {T<:Integer,C<:Integer}
    c = pseq_matrix_canonical_state(c)
    key = (c, term)
    cached = get(coefficient_cache, key, nothing)
    cached === nothing || return cached

    if isempty(c)
        result = isempty(term) ? one(C) : zero(C)
        coefficient_cache[key] = result
        return result
    elseif length(c) == 1 && isone(c[1])
        result = isempty(term) ? one(C) : zero(C)
        coefficient_cache[key] = result
        return result
    elseif isempty(term)
        coefficient_cache[key] = zero(C)
        return zero(C)
    end

    last_target = term[end]
    prefix = Base.front(term)
    total = zero(C)

    # When the last component is 2, the two e_2 sums cancel for every
    # non-adjacent B-pair. Their sum is exactly the adjacent-pair recurrence.
    if last_target == convert(T, 2)
        n = length(c)
        iseven(n) || error("adjacent-pair recurrence received an odd-length c state")
        for i in 1:(n - 1)
            left = @inbounds c[i]
            right = @inbounds c[i + 1]

            if isone(left) && isone(right)
                child = pseq_target_delete_adjacent_pair(c, i, T)
                sign = isodd(i) ? 1 : -1
            elseif left > one(T) && right > one(T)
                child = pseq_target_decrement_adjacent_pair(c, i, T)
                sign = isodd(i) ? -1 : 1
            else
                continue
            end

            value = pseq_target_coefficient_recursive(
                child, prefix, T, C,
                coefficient_cache, predecessor_cache,
            )
            iszero(value) && continue
            total = pseq_target_accumulate(C, total, value, sign)
        end
        coefficient_cache[key] = total
        return total
    end

    # D(c') * x^q: decrease the last target component by q.
    # This branch is empty when the last target component is 2.
    qmax = Int(min(last_target - convert(T, 2), convert(T, length(c))))
    for q in 1:qmax
        predecessors = pseq_target_predecessors_cached!(
            predecessor_cache, c, q, true, T,
        )
        isempty(predecessors) && continue
        next_term = (prefix..., last_target - convert(T, q))

        for (child, multiplicity) in predecessors
            value = pseq_target_coefficient_recursive(
                child, next_term, T, C,
                coefficient_cache, predecessor_cache,
            )
            iszero(value) && continue
            total = pseq_target_accumulate(C, total, value, multiplicity)
        end
    end

    # D(c') * e_q: the final target component must equal q.
    if last_target <= length(c)
        q = Int(last_target)

        # Even-odd A, sign (-1)^(|B|-1).
        predecessors = pseq_target_predecessors_cached!(
            predecessor_cache, c, q, true, T,
        )
        for (child, multiplicity) in predecessors
            value = pseq_target_coefficient_recursive(
                child, prefix, T, C,
                coefficient_cache, predecessor_cache,
            )
            iszero(value) && continue
            total = pseq_target_accumulate(C, total, value, multiplicity)
        end

        # Odd-even A, sign (-1)^|B|.
        predecessors = pseq_target_predecessors_cached!(
            predecessor_cache, c, q, false, T,
        )
        for (child, multiplicity) in predecessors
            value = pseq_target_coefficient_recursive(
                child, prefix, T, C,
                coefficient_cache, predecessor_cache,
            )
            iszero(value) && continue
            total = pseq_target_accumulate(C, total, value, multiplicity)
        end
    end

    coefficient_cache[key] = total
    return total
end

function pseq_target_delete_adjacent_pair(
    c::Tuple,
    i::Int,
    ::Type{T},
) where {T<:Integer}
    n = length(c)
    child = Vector{T}(undef, n - 2)
    position = 1
    for j in 1:n
        (j == i || j == i + 1) && continue
        @inbounds child[position] = c[j]
        position += 1
    end
    return Tuple(child)
end

function pseq_target_decrement_adjacent_pair(
    c::Tuple,
    i::Int,
    ::Type{T},
) where {T<:Integer}
    n = length(c)
    child = Vector{T}(undef, n)
    for j in 1:n
        value = @inbounds c[j]
        if j == i || j == i + 1
            value -= one(T)
        end
        @inbounds child[j] = value
    end
    return Tuple(child)
end


# Encode an all-2 recurrence state as fixed-width digits in a UInt128.
# Each entry c[i] is stored as c[i]-1, and a sentinel bit above the digits
# records the current length. This works for arbitrary positive c entries
# whenever the packed representation fits; otherwise the tuple backend is used.
@inline function pseq_target_all_twos_canonical_packed(
    state::UInt128,
    width::Int,
    digit_mask::UInt128,
)
    n = (127 - leading_zeros(state)) ÷ width
    for i in 0:(n ÷ 2 - 1)
        left = (state >> (width * i)) & digit_mask
        right = (state >> (width * (n - i - 1))) & digit_mask
        left == right && continue
        left < right && return state

        reversed = one(UInt128) << (width * n)
        for j in 0:(n - 1)
            digit = (state >> (width * j)) & digit_mask
            reversed |= digit << (width * (n - j - 1))
        end
        return reversed
    end
    return state
end

@inline function pseq_target_all_twos_packed_recursive(
    state::UInt128,
    width::Int,
    digit_mask::UInt128,
    ::Type{C},
    cache::Dict{UInt128,C},
) where {C<:Integer}
    state = pseq_target_all_twos_canonical_packed(
        state, width, digit_mask,
    )
    cached = get(cache, state, nothing)
    cached === nothing || return cached

    # The sentinel is the highest set bit, at position width * length(c).
    n = (127 - leading_zeros(state)) ÷ width
    if iszero(n)
        cache[state] = one(C)
        return one(C)
    end

    total = zero(C)
    for i0 in 0:(n - 2)
        shift = width * i0
        left = (state >> shift) & digit_mask
        right = (state >> (shift + width)) & digit_mask

        if iszero(left) && iszero(right)
            # Delete the adjacent pair and shift the suffix, including the
            # sentinel, two digit positions to the left.
            low_mask = (one(UInt128) << shift) - one(UInt128)
            low = state & low_mask
            high = state >> (shift + 2 * width)
            child = low | (high << shift)
            sign = iseven(i0) ? 1 : -1
        elseif !iszero(left) && !iszero(right)
            # Decrement both entries; each encoded digit is c[i]-1.
            unit = one(UInt128) << shift
            child = state - unit - (unit << width)
            sign = iseven(i0) ? -1 : 1
        else
            continue
        end

        value = pseq_target_all_twos_packed_recursive(
            child, width, digit_mask, C, cache,
        )
        iszero(value) && continue
        total = pseq_target_accumulate(C, total, value, sign)
    end

    cache[state] = total
    return total
end

function pseq_target_all_twos_packed(
    c::Tuple,
    ::Type{T},
    ::Type{C},
) where {T<:Integer,C<:Integer}
    c = pseq_matrix_canonical_state(c)
    n = length(c)
    iseven(n) || error("all-2 recurrence received an odd-length c state")

    max_value = maximum(c; init=one(T))
    width = max(1, ndigits(max_value - one(T); base=2))
    n * width <= 127 || return nothing

    digit_mask = (one(UInt128) << width) - one(UInt128)
    state = one(UInt128) << (n * width)
    for i in 1:n
        digit = UInt128(@inbounds(c[i] - one(T)))
        state |= digit << (width * (i - 1))
    end

    cache = Dict{UInt128,C}()
    return pseq_target_all_twos_packed_recursive(
        state, width, digit_mask, C, cache,
    )
end

function pseq_target_all_twos_recursive(
    c::Tuple,
    ::Type{T},
    ::Type{C},
    cache::Dict{Tuple,C},
) where {T<:Integer,C<:Integer}
    c = pseq_matrix_canonical_state(c)
    cached = get(cache, c, nothing)
    cached === nothing || return cached

    if isempty(c)
        cache[c] = one(C)
        return one(C)
    end

    n = length(c)
    iseven(n) || error("all-2 recurrence received an odd-length c state")
    total = zero(C)
    for i in 1:(n - 1)
        left = @inbounds c[i]
        right = @inbounds c[i + 1]

        if isone(left) && isone(right)
            child = pseq_target_delete_adjacent_pair(c, i, T)
            value = pseq_target_all_twos_recursive(child, T, C, cache)
            sign = isodd(i) ? 1 : -1
        elseif left > one(T) && right > one(T)
            child = pseq_target_decrement_adjacent_pair(c, i, T)
            value = pseq_target_all_twos_recursive(child, T, C, cache)
            sign = isodd(i) ? -1 : 1
        else
            continue
        end

        iszero(value) && continue
        total = pseq_target_accumulate(C, total, value, sign)
    end

    cache[c] = total
    return total
end

function pseq_target_coefficient(
    weights::Vector{T},
    term::Vector{T},
    ::Type{C},
) where {T<:Integer,C<:Integer}
    if all(isone_value -> isone_value == convert(T, 2), term)
        packed_result = pseq_target_all_twos_packed(Tuple(weights), T, C)
        packed_result === nothing || return packed_result
        cache = Dict{Tuple,C}()
        return pseq_target_all_twos_recursive(Tuple(weights), T, C, cache)
    end

    matrix_result = pseq_matrix_target_coefficient(
        weights, term, C; algorithm=:recursive,
    )
    matrix_result === nothing || return matrix_result

    coefficient_cache = Dict{Tuple,C}()
    predecessor_cache = Dict{Tuple,Dict{Tuple,Int}}()
    return pseq_target_coefficient_recursive(
        Tuple(weights),
        Tuple(term),
        T,
        C,
        coefficient_cache,
        predecessor_cache,
    )
end

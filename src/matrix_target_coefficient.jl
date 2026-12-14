# Generic target-only recursion from the matrix formula for the classical
# Drop1 operator.  The target is peeled from right to left.
#
# For A in the partial-domino tilings T(S), the local matrix entry is
#   (-1)^eo(A) x^kappa(A) (x-1)^(kappa(A)-1)
#       * t_hat^A * P_{S\\A} / P^*_{S}.
# We only need its highest x-degree part: [x^(|a|-1)] [t^a](...).  Expanding
# each domino factor x(x-1)*t_hat_i*t_hat_j shows that this coefficient is
# a signed edge-partition function on the union of two matchings.
#
# A local edge has multiplicity q>=0.  Edges from P_{S\\A} have q in {0,1}
# and sign (-1)^q; edges from (P^*_S)^(-1) have q>=0 and sign +1.
# At vertex i, with b_i=1_{i in A}, the factor is
#   binomial(a_i-1, b_i + q_left + q_right - 1),
# with the convention that it is 1 for a_i=b_i=q_left=q_right=0.
# The union graph has maximum degree two, so its components are paths (or
# two-edge cycles in a degenerate overlap); each component is evaluated by a
# small transfer DP.

struct PSeqTargetPath
    vertices::Vector{Int}
    edge_types::Vector{UInt8} # 0x01: numerator (q=0 or 1, sign -); 0x00: denominator (q>=0)
    cycle::Bool
end

struct PSeqTargetPattern
    in_a::BitVector
    remaining_vertices::Vector{Int}
    components::Vector{PSeqTargetPath}
    even_dominoes::Int
end

function pseq_target_other_vertex(
    edges::Vector{Tuple{Int,Int,UInt8}},
    edge_id::Int,
    vertex::Int,
)
    left, right, _ = @inbounds edges[edge_id]
    return left == vertex ? right : left
end

function pseq_target_pattern_components(
    n::Int,
    a_vertices::Vector{Int},
)
    in_a = falses(n)
    for i in a_vertices
        @inbounds in_a[i] = true
    end

    remaining = Int[]
    sizehint!(remaining, n - length(a_vertices))
    for i in 1:n
        @inbounds !in_a[i] && push!(remaining, i)
    end

    edges = Tuple{Int,Int,UInt8}[]
    sizehint!(edges, n)
    # Odd-index dominoes of S\\A, from P_{S\\A}.
    for j in 1:2:(length(remaining) - 1)
        push!(edges, (remaining[j], remaining[j + 1], 0x01))
    end
    # Even-index dominoes of S, from (P^*_S)^(-1).
    for i in 2:2:(n - 1)
        push!(edges, (i, i + 1, 0x00))
    end

    adjacency = [Int[] for _ in 1:n]
    for edge_id in eachindex(edges)
        left, right, _ = @inbounds edges[edge_id]
        push!(@inbounds(adjacency[left]), edge_id)
        push!(@inbounds(adjacency[right]), edge_id)
    end

    visited = falses(n)
    components = PSeqTargetPath[]
    sizehint!(components, n)

    for root in 1:n
        @inbounds visited[root] && continue

        stack = Int[root]
        component_vertices = Int[]
        visited[root] = true
        while !isempty(stack)
            vertex = pop!(stack)
            push!(component_vertices, vertex)
            for edge_id in @inbounds adjacency[vertex]
                next_vertex = pseq_target_other_vertex(edges, edge_id, vertex)
                if !(@inbounds visited[next_vertex])
                    @inbounds visited[next_vertex] = true
                    push!(stack, next_vertex)
                end
            end
        end

        endpoint = 0
        for vertex in component_vertices
            if length(@inbounds adjacency[vertex]) == 1
                endpoint = vertex
                break
            end
        end

        if endpoint != 0
            path_vertices = Int[]
            path_types = UInt8[]
            current = endpoint
            previous_edge = 0
            while true
                push!(path_vertices, current)
                next_edge = 0
                for edge_id in @inbounds adjacency[current]
                    if edge_id != previous_edge
                        next_edge = edge_id
                        break
                    end
                end
                next_edge == 0 && break

                push!(path_types, (@inbounds edges[next_edge])[3])
                current = pseq_target_other_vertex(edges, next_edge, current)
                previous_edge = next_edge
            end
            push!(components, PSeqTargetPath(path_vertices, path_types, false))
        elseif length(component_vertices) == 1
            # An isolated vertex is still a component: its factor forces a_i=0
            # unless the vertex belongs to A.
            vertex = only(component_vertices)
            push!(components, PSeqTargetPath([vertex], UInt8[], false))
        else
            # A cycle can only occur as a two-edge overlap of the two matchings.
            start = first(component_vertices)
            first_edge = first(@inbounds adjacency[start])
            path_vertices = Int[start]
            path_types = UInt8[(@inbounds edges[first_edge])[3]]
            current = pseq_target_other_vertex(edges, first_edge, start)
            previous_edge = first_edge

            while current != start
                push!(path_vertices, current)
                next_edge = 0
                for edge_id in @inbounds adjacency[current]
                    if edge_id != previous_edge
                        next_edge = edge_id
                        break
                    end
                end
                next_edge != 0 || error("invalid target coefficient graph")
                push!(path_types, (@inbounds edges[next_edge])[3])
                current = pseq_target_other_vertex(edges, next_edge, current)
                previous_edge = next_edge
            end
            push!(components, PSeqTargetPath(path_vertices, path_types, true))
        end
    end

    return in_a, remaining, components
end

function pseq_target_build_pattern(
    n::Int,
    selected_edges::Vector{Int},
    even_dominoes::Int,
)
    a_vertices = Int[]
    sizehint!(a_vertices, 2 * length(selected_edges))
    for edge in selected_edges
        push!(a_vertices, edge, edge + 1)
    end

    in_a, remaining, components =
        pseq_target_pattern_components(n, a_vertices)
    return PSeqTargetPattern(in_a, remaining, components, even_dominoes)
end

function pseq_target_pattern_walk!(
    groups::Vector{Vector{PSeqTargetPattern}},
    n::Int,
    selected_edges::Vector{Int},
    used::BitVector,
    edge::Int,
    even_dominoes::Int,
    last_odd_edge::Int,
)
    if edge >= n
        pattern = pseq_target_build_pattern(n, selected_edges, even_dominoes)
        push!(@inbounds(groups[length(selected_edges) + 1]), pattern)
        return nothing
    end

    # Leave this domino unused.
    pseq_target_pattern_walk!(
        groups, n, selected_edges, used, edge + 1,
        even_dominoes, last_odd_edge,
    )

    # Select D_edge(S).  Odd-even dominoes may not be adjacent to another
    # selected odd-even domino; all selected dominoes must be disjoint.
    if !(@inbounds used[edge]) && !(@inbounds used[edge + 1]) &&
       !(isodd(edge) && last_odd_edge == edge - 2)
        @inbounds begin
            used[edge] = true
            used[edge + 1] = true
        end
        push!(selected_edges, edge)
        pseq_target_pattern_walk!(
            groups, n, selected_edges, used, edge + 1,
            even_dominoes + (iseven(edge) ? 1 : 0),
            isodd(edge) ? edge : last_odd_edge,
        )
        pop!(selected_edges)
        @inbounds begin
            used[edge] = false
            used[edge + 1] = false
        end
    end
    return nothing
end

function pseq_target_pattern_groups(n::Int)
    max_dominoes = n ÷ 2
    groups = [PSeqTargetPattern[] for _ in 0:max_dominoes]
    selected_edges = Int[]
    sizehint!(selected_edges, max_dominoes)
    used = falses(n)
    pseq_target_pattern_walk!(
        groups, n, selected_edges, used, 1, 0, 0,
    )
    return groups
end

@inline function pseq_matrix_canonical_state(c::Tuple)
    n = length(c)
    for i in 1:(n ÷ 2)
        left = @inbounds c[i]
        right = @inbounds c[n - i + 1]
        left == right && continue
        return left < right ? c : reverse(c)
    end
    return c
end

mutable struct PSeqMatrixTargetStats
    recursive_calls::Int
    memo_hits::Int
    canonicalized_states::Int
    patterns_considered::Int
    allocation_nodes::Int
    allocation_leaves::Int
    support_pruned::Int
    local_nonzeros::Int
    child_candidates::Int
    child_collisions::Int
    cancelled_child_states::Int
    recursive_edges::Int
    frontier_states::Int
    frontier_collisions::Int
    frontier_cancelled_states::Int
    frontier_peak::Int
end

PSeqMatrixTargetStats() =
    PSeqMatrixTargetStats(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)

mutable struct PSeqMatrixTargetContext{C<:Integer,T<:Integer}
    target::Vector{Int}
    pattern_cache::Dict{Int,Vector{Vector{PSeqTargetPattern}}}
    coefficient_cache::Dict{Tuple,C}
    packed_coefficient_cache::Dict{UInt128,C}
    packed_width::Int
    packed_digit_mask::UInt128
    kernel::PSeqKernel{C}
    dp_left::Vector{C}
    dp_right::Vector{C}
    canonicalize::Bool
    prune_support::Bool
    stats::PSeqMatrixTargetStats
end

PSeqMatrixTargetContext(
    ::Type{C},
    ::Type{T};
    canonicalize::Bool=true,
    prune_support::Bool=true,
) where {C<:Integer,T<:Integer} =
    PSeqMatrixTargetContext{C,T}(
        Int[], Dict{Int,Vector{Vector{PSeqTargetPattern}}}(),
        Dict{Tuple,C}(), Dict{UInt128,C}(), 0, 0,
        PSeqKernel(T,C), C[], C[],
        canonicalize, prune_support, PSeqMatrixTargetStats(),
    )

@inline function pseq_matrix_add_child_coefficient!(
    ::Type{Int128},
    contributions::Dict{K,Int128},
    child::K,
    value::Int128,
) where {K}
    previous = get(contributions, child, nothing)
    if previous === nothing
        contributions[child] = value
        return false
    end
    contributions[child] = Base.Checked.checked_add(previous, value)
    return true
end

@inline function pseq_matrix_add_child_coefficient!(
    ::Type{BigInt},
    contributions::Dict{K,BigInt},
    child::K,
    value::BigInt,
) where {K}
    previous = get(contributions, child, nothing)
    if previous === nothing
        contributions[child] = value
        return false
    end
    InPlace.add!(previous, previous, value)
    return true
end

@inline function pseq_matrix_packed_length(
    state::UInt128,
    width::Int,
)::Int
    return (127 - leading_zeros(state)) ÷ width
end

function pseq_matrix_pack_parameters(weights::AbstractVector{<:Integer})
    n = length(weights)
    n > 0 && iseven(n) || return nothing
    all(value -> value > 0, weights) || return nothing

    max_value = maximum(weights)
    max_value <= typemax(Int) || return nothing
    width = max(1, ndigits(Int(max_value) - 1; base=2))
    width <= 127 ÷ n || return nothing

    digit_mask = (one(UInt128) << width) - one(UInt128)
    return width, digit_mask
end

function pseq_matrix_pack_state(
    weights::AbstractVector{<:Integer},
    width::Int,
)
    n = length(weights)
    state = one(UInt128) << (width * n)
    for i in 1:n
        digit = UInt128(Int(@inbounds(weights[i])) - 1)
        state |= digit << (width * (i - 1))
    end
    return state
end

function pseq_matrix_unpack_state(
    state::UInt128,
    width::Int,
    digit_mask::UInt128,
)
    n = pseq_matrix_packed_length(state, width)
    weights = Vector{Int}(undef, n)
    for i0 in 0:(n - 1)
        digit = (state >> (width * i0)) & digit_mask
        @inbounds weights[i0 + 1] = Int(digit) + 1
    end
    return weights
end

function pseq_matrix_canonical_packed_state(
    state::UInt128,
    width::Int,
    digit_mask::UInt128,
)
    n = pseq_matrix_packed_length(state, width)
    for i0 in 0:(n ÷ 2 - 1)
        left = (state >> (width * i0)) & digit_mask
        right = (state >> (width * (n - i0 - 1))) & digit_mask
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

@inline function pseq_matrix_make_child_key(
    ::Type{Tuple},
    c,
    positions::Vector{Int},
    a::Vector{Int},
    width::Int,
)::Tuple
    T = eltype(c)
    child = Vector{T}(undef, length(positions))
    for (j, position) in enumerate(positions)
        @inbounds child[j] = c[position] - T(a[position])
    end
    return Tuple(child)
end

@inline function pseq_matrix_make_child_key(
    ::Type{UInt128},
    c::AbstractVector{<:Integer},
    positions::Vector{Int},
    a::Vector{Int},
    width::Int,
)::UInt128
    n = length(positions)
    child = one(UInt128) << (width * n)
    for j in 1:n
        position = @inbounds positions[j]
        value = Int(@inbounds(c[position])) - (@inbounds a[position])
        digit = UInt128(value - 1)
        child |= digit << (width * (j - 1))
    end
    return child
end

@inline function pseq_matrix_canonical_child(
    ::Type{Tuple},
    child::Tuple,
    ctx::PSeqMatrixTargetContext,
)
    return pseq_matrix_canonical_state(child)
end

@inline function pseq_matrix_canonical_child(
    ::Type{UInt128},
    child::UInt128,
    ctx::PSeqMatrixTargetContext,
)
    return pseq_matrix_canonical_packed_state(
        child, ctx.packed_width, ctx.packed_digit_mask,
    )
end

@inline function pseq_matrix_vertex_weight(
    ctx::PSeqMatrixTargetContext{C},
    a::Int,
    in_a::Bool,
    edge_sum::Int,
)::C where {C<:Integer}
    multiplicity = edge_sum + (in_a ? 1 : 0)
    if multiplicity == 0
        return a == 0 ? one(C) : zero(C)
    elseif a < multiplicity
        return zero(C)
    end
    return pseq_gamma_binomial!(ctx.kernel, multiplicity - 1, a - multiplicity)
end

@inline function pseq_matrix_accumulate_product(
    ::Type{Int128},
    total::Int128,
    left::Int128,
    right::Int128,
    sign::Int,
)
    product = pseq_checked_mul_int128(left, right)
    return sign == 1 ?
        Base.Checked.checked_add(total, product) :
        Base.Checked.checked_sub(total, product)
end

@inline function pseq_matrix_accumulate_product(
    ::Type{BigInt},
    total::BigInt,
    left::BigInt,
    right::BigInt,
    sign::Int,
)
    product = left * right
    return sign == 1 ? total + product : total - product
end

@inline function pseq_matrix_edge_cap(
    edge_type::UInt8,
    left_cap::Int,
    right_cap::Int,
)
    cap = min(left_cap, right_cap)
    return edge_type == 0x01 ? min(cap, 1) : cap
end

function pseq_matrix_path_value!(
    ctx::PSeqMatrixTargetContext{C},
    pattern::PSeqTargetPattern,
    path::PSeqTargetPath,
    a::Vector{Int},
)::C where {C<:Integer}
    vertices = path.vertices
    nvertices = length(vertices)

    if nvertices == 1
        vertex = vertices[1]
        return pseq_matrix_vertex_weight(
            ctx, @inbounds(a[vertex]),
            @inbounds(pattern.in_a[vertex]), 0,
        )
    end

    dp_previous = ctx.dp_left
    dp_next = ctx.dp_right

    if path.cycle
        first_vertex = first(vertices)
        last_vertex = last(vertices)
        first_slack = @inbounds(a[first_vertex]) -
                      (@inbounds(pattern.in_a[first_vertex]) ? 1 : 0)
        last_slack = @inbounds(a[last_vertex]) -
                     (@inbounds(pattern.in_a[last_vertex]) ? 1 : 0)
        closing_type = last(path.edge_types)
        closing_cap = pseq_matrix_edge_cap(
            closing_type, first_slack, last_slack,
        )
        closing_cap < 0 && return zero(C)

        cycle_total = zero(C)
        for closing_value in 0:closing_cap
            first_edge_type = first(path.edge_types)
            first_next = vertices[2]
            first_next_slack = @inbounds(a[first_next]) -
                               (@inbounds(pattern.in_a[first_next]) ? 1 : 0)
            first_cap = pseq_matrix_edge_cap(
                first_edge_type, first_slack, first_next_slack,
            )
            first_cap < 0 && return zero(C)

            fill!(dp_previous, zero(C))
            for next_value in 0:first_cap
                weight = pseq_matrix_vertex_weight(
                    ctx, @inbounds(a[first_vertex]),
                    @inbounds(pattern.in_a[first_vertex]),
                    closing_value + next_value,
                )
                iszero(weight) && continue
                edge_sign = first_edge_type == 0x01 && next_value == 1 ? -1 : 1
                @inbounds dp_previous[next_value + 1] =
                    pseq_matrix_accumulate_product(C, zero(C), one(C), weight, edge_sign)
            end
            previous_cap = first_cap

            for j in 2:(nvertices - 1)
                vertex = @inbounds vertices[j]
                next_vertex = @inbounds vertices[j + 1]
                edge_type = @inbounds path.edge_types[j]
                left_slack = @inbounds(a[vertex]) -
                             (@inbounds(pattern.in_a[vertex]) ? 1 : 0)
                right_slack = @inbounds(a[next_vertex]) -
                              (@inbounds(pattern.in_a[next_vertex]) ? 1 : 0)
                next_cap = pseq_matrix_edge_cap(edge_type, left_slack, right_slack)
                next_cap < 0 && return zero(C)

                fill!(dp_next, zero(C))
                for previous_value in 0:previous_cap
                    source = @inbounds dp_previous[previous_value + 1]
                    iszero(source) && continue
                    for next_value in 0:next_cap
                        weight = pseq_matrix_vertex_weight(
                            ctx, @inbounds(a[vertex]),
                            @inbounds(pattern.in_a[vertex]),
                            previous_value + next_value,
                        )
                        iszero(weight) && continue
                        edge_sign = edge_type == 0x01 && next_value == 1 ? -1 : 1
                        slot = next_value + 1
                        @inbounds dp_next[slot] = pseq_matrix_accumulate_product(
                            C, dp_next[slot], source, weight, edge_sign,
                        )
                    end
                end
                dp_previous, dp_next = dp_next, dp_previous
                previous_cap = next_cap
            end

            closing_sign = closing_type == 0x01 && closing_value == 1 ? -1 : 1
            for previous_value in 0:previous_cap
                source = @inbounds dp_previous[previous_value + 1]
                iszero(source) && continue
                weight = pseq_matrix_vertex_weight(
                    ctx, @inbounds(a[last_vertex]),
                    @inbounds(pattern.in_a[last_vertex]),
                    previous_value + closing_value,
                )
                iszero(weight) && continue
                cycle_total = pseq_matrix_accumulate_product(
                    C, cycle_total, source, weight, closing_sign,
                )
            end
        end
        return cycle_total
    end

    fill!(dp_previous, zero(C))
    dp_previous[1] = one(C)
    previous_cap = 0

    for j in 1:(nvertices - 1)
        vertex = @inbounds vertices[j]
        next_vertex = @inbounds vertices[j + 1]
        edge_type = @inbounds path.edge_types[j]
        left_slack = @inbounds(a[vertex]) -
                     (@inbounds(pattern.in_a[vertex]) ? 1 : 0)
        right_slack = @inbounds(a[next_vertex]) -
                      (@inbounds(pattern.in_a[next_vertex]) ? 1 : 0)
        next_cap = pseq_matrix_edge_cap(edge_type, left_slack, right_slack)
        next_cap < 0 && return zero(C)

        fill!(dp_next, zero(C))
        for previous_value in 0:previous_cap
            source = @inbounds dp_previous[previous_value + 1]
            iszero(source) && continue
            for next_value in 0:next_cap
                weight = pseq_matrix_vertex_weight(
                    ctx, @inbounds(a[vertex]),
                    @inbounds(pattern.in_a[vertex]),
                    previous_value + next_value,
                )
                iszero(weight) && continue
                edge_sign = edge_type == 0x01 && next_value == 1 ? -1 : 1
                slot = next_value + 1
                @inbounds dp_next[slot] = pseq_matrix_accumulate_product(
                    C, dp_next[slot], source, weight, edge_sign,
                )
            end
        end
        dp_previous, dp_next = dp_next, dp_previous
        previous_cap = next_cap
    end

    last_vertex = last(vertices)
    path_total = zero(C)
    for previous_value in 0:previous_cap
        source = @inbounds dp_previous[previous_value + 1]
        iszero(source) && continue
        weight = pseq_matrix_vertex_weight(
            ctx, @inbounds(a[last_vertex]),
            @inbounds(pattern.in_a[last_vertex]),
            previous_value,
        )
        iszero(weight) && continue
        path_total = pseq_matrix_accumulate_product(
            C, path_total, source, weight, 1,
        )
    end
    return path_total
end

function pseq_matrix_target_local_coefficient!(
    ctx::PSeqMatrixTargetContext{C},
    pattern::PSeqTargetPattern,
    a::Vector{Int},
)::C where {C<:Integer}
    n = length(a)

    if !ctx.prune_support
        # Corollary 4.6: every positive coordinate must have a neighbour in S
        # with positive coordinate as well. The allocator normally enforces
        # this incrementally; retain the direct check for the diagnostic path.
        for i in 1:n
            @inbounds a[i] == 0 && continue
            has_left = i > 1 && (@inbounds a[i - 1] > 0)
            has_right = i < n && (@inbounds a[i + 1] > 0)
            (has_left || has_right) || return zero(C)
        end
    end

    total = one(C)
    for path in pattern.components
        value = pseq_matrix_path_value!(ctx, pattern, path, a)
        iszero(value) && return zero(C)
        if C === Int128
            total = pseq_checked_mul_int128(total, value)
        else
            total *= value
        end
    end

    return isodd(pattern.even_dominoes) ? -total : total
end

function pseq_matrix_target_allocate!(
    ctx::PSeqMatrixTargetContext{C},
    c,
    pattern::PSeqTargetPattern,
    a::Vector{Int},
    position_index::Int,
    remaining_weight::Int,
    remaining_capacity::Int,
    positive_run::Int,
    target_weight::Int,
    contributions::Dict{K,C},
)::Nothing where {C<:Integer,K}
    T = eltype(c)
    stats = ctx.stats
    stats.allocation_nodes += 1
    remaining_weight <= remaining_capacity || return nothing

    n = length(c)
    if position_index > n
        remaining_weight == 0 || return nothing
        if ctx.prune_support && positive_run == 1
            stats.support_pruned += 1
            return nothing
        end

        stats.allocation_leaves += 1
        local_coefficient = pseq_matrix_target_local_coefficient!(
            ctx, pattern, a,
        )
        iszero(local_coefficient) && return nothing
        stats.local_nonzeros += 1

        child_state = pseq_matrix_make_child_key(
            K, c, pattern.remaining_vertices, a, ctx.packed_width,
        )
        if ctx.canonicalize
            canonical = pseq_matrix_canonical_child(K, child_state, ctx)
            if canonical != child_state
                stats.canonicalized_states += 1
                child_state = canonical
            end
        end

        if pseq_matrix_add_child_coefficient!(
            C, contributions, child_state, local_coefficient,
        )
            stats.child_collisions += 1
        end
        stats.child_candidates += 1
        return nothing
    end

    position = position_index
    if @inbounds pattern.in_a[position]
        value = Int(@inbounds c[position])
        value <= remaining_weight || return nothing
        coordinate_capacity = value
        next_weight = remaining_weight - value
        next_capacity = remaining_capacity - coordinate_capacity
        next_weight <= next_capacity || return nothing

        @inbounds a[position] = value
        pseq_matrix_target_allocate!(
            ctx, c, pattern, a, position + 1,
            next_weight, next_capacity, min(positive_run + 1, 2),
            target_weight, contributions,
        )
    else
        coordinate_capacity = Int(min(
            @inbounds(c[position] - one(T)), convert(T, target_weight),
        ))
        next_capacity = remaining_capacity - coordinate_capacity
        max_value = min(coordinate_capacity, remaining_weight)

        for value in 0:max_value
            if value == 0
                if ctx.prune_support && positive_run == 1
                    stats.support_pruned += 1
                    continue
                end
                next_run = 0
            else
                next_run = min(positive_run + 1, 2)
            end

            next_weight = remaining_weight - value
            next_weight <= next_capacity || continue
            @inbounds a[position] = value
            pseq_matrix_target_allocate!(
                ctx, c, pattern, a, position + 1,
                next_weight, next_capacity, next_run,
                target_weight, contributions,
            )
        end
    end

    @inbounds a[position] = 0
    return nothing
end

function pseq_matrix_target_children!(
    ctx::PSeqMatrixTargetContext{C},
    c,
    target_index::Int,
    child_coefficients::Dict{K,C},
)::Nothing where {C<:Integer,K}
    T = eltype(c)
    stats = ctx.stats
    n = length(c)
    target_weight = @inbounds ctx.target[target_index]
    groups = get!(ctx.pattern_cache, n) do
        pseq_target_pattern_groups(n)
    end

    max_dominoes = min(n ÷ 2, target_weight ÷ 2)
    a = zeros(Int, n)
    empty!(child_coefficients)

    for dominoes in 0:max_dominoes
        for pattern in @inbounds groups[dominoes + 1]
            stats.patterns_considered += 1
            cost_a = 0
            remaining_capacity = 0
            feasible = true

            for position in eachindex(pattern.in_a)
                if @inbounds pattern.in_a[position]
                    value = @inbounds c[position]
                    if value > target_weight
                        feasible = false
                        break
                    end
                    cost_a += Int(value)
                    remaining_capacity += Int(value)
                    if cost_a > target_weight
                        feasible = false
                        break
                    end
                else
                    remaining_capacity += Int(min(
                        @inbounds(c[position] - one(T)), convert(T, target_weight),
                    ))
                end
            end
            feasible || continue

            # The allocator consumes the fixed a_i=c_i entries in A itself.
            remaining_weight = target_weight
            remaining_weight <= remaining_capacity || continue
            pseq_matrix_target_allocate!(
                ctx, c, pattern, a, 1,
                remaining_weight, remaining_capacity, 0,
                target_weight, child_coefficients,
            )
        end
    end

    return nothing
end

function pseq_matrix_target_recursive!(
    ctx::PSeqMatrixTargetContext{C},
    c::Tuple{Vararg{T}},
    target_index::Int,
)::C where {C<:Integer,T<:Integer}
    stats = ctx.stats
    stats.recursive_calls += 1

    if ctx.canonicalize
        canonical = pseq_matrix_canonical_state(c)
        if canonical != c
            stats.canonicalized_states += 1
            c = canonical
        end
    end

    if target_index == 0
        return isempty(c) ? one(C) : zero(C)
    elseif isempty(c)
        return zero(C)
    end

    cached = get(ctx.coefficient_cache, c, nothing)
    if cached !== nothing
        stats.memo_hits += 1
        return cached
    end

    child_coefficients = Dict{Tuple,C}()
    pseq_matrix_target_children!(
        ctx, c, target_index, child_coefficients,
    )

    total = zero(C)
    for (child, local_coefficient) in child_coefficients
        if iszero(local_coefficient)
            stats.cancelled_child_states += 1
            continue
        end

        stats.recursive_edges += 1
        child_value = pseq_matrix_target_recursive!(
            ctx, child, target_index - 1,
        )
        iszero(child_value) && continue
        total = pseq_matrix_accumulate_product(
            C, total, local_coefficient, child_value, 1,
        )
    end

    ctx.coefficient_cache[c] = total
    return total
end

function pseq_matrix_target_recursive_packed!(
    ctx::PSeqMatrixTargetContext{C},
    state::UInt128,
    target_index::Int,
)::C where {C<:Integer}
    stats = ctx.stats
    stats.recursive_calls += 1

    if ctx.canonicalize
        canonical = pseq_matrix_canonical_packed_state(
            state, ctx.packed_width, ctx.packed_digit_mask,
        )
        if canonical != state
            stats.canonicalized_states += 1
            state = canonical
        end
    end

    n = pseq_matrix_packed_length(state, ctx.packed_width)
    if target_index == 0
        return iszero(n) ? one(C) : zero(C)
    elseif iszero(n)
        return zero(C)
    end

    cached = get(ctx.packed_coefficient_cache, state, nothing)
    if cached !== nothing
        stats.memo_hits += 1
        return cached
    end

    c = pseq_matrix_unpack_state(
        state, ctx.packed_width, ctx.packed_digit_mask,
    )
    child_coefficients = Dict{UInt128,C}()
    pseq_matrix_target_children!(
        ctx, c, target_index, child_coefficients,
    )

    total = zero(C)
    for (child, local_coefficient) in child_coefficients
        if iszero(local_coefficient)
            stats.cancelled_child_states += 1
            continue
        end

        stats.recursive_edges += 1
        child_value = pseq_matrix_target_recursive_packed!(
            ctx, child, target_index - 1,
        )
        iszero(child_value) && continue
        total = pseq_matrix_accumulate_product(
            C, total, local_coefficient, child_value, 1,
        )
    end

    ctx.packed_coefficient_cache[state] = total
    return total
end

function pseq_matrix_target_forward!(
    ctx::PSeqMatrixTargetContext{C},
    root::Tuple{Vararg{T}},
    target_index::Int,
)::C where {C<:Integer,T<:Integer}
    stats = ctx.stats
    isempty(root) && return zero(C)

    initial = root
    if ctx.canonicalize
        canonical = pseq_matrix_canonical_state(initial)
        if canonical != initial
            stats.canonicalized_states += 1
            initial = canonical
        end
    end

    frontier = Dict{Tuple,C}(initial => one(C))
    next_frontier = Dict{Tuple,C}()
    child_coefficients = Dict{Tuple,C}()

    for current_target_index in target_index:-1:1
        isempty(frontier) && return zero(C)
        stats.frontier_peak = max(stats.frontier_peak, length(frontier))
        stats.frontier_states += length(frontier)

        for (state, path_coefficient) in frontier
            pseq_matrix_target_children!(
                ctx, state, current_target_index, child_coefficients,
            )

            for (child, local_coefficient) in child_coefficients
                if iszero(local_coefficient)
                    stats.cancelled_child_states += 1
                    continue
                end

                stats.recursive_edges += 1
                contribution = pseq_matrix_accumulate_product(
                    C, zero(C), path_coefficient, local_coefficient, 1,
                )
                if pseq_matrix_add_child_coefficient!(
                    C, next_frontier, child, contribution,
                )
                    stats.frontier_collisions += 1
                end
            end
        end

        for value in values(next_frontier)
            iszero(value) && (stats.frontier_cancelled_states += 1)
        end
        filter!(pair -> !iszero(pair.second), next_frontier)
        isempty(next_frontier) && return zero(C)

        frontier, next_frontier = next_frontier, frontier
        empty!(next_frontier)
    end

    return get(frontier, (), zero(C))
end

# For a fixed target, every peeled column a has |a| equal to its final
# component k: E_1(c) is the highest-weight part, so only the leading x term
# of p_{A,a}(x), of degree |a|-1, contributes.  Consequently |c| determines
# target_index uniquely, and c alone is a sufficient memoization key.
# The memoized recursion is the default; :forward remains available for comparison.
function pseq_matrix_target_coefficient(
    weights::Vector{T},
    term::Vector{T},
    ::Type{C};
    with_stats::Bool=false,
    canonicalize::Bool=true,
    prune_support::Bool=true,
    algorithm::Symbol=:recursive,
    state_backend::Symbol=:auto,
) where {T<:Integer,C<:Integer}
    isempty(term) && return zero(C)
    length(weights) <= 24 || return nothing
    all(value -> value <= 128, term) || return nothing

    target = Int[Int(value) for value in term]
    max_target = maximum(target)
    context = PSeqMatrixTargetContext(
        C, T; canonicalize, prune_support,
    )
    context.target = target
    context.dp_left = zeros(C, max_target + 1)
    context.dp_right = zeros(C, max_target + 1)

    packed_parameters = pseq_matrix_pack_parameters(weights)
    backend = if state_backend === :auto
        algorithm === :recursive && packed_parameters !== nothing ?
            :packed : :tuple
    elseif state_backend === :tuple
        :tuple
    elseif state_backend === :packed
        algorithm === :recursive ||
            throw(ArgumentError("state_backend=:packed requires algorithm=:recursive"))
        packed_parameters === nothing &&
            throw(ArgumentError("weights do not fit the UInt128 packed representation"))
        :packed
    else
        throw(ArgumentError("state_backend must be :auto, :tuple, or :packed"))
    end

    result = if algorithm === :forward
        pseq_matrix_target_forward!(
            context, Tuple(weights), length(target),
        )
    elseif algorithm === :recursive && backend === :packed
        width, digit_mask = packed_parameters
        context.packed_width = width
        context.packed_digit_mask = digit_mask
        state = pseq_matrix_pack_state(weights, width)
        pseq_matrix_target_recursive_packed!(
            context, state, length(target),
        )
    elseif algorithm === :recursive
        pseq_matrix_target_recursive!(
            context, Tuple(weights), length(target),
        )
    else
        throw(ArgumentError("algorithm must be :forward or :recursive"))
    end

    with_stats || return result
    stats = context.stats
    unique_states = algorithm === :forward ?
        stats.frontier_states :
        backend === :packed ?
            length(context.packed_coefficient_cache) :
            length(context.coefficient_cache)
    return result, (
        algorithm=algorithm,
        state_backend=backend,
        packed_width=backend === :packed ? context.packed_width : 0,
        unique_states=unique_states,
        recursive_calls=stats.recursive_calls,
        memo_hits=stats.memo_hits,
        canonicalized_states=stats.canonicalized_states,
        patterns_considered=stats.patterns_considered,
        allocation_nodes=stats.allocation_nodes,
        allocation_leaves=stats.allocation_leaves,
        support_pruned=stats.support_pruned,
        local_nonzeros=stats.local_nonzeros,
        child_candidates=stats.child_candidates,
        child_collisions=stats.child_collisions,
        cancelled_child_states=stats.cancelled_child_states,
        recursive_edges=stats.recursive_edges,
        frontier_states=stats.frontier_states,
        frontier_collisions=stats.frontier_collisions,
        frontier_cancelled_states=stats.frontier_cancelled_states,
        frontier_peak=stats.frontier_peak,
    )
end

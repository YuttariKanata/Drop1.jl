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

mutable struct PSeqMatrixTargetContext{C<:Integer,T<:Integer}
    target::Vector{Int}
    pattern_cache::Dict{Int,Vector{Vector{PSeqTargetPattern}}}
    coefficient_cache::Dict{Tuple,C}
    kernel::PSeqKernel{C}
    dp_left::Vector{C}
    dp_right::Vector{C}
end

PSeqMatrixTargetContext(::Type{C}, ::Type{T}) where {C<:Integer,T<:Integer} =
    PSeqMatrixTargetContext{C,T}(
        Int[], Dict{Int,Vector{Vector{PSeqTargetPattern}}}(),
        Dict{Tuple,C}(), PSeqKernel(T,C), C[], C[],
    )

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

    # Corollary 4.6: every positive coordinate must have a neighbour in S
    # with positive coordinate as well.
    for i in 1:n
        @inbounds a[i] == 0 && continue
        has_left = i > 1 && (@inbounds a[i - 1] > 0)
        has_right = i < n && (@inbounds a[i + 1] > 0)
        (has_left || has_right) || return zero(C)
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
    c::Tuple{Vararg{T}},
    target_index::Int,
    pattern::PSeqTargetPattern,
    a::Vector{Int},
    position_index::Int,
    remaining_weight::Int,
    total::C,
) where {C<:Integer,T<:Integer}
    positions = pattern.remaining_vertices
    if position_index > length(positions)
        remaining_weight == 0 || return total

        local_coefficient = pseq_matrix_target_local_coefficient!(
            ctx, pattern, a,
        )
        iszero(local_coefficient) && return total

        child = Vector{T}(undef, length(positions))
        for (j, position) in enumerate(positions)
            @inbounds child[j] = c[position] - T(a[position])
        end
        child_value = pseq_matrix_target_recursive!(
            ctx, Tuple(child), target_index - 1,
        )
        iszero(child_value) && return total
        return pseq_matrix_accumulate_product(
            C, total, local_coefficient, child_value, 1,
        )
    end

    position = @inbounds positions[position_index]
    cap_value = min(c[position] - one(T), T(remaining_weight))
    cap = Int(cap_value)
    for value in 0:cap
        @inbounds a[position] = value
        total = pseq_matrix_target_allocate!(
            ctx, c, target_index, pattern, a,
            position_index + 1, remaining_weight - value, total,
        )
    end
    @inbounds a[position] = 0
    return total
end

function pseq_matrix_target_recursive!(
    ctx::PSeqMatrixTargetContext{C},
    c::Tuple{Vararg{T}},
    target_index::Int,
)::C where {C<:Integer,T<:Integer}
    if target_index == 0
        return isempty(c) ? one(C) : zero(C)
    elseif isempty(c)
        return zero(C)
    end

    cached = get(ctx.coefficient_cache, c, nothing)
    cached === nothing || return cached

    n = length(c)
    target_weight = @inbounds ctx.target[target_index]
    groups = get!(ctx.pattern_cache, n) do
        pseq_target_pattern_groups(n)
    end

    max_dominoes = min(n ÷ 2, target_weight ÷ 2)
    a = zeros(Int, n)
    total = zero(C)

    for dominoes in 0:max_dominoes
        for pattern in @inbounds groups[dominoes + 1]
            cost_a = 0
            feasible = true
            for position in eachindex(pattern.in_a)
                @inbounds pattern.in_a[position] || continue
                value = @inbounds c[position]
                if value > target_weight
                    feasible = false
                    break
                end
                cost_a += Int(value)
                if cost_a > target_weight
                    feasible = false
                    break
                end
            end
            feasible || continue

            for position in eachindex(pattern.in_a)
                @inbounds pattern.in_a[position] || continue
                a[position] = Int(c[position])
            end
            total = pseq_matrix_target_allocate!(
                ctx, c, target_index, pattern, a,
                1, target_weight - cost_a, total,
            )
            for position in eachindex(pattern.in_a)
                @inbounds pattern.in_a[position] && (a[position] = 0)
            end
        end
    end

    ctx.coefficient_cache[c] = total
    return total
end

# For a fixed target, every peeled column a has |a| equal to its final
# component k: E_1(c) is the highest-weight part, so only the leading x term
# of p_{A,a}(x), of degree |a|-1, contributes.  Consequently |c| determines
# target_index uniquely, and c alone is a sufficient memoization key.
function pseq_matrix_target_coefficient(
    weights::Vector{T},
    term::Vector{T},
    ::Type{C},
) where {T<:Integer,C<:Integer}
    isempty(term) && return zero(C)
    length(weights) <= 24 || return nothing
    all(value -> value <= 128, term) || return nothing

    target = Int[Int(value) for value in term]
    max_target = maximum(target)
    context = PSeqMatrixTargetContext(C, T)
    context.target = target
    context.dp_left = zeros(C, max_target + 1)
    context.dp_right = zeros(C, max_target + 1)
    return pseq_matrix_target_recursive!(context, Tuple(weights), length(target))
end

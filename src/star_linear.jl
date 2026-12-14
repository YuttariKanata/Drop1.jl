# Exact structural diagnostics for the forward space of the star determinizer.
#
# The determinizer's normalized subset vectors are integer representatives of
# reachable row vectors. Each vector is supported on one total-weight layer.
# Their ranks over F_p give lower bounds on the corresponding ranks over Q.

function pseq_star_small_prime(p::Int64)
    p < 2 && return false
    p == 2 && return true
    iseven(p) && return false
    d = Int64(3)
    limit = isqrt(p)
    while d <= limit
        p % d == 0 && return false
        d += 2
    end
    return true
end

function pseq_star_validate_primes(primes)
    result = Int64[]
    for raw in primes
        raw isa Integer || throw(ArgumentError("each modulus must be an integer"))
        p = Int64(raw)
        2 <= p <= 1_000_000_009 ||
            throw(ArgumentError("moduli must lie in 2:1_000_000_009"))
        pseq_star_small_prime(p) ||
            throw(ArgumentError("modulus $p is not prime"))
        p in result && throw(ArgumentError("moduli must be distinct"))
        push!(result, p)
    end
    isempty(result) && throw(ArgumentError("at least one prime modulus is required"))
    return result
end

@inline function pseq_star_mod_value(value::Integer, prime::Int64)
    return Int64(mod(value, prime))
end

# dest = left - factor * right over F_p.
# Both inputs are sorted sparse rows; dest must not alias either input.
function pseq_star_sparse_submul!(
    dest::Vector{Pair{Int,Int64}},
    left::Vector{Pair{Int,Int64}},
    factor::Int64,
    right::Vector{Pair{Int,Int64}},
    prime::Int64,
)
    empty!(dest)
    i = 1
    j = 1
    left_length = length(left)
    right_length = length(right)

    while i <= left_length || j <= right_length
        if j > right_length ||
           (i <= left_length && left[i].first < right[j].first)
            push!(dest, left[i])
            i += 1
        elseif i > left_length || right[j].first < left[i].first
            value = mod(-factor * right[j].second, prime)
            iszero(value) || push!(dest, right[j].first => value)
            j += 1
        else
            value = mod(
                left[i].second - factor * right[j].second,
                prime,
            )
            iszero(value) || push!(dest, left[i].first => value)
            i += 1
            j += 1
        end
    end
    return nothing
end

"""
    pseq_star_sparse_mod_rank(state_keys, prime)

Compute the rank of sparse integer state vectors over the prime field F_p.
Rows are stored as sorted vectors of (column, coefficient) pairs. Sparse
Gaussian elimination uses the first nonzero column as the pivot.

This is a diagnostic lower bound for the rank over Q, not an exact Q-rank
certificate: reduction modulo a prime can lower rank when a nonzero minor is
divisible by that prime.
"""
function pseq_star_sparse_mod_basis(
    state_keys::Vector{PSeqWeightedStateKey{C}},
    prime::Int64,
) where {C<:Integer}
    pseq_star_small_prime(prime) ||
        throw(ArgumentError("modulus $prime is not prime"))

    basis = Dict{Int,Vector{Pair{Int,Int64}}}()
    basis_indices = Int[]
    pivot_columns = Int[]

    for (row_index, state_key) in enumerate(state_keys)
        row = Pair{Int,Int64}[]
        sizehint!(row, length(state_key.entries))
        for entry in state_key.entries
            value = pseq_star_mod_value(entry.second, prime)
            iszero(value) || push!(row, entry.first => value)
        end

        work = Pair{Int,Int64}[]
        while !isempty(row)
            pivot = first(row).first
            pivot_row = get(basis, pivot, nothing)

            if pivot_row === nothing
                inverse = invmod(first(row).second, prime)
                @inbounds for i in eachindex(row)
                    entry = row[i]
                    row[i] = entry.first => mod(entry.second * inverse, prime)
                end
                basis[pivot] = copy(row)
                push!(basis_indices, row_index)
                push!(pivot_columns, pivot)
                break
            end

            factor = first(row).second
            pseq_star_sparse_submul!(
                work, row, factor, pivot_row, prime,
            )
            row, work = work, row
        end
    end

    order = sortperm(pivot_columns)
    return (
        rank=length(basis_indices),
        basis_indices=basis_indices[order],
        pivot_columns=pivot_columns[order],
    )
end

function pseq_star_sparse_mod_rank(
    state_keys::Vector{PSeqWeightedStateKey{C}},
    prime::Int64,
) where {C<:Integer}
    return pseq_star_sparse_mod_basis(state_keys, prime).rank
end

@inline function pseq_star_project_sparse_row(
    entries::Vector{Pair{Int,C}},
    pivot_columns::Vector{Int},
) where {C<:Integer}
    result = Vector{BigInt}(undef, length(pivot_columns))
    cursor = 1
    entry_count = length(entries)

    @inbounds for j in eachindex(pivot_columns)
        column = pivot_columns[j]
        while cursor <= entry_count && entries[cursor].first < column
            cursor += 1
        end
        result[j] = cursor <= entry_count &&
            entries[cursor].first == column ?
            BigInt(entries[cursor].second) : BigInt(0)
    end
    return result
end

function pseq_star_rational_inverse(matrix::Matrix{BigInt})
    n, m = size(matrix)
    n == m || throw(DimensionMismatch("matrix must be square"))
    Q = Rational{BigInt}
    augmented = Matrix{Q}(undef, n, 2n)

    @inbounds for i in 1:n
        for j in 1:n
            augmented[i, j] = matrix[i, j] // BigInt(1)
            augmented[i, n + j] = i == j ? one(Q) : zero(Q)
        end
    end

    for column in 1:n
        pivot_row = column
        while pivot_row <= n && iszero(augmented[pivot_row, column])
            pivot_row += 1
        end
        pivot_row <= n ||
            throw(ArgumentError("modular basis rows are not independent over Q"))

        if pivot_row != column
            for j in 1:(2n)
                augmented[column, j], augmented[pivot_row, j] =
                    augmented[pivot_row, j], augmented[column, j]
            end
        end

        pivot = augmented[column, column]
        for j in 1:(2n)
            augmented[column, j] /= pivot
        end

        for i in 1:n
            i == column && continue
            factor = augmented[i, column]
            iszero(factor) && continue
            for j in 1:(2n)
                augmented[i, j] -= factor * augmented[column, j]
            end
        end
    end

    return Matrix(@view augmented[:, (n + 1):(2n)])
end

"""
    pseq_star_exact_span_check(rows, basis_indices, pivot_columns)

Verify over Q, with exact rational arithmetic, that every integer row is in
the span of the selected original basis rows. pivot_columns must be columns
that make the selected basis-row submatrix nonsingular.

A successful result proves that the supplied rows have exactly
length(basis_indices)-dimensional Q-span.
"""
function pseq_star_exact_span_check(
    rows::Vector{PSeqWeightedStateKey{C}},
    basis_indices::Vector{Int},
    pivot_columns::Vector{Int},
) where {C<:Integer}
    rank = length(basis_indices)
    length(pivot_columns) == rank ||
        throw(DimensionMismatch("basis and pivot-column counts differ"))
    all(i -> 1 <= i <= length(rows), basis_indices) ||
        throw(BoundsError(rows, basis_indices))

    if rank == 0
        for (i, row) in enumerate(rows)
            isempty(row.entries) || return (
                verified=false, rank=0, rows=length(rows),
                counterexample=(row=i, column=first(row.entries).first),
            )
        end
        return (verified=true, rank=0, rows=length(rows), counterexample=nothing)
    end

    basis_rows = [rows[i].entries for i in basis_indices]
    basis_projection = [
        pseq_star_project_sparse_row(row, pivot_columns)
        for row in basis_rows
    ]

    # If x is the coordinate vector in the selected basis, then transpose(B) * x
    # equals the candidate row restricted to pivot columns.
    pivot_matrix = Matrix{BigInt}(undef, rank, rank)
    @inbounds for equation in 1:rank
        for basis_index in 1:rank
            pivot_matrix[equation, basis_index] =
                basis_projection[basis_index][equation]
        end
    end
    inverse = pseq_star_rational_inverse(pivot_matrix)

    Q = Rational{BigInt}
    expected = Dict{Int,Q}()
    for (row_index, row_key) in enumerate(rows)
        rhs_integer = pseq_star_project_sparse_row(
            row_key.entries, pivot_columns,
        )
        rhs = Q[value // BigInt(1) for value in rhs_integer]
        coordinates = inverse * rhs

        empty!(expected)
        for i in 1:rank
            coefficient = coordinates[i]
            iszero(coefficient) && continue
            for entry in basis_rows[i]
                value = get(expected, entry.first, zero(Q)) +
                    coefficient * (BigInt(entry.second) // BigInt(1))
                if iszero(value)
                    delete!(expected, entry.first)
                else
                    expected[entry.first] = value
                end
            end
        end

        if length(expected) != length(row_key.entries)
            mismatch_columns = union(
                collect(keys(expected)),
                [entry.first for entry in row_key.entries],
            )
            sort!(mismatch_columns)
            mismatch = isempty(mismatch_columns) ? 0 : first(mismatch_columns)
            return (
                verified=false, rank=rank, rows=length(rows),
                counterexample=(row=row_index, column=mismatch),
            )
        end

        for entry in row_key.entries
            actual = BigInt(entry.second) // BigInt(1)
            if get(expected, entry.first, zero(Q)) != actual
                return (
                    verified=false, rank=rank, rows=length(rows),
                    counterexample=(row=row_index, column=entry.first),
                )
            end
        end
    end

    return (
        verified=true, rank=rank, rows=length(rows),
        counterexample=nothing,
    )
end

function pseq_star_forward_rank_summary(
    state_keys::Vector{PSeqWeightedStateKey{C}},
    state_totals::Vector{T},
    primes::Vector{Int64},
    nfa_layer_state_counts::Dict{T,Int};
    verify_exact::Bool=true,
) where {T<:Integer,C<:Integer}
    groups = Dict{T,Vector{PSeqWeightedStateKey{C}}}()

    for state_key in state_keys
        isempty(state_key.entries) &&
            error("star determinization produced an empty state vector")
        first_slot = first(state_key.entries).first
        weight = @inbounds state_totals[first_slot]

        for entry in state_key.entries
            (@inbounds state_totals[entry.first]) == weight ||
                error("star state vector mixes total-weight layers")
        end

        push!(get!(groups, weight, PSeqWeightedStateKey{C}[]), state_key)
    end

    total_ranks = zeros(Int, length(primes))
    layers = NamedTuple[]
    for weight in sort!(collect(keys(groups)))
        rows = groups[weight]
        layer_ranks = Pair{Int64,Int}[]
        sizehint!(layer_ranks, length(primes))

        best_basis = nothing
        best_prime = first(primes)
        best_rank = -1
        for prime in primes
            basis = pseq_star_sparse_mod_basis(rows, prime)
            push!(layer_ranks, prime => basis.rank)
            if basis.rank > best_rank
                best_rank = basis.rank
                best_prime = prime
                best_basis = basis
            end
        end

        exact_check = verify_exact ?
            pseq_star_exact_span_check(
                rows, best_basis.basis_indices, best_basis.pivot_columns,
            ) : nothing
        verified_rank = verify_exact && exact_check.verified ? best_rank : nothing

        push!(layers, (
            total_weight=weight,
            states=length(rows),
            ambient_nfa_states=get(nfa_layer_state_counts, weight, 0),
            rank_by_prime=Tuple(layer_ranks),
            rank_lower_bound=best_rank,
            basis_prime=best_prime,
            exact_rank=verified_rank,
            exact_span_verified=verify_exact ? exact_check.verified : nothing,
            exact_counterexample=verify_exact ? exact_check.counterexample : nothing,
        ))

        for (i, pair) in enumerate(layer_ranks)
            total_ranks[i] += pair.second
        end
    end

    state_count = length(state_keys)
    total_rank_by_prime = [
        (
            prime=primes[i],
            rank=total_ranks[i],
            state_fraction=total_ranks[i] / state_count,
        )
        for i in eachindex(primes)
    ]
    exact_verified = verify_exact &&
        all(layer.exact_span_verified for layer in layers)
    exact_rank_total = exact_verified ?
        sum(layer.rank_lower_bound for layer in layers) : nothing

    return (
        layers=layers,
        total_rank_by_prime=total_rank_by_prime,
        total_rank_lower_bound=sum(layer.rank_lower_bound for layer in layers),
        exact_rank_verified=exact_verified,
        exact_rank_total=exact_rank_total,
    )
end

function pseq_run_star_linear_diagnostics(
    index,
    ::Type{C},
    primes::Vector{Int64};
    verify_exact::Bool=true,
) where {C<:Integer}
    dag = pseq_star_run_dag(index)
    T = eltype(dag.prefix_weights)
    total_weight = dag.prefix_weights[end]
    pool = PSeqPool{T}(;
        small_value_limit=Int(min(maximum(dag.prefix_weights[2:end]), 16)),
    )
    kernel = PSeqKernel(T, C)

    root_edges = pseq_transitions_star_dag!(dag, pool, kernel)
    graph, nfa_states, nfa_edges =
        pseq_build_star_input_automaton(
            root_edges, total_weight, pool, kernel,
        )

    state_keys = PSeqWeightedStateKey{C}[]
    nfa_state_totals = T[]
    nodes, _, _, trie_edges, max_subset_width, determinize_stats =
        pseq_weighted_determinize_star_spa(
            graph, PSEQ_STAR_VIRTUAL_ROOT_ID, pool, C;
            virtual_root_total=total_weight,
            state_keys_out=state_keys,
            nfa_state_totals_out=nfa_state_totals,
        )

    nfa_layer_state_counts = Dict{T,Int}()
    for state_id in keys(graph)
        weight = pseq_star_state_total(
            pool, state_id, PSEQ_STAR_VIRTUAL_ROOT_ID, total_weight,
        )
        nfa_layer_state_counts[weight] =
            get(nfa_layer_state_counts, weight, 0) + 1
    end

    summary = pseq_star_forward_rank_summary(
        state_keys, nfa_state_totals, primes, nfa_layer_state_counts;
        verify_exact,
    )

    return (
        input_weight=total_weight,
        input_dag_states=length(dag.nodes),
        input_dag_edges=dag.edge_count,
        root_transition_edges=length(root_edges),
        nfa_states=nfa_states,
        nfa_edges=nfa_edges,
        determinized_states=length(state_keys),
        determinized_edges=trie_edges,
        max_subset_width=max_subset_width,
        coefficient_backend=(C === Int128 ? :int128 : :bigint),
        rank_kind=:forward_reachable_space,
        layers=summary.layers,
        nfa_layer_state_counts=sort!(collect(nfa_layer_state_counts); by=first),
        total_rank_by_prime=summary.total_rank_by_prime,
        total_rank_lower_bound=summary.total_rank_lower_bound,
        exact_rank_verified=summary.exact_rank_verified,
        exact_rank_total=summary.exact_rank_total,
        determinize_processed_states=determinize_stats.processed_states,
        max_active_width=determinize_stats.max_active_width,
    )
end

"""
    drop1_star_linear_diagnostics(index; primes=(1_000_000_007, 1_000_000_009),
                                  coefficient_backend=:auto)

Measure the forward-space rank of the normalized state vectors discovered by
the star weighted determinizer, separately in each total-weight layer.

Ranks are computed over the requested prime fields. Each result is a lower
bound on the exact rank over Q. By default, exact rational reconstruction
checks whether the selected modular basis spans every row; a successful
check proves the exact Q-rank of each layer. This diagnostic does not
construct the final output Dict and does not minimize the reverse trie.

Set verify_exact=false to skip the exact rational checks.
"""
function drop1_star_linear_diagnostics(
    index;
    primes=(1_000_000_007, 1_000_000_009),
    coefficient_backend::Symbol=:auto,
    verify_exact::Bool=true,
)
    moduli = pseq_star_validate_primes(primes)

    if coefficient_backend === :bigint
        return pseq_run_star_linear_diagnostics(
            index, BigInt, moduli; verify_exact,
        )
    elseif coefficient_backend === :int128
        return pseq_run_star_linear_diagnostics(
            index, Int128, moduli; verify_exact,
        )
    elseif coefficient_backend !== :auto
        throw(ArgumentError(
            "coefficient_backend must be :auto, :int128, or :bigint",
        ))
    end

    try
        return pseq_run_star_linear_diagnostics(
            index, Int128, moduli; verify_exact,
        )
    catch err
        err isa OverflowError || rethrow()
        return pseq_run_star_linear_diagnostics(
            index, BigInt, moduli; verify_exact,
        )
    end
end


# A linear weighted automaton whose states are exact bases of the
# determinizer's reachable row spaces, split by total weight.
struct PSeqStarLinearBranch
    label_id::Int
    child_id::Int
    weight::Rational{BigInt}
end

struct PSeqStarLinearNode
    terminal::Rational{BigInt}
    branches::Vector{PSeqStarLinearBranch}
end

struct PSeqStarLinearWalkFrame
    node_id::Int
    next_branch::Int
    prefix_length::Int
    scale::Rational{BigInt}
    terminal_processed::Bool
end

function pseq_star_exact_span_coordinates(
    rows::Vector{PSeqWeightedStateKey{C}},
    basis_indices::Vector{Int},
    pivot_columns::Vector{Int},
) where {C<:Integer}
    rank = length(basis_indices)
    length(pivot_columns) == rank ||
        throw(DimensionMismatch("basis and pivot-column counts differ"))
    all(i -> 1 <= i <= length(rows), basis_indices) ||
        throw(BoundsError(rows, basis_indices))

    Q = Rational{BigInt}
    coordinates = Vector{Vector{Q}}(undef, length(rows))
    if rank == 0
        for (i, row) in enumerate(rows)
            isempty(row.entries) || return (
                verified=false,
                coordinates,
                counterexample=(row=i, column=first(row.entries).first),
            )
            coordinates[i] = Q[]
        end
        return (verified=true, coordinates, counterexample=nothing)
    end

    basis_rows = [rows[i].entries for i in basis_indices]
    basis_projection = [
        pseq_star_project_sparse_row(row, pivot_columns)
        for row in basis_rows
    ]

    pivot_matrix = Matrix{BigInt}(undef, rank, rank)
    @inbounds for equation in 1:rank
        for basis_index in 1:rank
            pivot_matrix[equation, basis_index] =
                basis_projection[basis_index][equation]
        end
    end
    inverse = pseq_star_rational_inverse(pivot_matrix)

    expected = Dict{Int,Q}()
    for (row_index, row_key) in enumerate(rows)
        rhs_integer = pseq_star_project_sparse_row(
            row_key.entries, pivot_columns,
        )
        rhs = Q[value // BigInt(1) for value in rhs_integer]
        row_coordinates = inverse * rhs
        coordinates[row_index] = row_coordinates

        empty!(expected)
        for i in 1:rank
            coefficient = row_coordinates[i]
            iszero(coefficient) && continue
            for entry in basis_rows[i]
                value = get(expected, entry.first, zero(Q)) +
                    coefficient * (BigInt(entry.second) // BigInt(1))
                if iszero(value)
                    delete!(expected, entry.first)
                else
                    expected[entry.first] = value
                end
            end
        end

        expected_columns = sort!(collect(keys(expected)))
        actual_entries = row_key.entries
        i = 1
        j = 1
        while i <= length(expected_columns) || j <= length(actual_entries)
            if j > length(actual_entries) ||
               (i <= length(expected_columns) &&
                expected_columns[i] < actual_entries[j].first)
                column = expected_columns[i]
                return (
                    verified=false,
                    coordinates,
                    counterexample=(row=row_index, column),
                )
            elseif i > length(expected_columns) ||
                   actual_entries[j].first < expected_columns[i]
                column = actual_entries[j].first
                return (
                    verified=false,
                    coordinates,
                    counterexample=(row=row_index, column),
                )
            else
                column = expected_columns[i]
                actual = BigInt(actual_entries[j].second) // BigInt(1)
                if expected[column] != actual
                    return (
                        verified=false,
                        coordinates,
                        counterexample=(row=row_index, column),
                    )
                end
                i += 1
                j += 1
            end
        end
    end

    return (verified=true, coordinates, counterexample=nothing)
end

function pseq_star_linear_basis_data(
    state_keys::Vector{PSeqWeightedStateKey{C}},
    nfa_state_totals::Vector{T},
    primes::Vector{Int64},
) where {T<:Integer,C<:Integer}
    groups = Dict{T,Vector{Int}}()
    state_weights = Vector{T}(undef, length(state_keys))

    for (state_id, state_key) in enumerate(state_keys)
        isempty(state_key.entries) &&
            error("star determinization produced an empty state vector")
        weight = @inbounds nfa_state_totals[first(state_key.entries).first]
        for entry in state_key.entries
            (@inbounds nfa_state_totals[entry.first]) == weight ||
                error("star state vector mixes total-weight layers")
        end
        state_weights[state_id] = weight
        push!(get!(groups, weight, Int[]), state_id)
    end

    Q = Rational{BigInt}
    coordinates = Vector{Vector{Q}}(undef, length(state_keys))
    basis_state_ids_by_weight = Dict{T,Vector{Int}}()
    layer_ranks = NamedTuple[]

    for weight in sort!(collect(keys(groups)))
        state_ids = groups[weight]
        rows = PSeqWeightedStateKey{C}[state_keys[i] for i in state_ids]

        best_basis = nothing
        best_rank = -1
        best_prime = first(primes)
        for prime in primes
            basis = pseq_star_sparse_mod_basis(rows, prime)
            if basis.rank > best_rank
                best_rank = basis.rank
                best_prime = prime
                best_basis = basis
            end
        end

        exact = pseq_star_exact_span_coordinates(
            rows, best_basis.basis_indices, best_basis.pivot_columns,
        )
        exact.verified || error(
            "could not certify the exact forward-space basis at weight $weight: " *
            "row $(exact.counterexample.row), column $(exact.counterexample.column)",
        )

        basis_state_ids_by_weight[weight] =
            state_ids[best_basis.basis_indices]
        for (local_id, state_id) in enumerate(state_ids)
            coordinates[state_id] = exact.coordinates[local_id]
        end

        push!(layer_ranks, (
            total_weight=weight,
            states=length(state_ids),
            rank=best_rank,
            basis_prime=best_prime,
        ))
    end

    return (
        state_weights,
        coordinates,
        basis_state_ids_by_weight,
        layer_ranks,
    )
end

function pseq_star_build_linear_automaton(
    pool::PSeqPool{T},
    trie_nodes::Vector{PSeqTrieNode{C}},
    state_keys::Vector{PSeqWeightedStateKey{C}},
    nfa_state_totals::Vector{T},
    primes::Vector{Int64},
) where {T<:Integer,C<:Integer}
    state_weights, coordinates, basis_state_ids_by_weight, layer_ranks =
        pseq_star_linear_basis_data(state_keys, nfa_state_totals, primes)

    reduced_ids_by_weight = Dict{T,Vector{Int}}()
    basis_state_ids = Int[]
    for weight in sort!(collect(keys(basis_state_ids_by_weight)))
        original_ids = basis_state_ids_by_weight[weight]
        reduced_ids = collect(
            (length(basis_state_ids) + 1):(length(basis_state_ids) + length(original_ids))
        )
        reduced_ids_by_weight[weight] = reduced_ids
        append!(basis_state_ids, original_ids)
    end

    Q = Rational{BigInt}
    linear_nodes = Vector{PSeqStarLinearNode}(undef, length(basis_state_ids))
    edge_count = 0

    for (reduced_id, original_id) in enumerate(basis_state_ids)
        old_node = @inbounds trie_nodes[original_id]
        source_weight = @inbounds state_weights[original_id]
        accumulated = Dict{Tuple{Int,Int},Q}()

        for branch in old_node.branches
            child_original_id = branch.child_id
            child_weight = @inbounds state_weights[child_original_id]
            label = @inbounds pool.values[branch.label_id]
            source_weight - child_weight == label ||
                error("linear reduction encountered an inconsistent trie edge")

            child_coordinates = @inbounds coordinates[child_original_id]
            child_reduced_ids = get(reduced_ids_by_weight, child_weight, nothing)
            child_reduced_ids === nothing &&
                error("missing basis for child weight $child_weight")
            length(child_coordinates) == length(child_reduced_ids) ||
                error("linear-coordinate and child-basis dimensions differ")

            branch_scale = BigInt(branch.scale) // BigInt(1)
            for j in eachindex(child_coordinates)
                coefficient = branch_scale * child_coordinates[j]
                iszero(coefficient) && continue
                key = (branch.label_id, child_reduced_ids[j])
                accumulated[key] = get(accumulated, key, zero(Q)) + coefficient
            end
        end

        keys_sorted = sort!(collect(keys(accumulated)))
        branches = PSeqStarLinearBranch[]
        sizehint!(branches, length(keys_sorted))
        for key in keys_sorted
            coefficient = accumulated[key]
            iszero(coefficient) && continue
            push!(branches, PSeqStarLinearBranch(
                key[1], key[2], coefficient,
            ))
        end
        edge_count += length(branches)
        linear_nodes[reduced_id] = PSeqStarLinearNode(
            BigInt(old_node.terminal) // BigInt(1),
            branches,
        )
    end

    root_weight = @inbounds state_weights[1]
    root_basis_ids = @inbounds reduced_ids_by_weight[root_weight]
    root_coordinates = @inbounds coordinates[1]
    root_ids = Int[]
    root_weights = Q[]
    for i in eachindex(root_coordinates)
        coefficient = root_coordinates[i]
        iszero(coefficient) && continue
        push!(root_ids, root_basis_ids[i])
        push!(root_weights, coefficient)
    end

    return (
        nodes=linear_nodes,
        root_ids,
        root_weights,
        basis_state_ids,
        layer_ranks,
        edges=edge_count,
    )
end

function pseq_star_materialize_linear_automaton_paths(
    pool::PSeqPool{T},
    nodes::Vector{PSeqStarLinearNode},
    root_ids::Vector{Int},
    root_weights::Vector{Rational{BigInt}},
) where {T<:Integer}
    Q = Rational{BigInt}
    rational_result = Dict{Tuple,Q}()
    prefix = Int[]

    for root_index in eachindex(root_ids)
        root_weight = root_weights[root_index]
        iszero(root_weight) && continue
        empty!(prefix)
        stack = PSeqStarLinearWalkFrame[
            PSeqStarLinearWalkFrame(
                root_ids[root_index], 1, 0, root_weight, false,
            ),
        ]

        while !isempty(stack)
            frame = stack[end]
            node = @inbounds nodes[frame.node_id]

            if !frame.terminal_processed
                stack[end] = PSeqStarLinearWalkFrame(
                    frame.node_id, frame.next_branch, frame.prefix_length,
                    frame.scale, true,
                )

                if !iszero(node.terminal)
                    coefficient = frame.scale * node.terminal
                    if !iszero(coefficient)
                        word_values = Vector{T}(undef, length(prefix))
                        for i in eachindex(prefix)
                            value_id = @inbounds prefix[length(prefix) - i + 1]
                            word_values[i] = @inbounds pool.values[value_id]
                        end
                        key = Tuple(word_values)
                        rational_result[key] =
                            get(rational_result, key, zero(Q)) + coefficient
                    end
                end
                continue
            end

            if frame.next_branch <= length(node.branches)
                branch = @inbounds node.branches[frame.next_branch]
                stack[end] = PSeqStarLinearWalkFrame(
                    frame.node_id, frame.next_branch + 1,
                    frame.prefix_length, frame.scale, true,
                )
                next_scale = frame.scale * branch.weight
                if !iszero(next_scale)
                    push!(prefix, branch.label_id)
                    push!(stack, PSeqStarLinearWalkFrame(
                        branch.child_id, 1, length(prefix), next_scale, false,
                    ))
                end
            else
                pop!(stack)
                if isempty(stack)
                    empty!(prefix)
                else
                    resize!(prefix, stack[end].prefix_length)
                end
            end
        end
    end

    result = Dict{Tuple,BigInt}()
    for (word, coefficient) in rational_result
        iszero(coefficient) && continue
        denominator(coefficient) == 1 ||
            error("linear weighted automaton produced a non-integral output coefficient")
        result[word] = numerator(coefficient)
    end
    return result
end



# Incremental exact row-space basis. Pivot columns are kept in insertion order;
# the inverse is for A[j,i] = basis_i[pivot_j].
mutable struct PSeqStarLinearLayer{C<:Integer}
    basis_keys::Vector{PSeqWeightedStateKey{C}}
    pivot_columns::Vector{Int}
    inverse_numerator::Matrix{BigInt}
    inverse_denominator::BigInt
    coordinates::Dict{
        PSeqWeightedStateKey{C},
        Vector{Pair{Int,Rational{BigInt}}},
    }
    node_ids::Vector{Int}
end

function PSeqStarLinearLayer(::Type{C}) where {C<:Integer}
    return PSeqStarLinearLayer{C}(
        PSeqWeightedStateKey{C}[],
        Int[],
        Matrix{BigInt}(undef, 0, 0),
        BigInt(1),
        Dict{
            PSeqWeightedStateKey{C},
            Vector{Pair{Int,Rational{BigInt}}},
        }(),
        Int[],
    )
end

@inline function pseq_star_sparse_entry_bigint(
    entries::Vector{Pair{Int,C}},
    column::Int,
) where {C<:Integer}
    lo = 1
    hi = length(entries)
    while lo <= hi
        mid = (lo + hi) >>> 1
        current = @inbounds entries[mid].first
        if current < column
            lo = mid + 1
        elseif current > column
            hi = mid - 1
        else
            return BigInt((@inbounds entries[mid]).second)
        end
    end
    return BigInt(0)
end

function pseq_star_linear_layer_insert!(
    layer::PSeqStarLinearLayer{C},
    key::PSeqWeightedStateKey{C},
    node_id::Int,
) where {C<:Integer}
    cached = get(layer.coordinates, key, nothing)
    cached === nothing || return cached, false

    entries = key.entries
    isempty(entries) && error("cannot insert an empty weighted state")
    Q = Rational{BigInt}
    rank = length(layer.basis_keys)

    if rank == 0
        pivot = first(entries).first
        denominator = BigInt(first(entries).second)
        iszero(denominator) && error("linear basis selected a zero pivot")
        numerator = Matrix{BigInt}(undef, 1, 1)
        numerator[1, 1] = 1
        layer.inverse_numerator = numerator
        layer.inverse_denominator = denominator
        push!(layer.pivot_columns, pivot)
        push!(layer.basis_keys, key)
        push!(layer.node_ids, node_id)
        coordinates = Pair{Int,Q}[1 => one(Q)]
        layer.coordinates[key] = coordinates
        return coordinates, true
    end

    # Store A^-1 as M / d, where M and d are integers. Then
    # coefficients = M * rhs / d, without constructing Rational{BigInt}.
    inverse_numerator = layer.inverse_numerator
    inverse_denominator = layer.inverse_denominator
    rhs = Vector{BigInt}(undef, rank)
    for i in 1:rank
        rhs[i] = pseq_star_sparse_entry_bigint(entries, layer.pivot_columns[i])
    end
    coefficient_numerators = [BigInt(0) for _ in 1:rank]
    for i in 1:rank
        result = @inbounds coefficient_numerators[i]
        for j in 1:rank
            InPlace.addmul!(result, inverse_numerator[i, j], rhs[j])
        end
    end

    # residual = d * candidate - sum(z[i] * basis[i]), an integer row.
    # Mutate each BigInt accumulator through GMP instead of allocating a
    # product and a replacement sum for every sparse entry.
    residual = Dict{Int,BigInt}()
    for i in 1:rank
        coefficient = @inbounds coefficient_numerators[i]
        iszero(coefficient) && continue
        for entry in (@inbounds layer.basis_keys[i]).entries
            column = entry.first
            value = get!(residual, column) do
                BigInt(0)
            end
            InPlace.submul!(value, coefficient, entry.second)
            iszero(value) && delete!(residual, column)
        end
    end
    for entry in entries
        column = entry.first
        value = get!(residual, column) do
            BigInt(0)
        end
        InPlace.addmul!(value, inverse_denominator, entry.second)
        iszero(value) && delete!(residual, column)
    end

    if isempty(residual)
        coordinates = Pair{Int,Q}[]
        sizehint!(coordinates, rank)
        for i in 1:rank
            numerator = coefficient_numerators[i]
            iszero(numerator) ||
                push!(coordinates, i => (numerator // inverse_denominator))
        end
        layer.coordinates[key] = coordinates
        return coordinates, false
    end

    # Extend the pivot system at a nonzero residual column.
    new_pivot = minimum(keys(residual))
    schur_numerator = residual[new_pivot]

    # For A_new = [A rhs; u' alpha], det(A_new) is exactly
    # residual[new_pivot]. The block inverse formula gives the new
    # adjugate (inverse numerator) using integer arithmetic only.
    u = Vector{BigInt}(undef, rank)
    for i in 1:rank
        u[i] = pseq_star_sparse_entry_bigint(
            (@inbounds layer.basis_keys[i]).entries, new_pivot,
        )
    end

    # w = u' * M.
    w = [BigInt(0) for _ in 1:rank]
    for j in 1:rank
        value = @inbounds w[j]
        for i in 1:rank
            InPlace.addmul!(value, u[i], inverse_numerator[i, j])
        end
    end

    inverse_new = Matrix{BigInt}(undef, rank + 1, rank + 1)
    for i in 1:rank
        for j in 1:rank
            value = BigInt(0)
            InPlace.mul!(value, inverse_numerator[i, j], schur_numerator)
            InPlace.addmul!(value, coefficient_numerators[i], w[j])
            quotient, remainder = divrem(value, inverse_denominator)
            iszero(remainder) ||
                error("fraction-free inverse update was not exactly divisible")
            inverse_new[i, j] = quotient
        end
        inverse_new[i, rank + 1] = -coefficient_numerators[i]
        inverse_new[rank + 1, i] = -w[i]
    end
    inverse_new[rank + 1, rank + 1] = inverse_denominator

    # Keep the determinant scale: inverse_numerator remains adj(A)
    # and inverse_denominator remains det(A). Dividing by a common factor
    # would preserve the quotient but break the exact block-update divisibility.
    denominator_new = schur_numerator
    layer.inverse_numerator = inverse_new
    layer.inverse_denominator = denominator_new
    push!(layer.pivot_columns, new_pivot)
    push!(layer.basis_keys, key)
    push!(layer.node_ids, node_id)

    coordinates = Pair{Int,Q}[rank + 1 => one(Q)]
    layer.coordinates[key] = coordinates
    return coordinates, true
end


# Build the reachable input automaton directly in CSR form. State slots are
# assigned on first discovery, then processed in slot order so each state's
# outgoing edges occupy one contiguous range. This avoids retaining the
# Dict-of-vectors NFA and copying it into CSR afterward.
function pseq_build_star_input_csr(
    root_edges::Dict{PSeqEdgeKey,C},
    root_total::T,
    pool::PSeqPool{T},
    kernel::PSeqKernel{C},
) where {T<:Integer,C<:Integer}
    root_id = PSEQ_STAR_VIRTUAL_ROOT_ID
    state_ids = Int[root_id]
    state_totals = T[root_total]
    state_slots = Dict{Int,Int}(root_id => 1)
    sizehint!(state_ids, length(root_edges) + 1)
    sizehint!(state_totals, length(root_edges) + 1)
    sizehint!(state_slots, length(root_edges) + 1)

    offsets = Int[]
    sizehint!(offsets, length(root_edges) + 2)
    edges = PSeqStarCsrEdge{C}[]
    sizehint!(edges, length(root_edges))

    transition_workspace = PSeqTransitionWorkspace(C)
    weights_buffer = T[]
    transition_edges = 0
    cursor = 1

    while cursor <= length(state_ids)
        push!(offsets, length(edges) + 1)
        state_id = @inbounds state_ids[cursor]
        source_total = @inbounds state_totals[cursor]

        if state_id == root_id
            for (edge_key, coefficient) in root_edges
                iszero(coefficient) && continue
                child_id = edge_key.child_id
                child_total = (@inbounds pool.nodes[child_id]).total
                child_total < source_total ||
                    error("star virtual-root transition did not decrease total weight")

                label = @inbounds pool.values[edge_key.final_value_id]
                source_total - child_total == label ||
                    error("star virtual-root label does not equal the total-weight drop")
                label >= convert(T, 2) ||
                    error("star virtual-root edge produced a forbidden label")

                child_slot = get(state_slots, child_id, 0)
                if child_slot == 0
                    child_slot = length(state_ids) + 1
                    state_slots[child_id] = child_slot
                    push!(state_ids, child_id)
                    push!(state_totals, child_total)
                end
                push!(edges, PSeqStarCsrEdge{C}(child_slot, coefficient))
                transition_edges += 1
            end
        elseif state_id != PSEQ_EMPTY_ID
            state_node = @inbounds pool.nodes[state_id]
            state_node.total == source_total ||
                error("star CSR state total disagrees with its sequence node")
            pseq_state_weights!(weights_buffer, pool, state_id)
            transitions = pseq_transitions!(
                transition_workspace, weights_buffer, source_total, pool, kernel,
            )

            for (edge_key, coefficient) in transitions
                iszero(coefficient) && continue
                child_id = edge_key.child_id
                child_total = (@inbounds pool.nodes[child_id]).total
                child_total < source_total ||
                    error("star automaton transition did not decrease total weight")

                label = @inbounds pool.values[edge_key.final_value_id]
                source_total - child_total == label ||
                    error("star NFA label does not equal the total-weight drop")
                label >= convert(T, 2) ||
                    error("star NFA produced a forbidden output label")

                child_slot = get(state_slots, child_id, 0)
                if child_slot == 0
                    child_slot = length(state_ids) + 1
                    state_slots[child_id] = child_slot
                    push!(state_ids, child_id)
                    push!(state_totals, child_total)
                end
                push!(edges, PSeqStarCsrEdge{C}(child_slot, coefficient))
                transition_edges += 1
            end
        end

        cursor += 1
    end

    push!(offsets, length(edges) + 1)
    root_slot = 1
    terminal_slot = get(state_slots, PSEQ_EMPTY_ID, 0)
    terminal_slot != 0 || error("star CSR terminal state is missing")

    csr = PSeqStarCsr{T,C}(
        state_ids, state_totals, offsets, edges, root_slot, terminal_slot,
    )
    return csr, length(state_ids), transition_edges
end


mutable struct PSeqStarLazyNfa{T<:Integer,C<:Integer}
    state_ids::Vector{Int}
    state_totals::Vector{T}
    state_slots::Dict{Int,Int}
    outgoing::Vector{Union{Nothing,Vector{PSeqStarCsrEdge{C}}}}
    root_slot::Int
    terminal_slot::Int
    transition_workspace::PSeqTransitionWorkspace{C}
    kernel::PSeqKernel{C}
    weights_buffer::Vector{T}
    states_expanded::Int
    edges_generated::Int
    cached_edges::Int
    peak_cached_edges::Int
    released_edges::Int
    transition_ns::UInt64
end

function pseq_star_lazy_add_state!(
    nfa::PSeqStarLazyNfa{T,C},
    state_id::Int,
    state_total::T,
) where {T<:Integer,C<:Integer}
    slot = get(nfa.state_slots, state_id, 0)
    slot != 0 && return slot

    slot = length(nfa.state_ids) + 1
    nfa.state_slots[state_id] = slot
    push!(nfa.state_ids, state_id)
    push!(nfa.state_totals, state_total)
    push!(nfa.outgoing, nothing)
    state_id == PSEQ_EMPTY_ID && (nfa.terminal_slot = slot)
    return slot
end

function pseq_star_build_lazy_nfa(
    root_edges::Dict{PSeqEdgeKey,C},
    root_total::T,
    pool::PSeqPool{T},
    kernel::PSeqKernel{C},
) where {T<:Integer,C<:Integer}
    root_id = PSEQ_STAR_VIRTUAL_ROOT_ID
    nfa = PSeqStarLazyNfa{T,C}(
        Int[root_id],
        T[root_total],
        Dict{Int,Int}(root_id => 1),
        Union{Nothing,Vector{PSeqStarCsrEdge{C}}}[nothing],
        1,
        0,
        PSeqTransitionWorkspace(C),
        kernel,
        T[],
        0,
        0,
        0,
        0,
        0,
        UInt64(0),
    )

    root_outgoing = PSeqStarCsrEdge{C}[]
    sizehint!(root_outgoing, length(root_edges))
    for (edge_key, coefficient) in root_edges
        iszero(coefficient) && continue
        child_id = edge_key.child_id
        child_total = (@inbounds pool.nodes[child_id]).total
        child_total < root_total ||
            error("star virtual-root transition did not decrease total weight")

        final_weight = @inbounds pool.values[edge_key.final_value_id]
        root_total - child_total == final_weight ||
            error("star virtual-root label does not equal the total-weight drop")
        final_weight >= convert(T, 2) ||
            error("star virtual-root edge produced a forbidden label")

        child_slot = pseq_star_lazy_add_state!(nfa, child_id, child_total)
        push!(root_outgoing, PSeqStarCsrEdge{C}(child_slot, coefficient))
    end

    nfa.terminal_slot != 0 ||
        error("star lazy NFA terminal state is missing")
    nfa.outgoing[nfa.root_slot] = root_outgoing
    nfa.states_expanded = 1
    nfa.edges_generated = length(root_outgoing)
    nfa.cached_edges = length(root_outgoing)
    nfa.peak_cached_edges = nfa.cached_edges
    return nfa
end

function pseq_star_workspace_ensure_capacity!(
    workspace::PSeqStarDeterminizeWorkspace,
    state_count::Int,
)
    old_capacity = length(workspace.values)
    state_count <= old_capacity && return nothing

    resize!(workspace.values, state_count)
    resize!(workspace.stamps, state_count)
    fill!(@view(workspace.stamps[(old_capacity + 1):state_count]), zero(UInt32))
    return nothing
end

function pseq_star_lazy_edges!(
    nfa::PSeqStarLazyNfa{T,C},
    source_slot::Int,
    pool::PSeqPool{T};
    measure_phases::Bool=false,
) where {T<:Integer,C<:Integer}
    cached = @inbounds nfa.outgoing[source_slot]
    cached === nothing || return cached

    state_id = @inbounds nfa.state_ids[source_slot]
    source_total = @inbounds nfa.state_totals[source_slot]
    outgoing = PSeqStarCsrEdge{C}[]

    if state_id != PSEQ_EMPTY_ID
        state_node = @inbounds pool.nodes[state_id]
        state_node.total == source_total ||
            error("lazy star NFA state total disagrees with its sequence node")

        pseq_state_weights!(nfa.weights_buffer, pool, state_id)
        started_ns = measure_phases ? time_ns() : UInt64(0)
        transitions = pseq_transitions!(
            nfa.transition_workspace,
            nfa.weights_buffer,
            source_total,
            pool,
            nfa.kernel;
            output=Val(:children),
        )
        if measure_phases
            nfa.transition_ns += time_ns() - started_ns
        end

        sizehint!(outgoing, length(transitions))
        for (child_id, coefficient) in transitions
            iszero(coefficient) && continue
            child_total = (@inbounds pool.nodes[child_id]).total
            child_total < source_total ||
                error("lazy star NFA transition did not decrease total weight")

            label = source_total - child_total
            label >= convert(T, 2) ||
                error("lazy star NFA produced a forbidden output label")

            child_slot = pseq_star_lazy_add_state!(
                nfa, child_id, child_total,
            )
            push!(outgoing, PSeqStarCsrEdge{C}(child_slot, coefficient))
        end
    end

    nfa.outgoing[source_slot] = outgoing
    nfa.states_expanded += 1
    nfa.edges_generated += length(outgoing)
    nfa.cached_edges += length(outgoing)
    nfa.peak_cached_edges = max(nfa.peak_cached_edges, nfa.cached_edges)
    return outgoing
end

function pseq_star_lazy_release_above!(
    nfa::PSeqStarLazyNfa,
    weight::T,
) where {T<:Integer}
    released = 0
    for slot in eachindex(nfa.outgoing)
        (@inbounds nfa.state_totals[slot]) > weight || continue
        outgoing = @inbounds nfa.outgoing[slot]
        outgoing === nothing && continue
        released += length(outgoing)
        nfa.outgoing[slot] = nothing
    end
    nfa.cached_edges -= released
    nfa.released_edges += released
    return released
end

function pseq_star_lazy_release_all!(nfa::PSeqStarLazyNfa)
    released = 0
    for slot in eachindex(nfa.outgoing)
        outgoing = @inbounds nfa.outgoing[slot]
        outgoing === nothing && continue
        released += length(outgoing)
        nfa.outgoing[slot] = nothing
    end
    nfa.cached_edges -= released
    nfa.released_edges += released
    return released
end

function pseq_star_build_online_linear_automaton(
    nfa::PSeqStarLazyNfa{T,C},
    pool::PSeqPool{T},
    ::Type{C};
    measure_phases::Bool=false,
) where {T<:Integer,C<:Integer}
    linear_started_ns = measure_phases ? time_ns() : UInt64(0)
    workspace = PSeqStarDeterminizeWorkspace(C, length(nfa.state_ids))

    Q = Rational{BigInt}
    layers = Dict{T,PSeqStarLinearLayer{C}}()
    basis_keys = PSeqWeightedStateKey{C}[]
    basis_totals = T[]
    linear_nodes = PSeqStarLinearNode[]
    pending = Int[]

    root_key = pseq_weighted_state_key(
        Pair{Int,C}[nfa.root_slot => one(C)],
    )
    root_total = @inbounds nfa.state_totals[nfa.root_slot]
    root_layer = get!(layers, root_total) do
        PSeqStarLinearLayer(C)
    end
    _, root_is_new = pseq_star_linear_layer_insert!(root_layer, root_key, 1)
    root_is_new || error("failed to initialize the star linear basis")
    push!(basis_keys, root_key)
    push!(basis_totals, root_total)
    push!(linear_nodes, PSeqStarLinearNode(zero(Q), PSeqStarLinearBranch[]))
    pseq_star_heap_push!(pending, 1, basis_totals)

    candidate_vectors = 0
    dependent_candidates = 0
    closure_processed_states = 0
    basis_processed_states = 0
    linear_edges = 0
    max_active_width = 1
    max_subset_width = 1
    rhs_edge_visits = 0
    closure_edge_visits = 0

    while !isempty(pending)
        max_active_width = max(max_active_width, length(pending))
        source_id = pseq_star_heap_pop!(pending, basis_totals)
        basis_processed_states += 1
        state_key = @inbounds basis_keys[source_id]
        source_weight = @inbounds basis_totals[source_id]
        max_subset_width = max(max_subset_width, length(state_key.entries))

        for entry in state_key.entries
            (@inbounds nfa.state_totals[entry.first]) == source_weight ||
                error("star linear basis state mixes total-weight layers")
        end

        terminal = zero(C)
        pseq_star_workspace_reset!(workspace)

        # Form rhs = vA.
        for entry in state_key.entries
            source_slot = entry.first
            source_coefficient = entry.second
            source_slot == nfa.terminal_slot && (terminal = source_coefficient)

            outgoing = pseq_star_lazy_edges!(
                nfa, source_slot, pool; measure_phases,
            )
            pseq_star_workspace_ensure_capacity!(
                workspace, length(nfa.state_ids),
            )
            if measure_phases
                rhs_edge_visits += length(outgoing)
            end
            for edge in outgoing
                pseq_star_workspace_accumulate_product!(
                    workspace,
                    edge.child_slot,
                    source_coefficient,
                    edge.coefficient,
                    1,
                    nfa.state_totals,
                )
            end
        end

        # Solve h + hA = vA by topological substitution.
        max_active_width = max(max_active_width, length(workspace.heap))
        while !isempty(workspace.heap)
            max_active_width = max(max_active_width, length(workspace.heap))
            source_slot = pseq_star_heap_pop!(
                workspace.heap, csr.state_totals,
            )
            coefficient = @inbounds workspace.values[source_slot]
            iszero(coefficient) && continue
            closure_processed_states += 1

            outgoing = pseq_star_lazy_edges!(
                nfa, source_slot, pool; measure_phases,
            )
            pseq_star_workspace_ensure_capacity!(
                workspace, length(nfa.state_ids),
            )
            if measure_phases
                closure_edge_visits += length(outgoing)
            end
            for edge in outgoing
                pseq_star_workspace_accumulate_product!(
                    workspace,
                    edge.child_slot,
                    coefficient,
                    edge.coefficient,
                    -1,
                    nfa.state_totals,
                )
            end
        end

        groups = Dict{T,Vector{Pair{Int,C}}}()
        for slot in workspace.touched
            coefficient = @inbounds workspace.values[slot]
            iszero(coefficient) && continue
            target_weight = @inbounds nfa.state_totals[slot]
            label = source_weight - target_weight
            label >= convert(T, 2) ||
                error("star SPA closure produced a forbidden output label $label")
            push!(get!(groups, label, Pair{Int,C}[]), slot => coefficient)
        end

        accumulated = Dict{Tuple{Int,Int},Q}()
        labels = sort!(collect(keys(groups)))
        for label in labels
            scale, child_key = pseq_normalize_weighted_state(groups[label])
            child_key === nothing && continue

            target_weight = source_weight - label
            target_layer = get!(layers, target_weight) do
                PSeqStarLinearLayer(C)
            end
            candidate_vectors += 1
            new_node_id = length(basis_keys) + 1
            child_coordinates, is_new = pseq_star_linear_layer_insert!(
                target_layer, child_key, new_node_id,
            )

            if is_new
                push!(basis_keys, child_key)
                push!(basis_totals, target_weight)
                push!(linear_nodes, PSeqStarLinearNode(
                    zero(Q), PSeqStarLinearBranch[],
                ))
                pseq_star_heap_push!(pending, new_node_id, basis_totals)
            else
                dependent_candidates += 1
            end

            label_id = pseq_intern_value!(pool, label)
            branch_scale = BigInt(scale) // BigInt(1)
            for coordinate in child_coordinates
                target_id = @inbounds target_layer.node_ids[coordinate.first]
                weight = branch_scale * coordinate.second
                iszero(weight) && continue
                key = (label_id, target_id)
                accumulated[key] = get(accumulated, key, zero(Q)) + weight
            end
        end

        branch_keys = sort!(collect(keys(accumulated)))
        branches = PSeqStarLinearBranch[]
        sizehint!(branches, length(branch_keys))
        for key in branch_keys
            weight = accumulated[key]
            iszero(weight) && continue
            push!(branches, PSeqStarLinearBranch(
                key[1], key[2], weight,
            ))
        end
        linear_edges += length(branches)
        linear_nodes[source_id] = PSeqStarLinearNode(
            BigInt(terminal) // BigInt(1),
            branches,
        )

        # Future basis rows are processed in nonincreasing total weight.
        # A source above the next basis weight cannot be reached again.
        if isempty(pending)
            pseq_star_lazy_release_all!(nfa)
        else
            next_weight = @inbounds basis_totals[pending[1]]
            next_weight < source_weight &&
                pseq_star_lazy_release_above!(nfa, next_weight)
        end
    end

    layer_ranks = [
        (total_weight=weight, rank=length(layer.basis_keys))
        for (weight, layer) in layers
    ]
    sort!(layer_ranks; by=layer -> layer.total_weight)

    return (
        nodes=linear_nodes,
        root_ids=Int[1],
        root_weights=Q[one(Q)],
        node_totals=basis_totals,
        basis_states=length(basis_keys),
        basis_processed_states,
        closure_processed_states,
        candidate_vectors,
        dependent_candidates,
        linear_edges,
        max_active_width,
        max_subset_width,
        layer_ranks,
        nfa_states_discovered=length(nfa.state_ids),
        nfa_states_expanded=nfa.states_expanded,
        nfa_edges_generated=nfa.edges_generated,
        nfa_cached_edges=nfa.cached_edges,
        nfa_peak_cached_edges=nfa.peak_cached_edges,
        nfa_edges_released=nfa.released_edges,
        lazy_transition_ns=nfa.transition_ns,
        linear_basis_ns=measure_phases ? time_ns() - linear_started_ns : UInt64(0),
        rhs_edge_visits,
        closure_edge_visits,
    )
end

function pseq_run_star_linear(
    index,
    ::Type{C};
    with_stats::Bool=false,
) where {C<:Integer}
    total_started_ns = with_stats ? time_ns() : UInt64(0)
    stage_started_ns = with_stats ? time_ns() : UInt64(0)
    dag = pseq_star_run_dag(index)
    input_dag_ns = with_stats ? time_ns() - stage_started_ns : UInt64(0)
    T = eltype(dag.prefix_weights)
    total_weight = dag.prefix_weights[end]
    pool = PSeqPool{T}(;
        small_value_limit=Int(min(maximum(dag.prefix_weights[2:end]), 16)),
    )
    kernel = PSeqKernel(T, C)

    stage_started_ns = with_stats ? time_ns() : UInt64(0)
    root_edges = pseq_transitions_star_dag!(dag, pool, kernel)
    root_transitions_ns = with_stats ? time_ns() - stage_started_ns : UInt64(0)

    stage_started_ns = with_stats ? time_ns() : UInt64(0)
    nfa = pseq_star_build_lazy_nfa(
        root_edges, total_weight, pool, kernel,
    )
    input_nfa_init_ns = with_stats ? time_ns() - stage_started_ns : UInt64(0)

    linear = pseq_star_build_online_linear_automaton(
        nfa, pool, C;
        measure_phases=with_stats,
    )

    stage_started_ns = with_stats ? time_ns() : UInt64(0)
    result, materialize_stats = pseq_star_materialize_linear_automaton(
        pool, linear.nodes, linear.root_ids, linear.root_weights,
        linear.node_totals,
    )
    materialize_ns = with_stats ? time_ns() - stage_started_ns : UInt64(0)
    total_ns = with_stats ? time_ns() - total_started_ns : UInt64(0)
    with_stats || return result

    stats = (
        input_dag_states=length(dag.nodes),
        input_dag_edges=dag.edge_count,
        root_transition_edges=length(root_edges),
        nfa_states=linear.nfa_states_discovered,
        nfa_states_expanded=linear.nfa_states_expanded,
        nfa_edges=linear.nfa_edges_generated,
        nfa_edges_generated=linear.nfa_edges_generated,
        nfa_cached_edges=linear.nfa_cached_edges,
        nfa_peak_cached_edges=linear.nfa_peak_cached_edges,
        nfa_edges_released=linear.nfa_edges_released,
        basis_states=linear.basis_states,
        linear_states=linear.basis_states,
        linear_edges=linear.linear_edges,
        candidate_vectors=linear.candidate_vectors,
        dependent_candidates=linear.dependent_candidates,
        exact_rank=linear.basis_states,
        layers=linear.layer_ranks,
        basis_processed_states=linear.basis_processed_states,
        closure_processed_states=linear.closure_processed_states,
        max_subset_width=linear.max_subset_width,
        max_active_width=linear.max_active_width,
        csr_states=linear.csr_states,
        csr_edges=linear.csr_edges,
        coefficient_backend=(C === Int128 ? :int128 : :bigint),
        output_terms=length(result),
        materializer=materialize_stats,
        rhs_edge_visits=linear.rhs_edge_visits,
        closure_edge_visits=linear.closure_edge_visits,
        phase_times_ns=(
            input_dag=input_dag_ns,
            root_transitions=root_transitions_ns,
            lazy_nfa_init=input_nfa_init_ns,
            lazy_transitions=linear.lazy_transition_ns,
            linear_basis=linear.linear_basis_ns - linear.lazy_transition_ns,
            materialize=materialize_ns,
            total=total_ns,
        ),
    )
    return result, stats
end
"""
    drop1_star_linear(index; with_stats=false, coefficient_backend=:auto)

Compute the star Drop1 expansion using an exact rational linear weighted
automaton. Only independent basis vectors are expanded; dependent vectors
are represented by exact coordinates in the basis of their weight layer.
"""
function drop1_star_linear(
    index;
    with_stats::Bool=false,
    coefficient_backend::Symbol=:auto,
)
    if coefficient_backend === :bigint
        return pseq_run_star_linear(index, BigInt; with_stats)
    elseif coefficient_backend === :int128
        return pseq_run_star_linear(index, Int128; with_stats)
    elseif coefficient_backend !== :auto
        throw(ArgumentError(
            "coefficient_backend must be :auto, :int128, or :bigint",
        ))
    end

    try
        return pseq_run_star_linear(index, Int128; with_stats)
    catch err
        err isa OverflowError || rethrow()
        return pseq_run_star_linear(index, BigInt; with_stats)
    end
end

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
    determinized_totals = T[]
    nodes, _, _, trie_edges, max_subset_width, determinize_stats =
        pseq_weighted_determinize_star_spa(
            graph, PSEQ_STAR_VIRTUAL_ROOT_ID, pool, C;
            virtual_root_total=total_weight,
            state_keys_out=state_keys,
            state_totals_out=determinized_totals,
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
        state_keys, determinized_totals, primes, nfa_layer_state_counts;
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

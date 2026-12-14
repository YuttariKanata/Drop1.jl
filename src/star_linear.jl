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
function pseq_star_sparse_mod_rank(
    state_keys::Vector{PSeqWeightedStateKey{C}},
    prime::Int64,
) where {C<:Integer}
    pseq_star_small_prime(prime) ||
        throw(ArgumentError("modulus $prime is not prime"))

    basis = Dict{Int,Vector{Pair{Int,Int64}}}()
    rank = 0

    for state_key in state_keys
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
                rank += 1
                break
            end

            factor = first(row).second
            pseq_star_sparse_submul!(
                work, row, factor, pivot_row, prime,
            )
            row, work = work, row
        end
    end

    return rank
end

function pseq_star_forward_rank_summary(
    state_keys::Vector{PSeqWeightedStateKey{C}},
    state_totals::Vector{T},
    primes::Vector{Int64},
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

        for (i, prime) in enumerate(primes)
            rank = pseq_star_sparse_mod_rank(rows, prime)
            total_ranks[i] += rank
            push!(layer_ranks, prime => rank)
        end

        push!(layers, (
            total_weight=weight,
            states=length(rows),
            rank_by_prime=Tuple(layer_ranks),
        ))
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

    return (
        layers=layers,
        total_rank_by_prime=total_rank_by_prime,
    )
end

function pseq_run_star_linear_diagnostics(
    index,
    ::Type{C},
    primes::Vector{Int64},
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
    state_totals = T[]
    nodes, _, _, trie_edges, max_subset_width, determinize_stats =
        pseq_weighted_determinize_star_spa(
            graph, PSEQ_STAR_VIRTUAL_ROOT_ID, pool, C;
            virtual_root_total=total_weight,
            state_keys_out=state_keys,
            state_totals_out=state_totals,
        )

    summary = pseq_star_forward_rank_summary(
        state_keys, state_totals, primes,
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
        total_rank_by_prime=summary.total_rank_by_prime,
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
bound on the exact rank over Q; agreement across several primes is evidence
for, but not a proof of, the exact rank. This diagnostic does not construct
the final output Dict and does not minimize the reverse trie.
"""
function drop1_star_linear_diagnostics(
    index;
    primes=(1_000_000_007, 1_000_000_009),
    coefficient_backend::Symbol=:auto,
)
    moduli = pseq_star_validate_primes(primes)

    if coefficient_backend === :bigint
        return pseq_run_star_linear_diagnostics(index, BigInt, moduli)
    elseif coefficient_backend === :int128
        return pseq_run_star_linear_diagnostics(index, Int128, moduli)
    elseif coefficient_backend !== :auto
        throw(ArgumentError(
            "coefficient_backend must be :auto, :int128, or :bigint",
        ))
    end

    try
        return pseq_run_star_linear_diagnostics(index, Int128, moduli)
    catch err
        err isa OverflowError || rethrow()
        return pseq_run_star_linear_diagnostics(index, BigInt, moduli)
    end
end

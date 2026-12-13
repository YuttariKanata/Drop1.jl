function pseq_run_with_coefficients(
    weights::Vector{T},
    ::Type{C},
    with_stats::Bool,
    solver_backend::Symbol,
) where {T<:Integer,C<:Integer}
    small_value_limit = Int(min(maximum(weights), 16))
    pool = PSeqPool{T}(;
        small_value_limit,
        collect_stats=with_stats,
    )
    root_id = pseq_intern_sequence!(pool, weights)
    kernel = PSeqKernel(T, C)

    if solver_backend === :dict
        result_ids, state_count = pseq_solve(root_id, pool, kernel)
        result = pseq_materialize_result(pool, result_ids)
        trie_stats = (
            transition_edges=0,
            trie_states=0,
            trie_edges=0,
            max_subset_width=0,
        )
    elseif solver_backend === :reverse_trie
        result, trie_stats = pseq_reverse_trie_solve(root_id, pool, kernel)
        state_count = trie_stats.states
    else
        throw(ArgumentError("solver_backend must be :dict or :reverse_trie"))
    end

    with_stats || return result

    stats = (
        states=state_count,
        sequence_nodes=length(pool.nodes) - 1,
        unique_integer_values=length(pool.values),
        value_intern_hits=pool.value_hits,
        value_intern_misses=pool.value_misses,
        sequence_intern_hits=pool.link_hits,
        sequence_intern_misses=pool.link_misses,
        binomial_cache_entries=length(kernel.binomial_cache),
        big_binomial_fallbacks=kernel.big_binomial_fallbacks,
        coefficient_backend=(C === Int128 ? :int128 : :bigint),
        solver_backend=solver_backend,
        transition_edges=trie_stats.transition_edges,
        trie_states=trie_stats.trie_states,
        trie_edges=trie_stats.trie_edges,
        max_subset_width=trie_stats.max_subset_width,
        output_terms=length(result),
        max_output_depth=foldl(max, (length(word) for word in keys(result)); init=0),
        output_weight_check=all(word -> sum(word) == sum(weights), keys(result)),
    )
    return result, stats
end

function drop1_persistent_from_c(
    c;
    with_stats::Bool=false,
    coefficient_backend::Symbol=:auto,
    solver_backend::Symbol=:dict,
)
    weights = pseq_validate_c(c)

    if coefficient_backend === :bigint
        return pseq_run_with_coefficients(
            weights, BigInt, with_stats, solver_backend,
        )
    elseif coefficient_backend === :int128
        return pseq_run_with_coefficients(
            weights, Int128, with_stats, solver_backend,
        )
    elseif coefficient_backend !== :auto
        throw(ArgumentError("coefficient_backend must be :auto, :int128, or :bigint"))
    end

    # Most practical inputs fit in Int128. On any checked arithmetic overflow,
    # discard the partial attempt and recompute exactly with arbitrary precision.
    try
        return pseq_run_with_coefficients(
            weights, Int128, with_stats, solver_backend,
        )
    catch err
        err isa OverflowError || rethrow()
        return pseq_run_with_coefficients(
            weights, BigInt, with_stats, solver_backend,
        )
    end
end

drop1_persistent(index; kwargs...) =
    drop1_persistent_from_c(pseq_index_to_c(index); kwargs...)

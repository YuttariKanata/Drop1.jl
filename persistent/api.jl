function drop1_persistent_from_c(c; with_stats::Bool=false)
    weights = pseq_validate_c(c)
    small_value_limit = Int(min(maximum(weights), 16))
    pool = PSeqPool{eltype(weights)}(;
        small_value_limit,
        collect_stats=with_stats,
    )
    root_id = pseq_intern_sequence!(pool, weights)
    kernel = PSeqKernel(eltype(weights))
    result_ids, state_count = pseq_solve(root_id, pool, kernel)
    result = pseq_materialize_result(pool, result_ids)

    if !with_stats
        return result
    end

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
        output_terms=length(result),
        max_output_depth=foldl(max, (length(word) for word in keys(result)); init=0),
        output_weight_check=all(word -> sum(word) == sum(weights), keys(result)),
    )
    return result, stats
end

drop1_persistent(index; kwargs...) = drop1_persistent_from_c(pseq_index_to_c(index); kwargs...)

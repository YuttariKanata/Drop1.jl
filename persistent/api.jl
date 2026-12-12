function pseq_run_with_coefficients(weights::Vector{T}, ::Type{C},
                                       with_stats::Bool) where {T<:Integer,C<:Integer}
    small_value_limit = Int(min(maximum(weights), 16))
    pool = PSeqPool{T}(;
        small_value_limit,
        collect_stats=with_stats,
    )
    root_id = pseq_intern_sequence!(pool, weights)
    kernel = PSeqKernel(T, C)
    result_ids, state_count = pseq_solve(root_id, pool, kernel)
    result = pseq_materialize_result(pool, result_ids)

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
        output_terms=length(result),
        max_output_depth=foldl(max, (length(word) for word in keys(result)); init=0),
        output_weight_check=all(word -> sum(word) == sum(weights), keys(result)),
    )
    return result, stats
end

function drop1_persistent_from_c(c;
                                 with_stats::Bool=false,
                                 coefficient_backend::Symbol=:auto)
    weights = pseq_validate_c(c)

    if coefficient_backend === :bigint
        return pseq_run_with_coefficients(weights, BigInt, with_stats)
    elseif coefficient_backend === :int128
        return pseq_run_with_coefficients(weights, Int128, with_stats)
    elseif coefficient_backend !== :auto
        throw(ArgumentError("coefficient_backend must be :auto, :int128, or :bigint"))
    end

    # Most practical inputs fit comfortably in Int128. If any binomial factor,
    # product, or accumulated coefficient overflows, discard the partial run
    # and recompute from scratch using arbitrary-precision BigInts.
    try
        return pseq_run_with_coefficients(weights, Int128, with_stats)
    catch err
        err isa OverflowError || rethrow()
        return pseq_run_with_coefficients(weights, BigInt, with_stats)
    end
end

drop1_persistent(index; kwargs...) =
    drop1_persistent_from_c(pseq_index_to_c(index); kwargs...)

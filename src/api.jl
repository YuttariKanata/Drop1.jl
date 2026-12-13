function pseq_run_with_coefficients(
    weights::Vector{T},
    ::Type{C},
    with_stats::Bool,
    solver_backend::Symbol,
    determinize_backend::Symbol,
    minimize_trie::Bool,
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
            trie_states_before_minimization=0,
            trie_states=0,
            trie_edges_before_minimization=0,
            trie_edges=0,
            max_subset_width=0,
            suffix_series_merges=0,
            determinize_backend=:none,
            determinize_storage=:none,
            determinize_accumulator_slots=0,
        )
    elseif solver_backend === :reverse_trie
        result, trie_stats = pseq_reverse_trie_solve(
            root_id, pool, kernel;
            determinize_backend,
            minimize_trie,
        )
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
        trie_states_before_minimization=trie_stats.trie_states_before_minimization,
        trie_states=trie_stats.trie_states,
        trie_edges_before_minimization=trie_stats.trie_edges_before_minimization,
        trie_edges=trie_stats.trie_edges,
        max_subset_width=trie_stats.max_subset_width,
        suffix_series_merges=trie_stats.suffix_series_merges,
        determinize_backend=trie_stats.determinize_backend,
        determinize_storage=trie_stats.determinize_storage,
        determinize_accumulator_slots=trie_stats.determinize_accumulator_slots,
        output_terms=length(result),
        max_output_depth=foldl(max, (length(word) for word in keys(result)); init=0),
        output_weight_check=all(word -> sum(word) == sum(weights), keys(result)),
    )
    return result, stats
end

"""
    drop1_from_c(c; with_stats=false, coefficient_backend=:auto,
                 solver_backend=:reverse_trie, determinize_backend=:spa,
                 minimize_trie=true)

正の整数からなる偶数長の c 表現を Drop1 展開する。
戻り値は `Dict{Tuple,BigInt}`。`with_stats=true` の場合は
`(result, stats)` を返す。

- `coefficient_backend`: `:auto`, `:int128`, `:bigint`
- `solver_backend`: `:reverse_trie`, `:dict`
- `determinize_backend`: `:spa`, `:dict`（reverse-trie 使用時）
- `minimize_trie`: reverse-trie の suffix-series minimization を有効にする
"""
function drop1_from_c(
    c;
    with_stats::Bool=false,
    coefficient_backend::Symbol=:auto,
    solver_backend::Symbol=:reverse_trie,
    determinize_backend::Symbol=:spa,
    minimize_trie::Bool=true,
)
    weights = pseq_validate_c(c)

    if coefficient_backend === :bigint
        return pseq_run_with_coefficients(
            weights, BigInt, with_stats, solver_backend,
            determinize_backend, minimize_trie,
        )
    elseif coefficient_backend === :int128
        return pseq_run_with_coefficients(
            weights, Int128, with_stats, solver_backend,
            determinize_backend, minimize_trie,
        )
    elseif coefficient_backend !== :auto
        throw(ArgumentError("coefficient_backend must be :auto, :int128, or :bigint"))
    end

    # Most practical inputs fit in Int128. On any checked arithmetic overflow,
    # discard the partial attempt and recompute exactly with arbitrary precision.
    try
        return pseq_run_with_coefficients(
            weights, Int128, with_stats, solver_backend,
            determinize_backend, minimize_trie,
        )
    catch err
        err isa OverflowError || rethrow()
        return pseq_run_with_coefficients(
            weights, BigInt, with_stats, solver_backend,
            determinize_backend, minimize_trie,
        )
    end
end

"""
    drop1(index; kwargs...)

入力 index の Drop1 展開を計算する。戻り値は `Dict{Tuple,BigInt}`。
既定では weighted reverse-trie solver と SPA determinization を使う。
`with_stats=true` を指定すると、結果と計算統計を返す。
"""
drop1(index; kwargs...) =
    drop1_from_c(pseq_index_to_c(index); kwargs...)

"""
    drop1_coefficient(index, term; coefficient_backend=:auto)
    drop1_coefficient_from_c(c, term; coefficient_backend=:auto)

Drop1 の形式的展開における指定項の係数だけを計算する。
全展開を構築せず、指定された項を逆順にたどる。
戻り値は常に `BigInt`。

`term` は 2 以上の整数からなる非空の添字。
`coefficient_backend` は `:auto`, `:int128`, `:bigint`。
重さが入力と異なる項の係数は 0。
"""
function drop1_coefficient_from_c(
    c,
    term;
    coefficient_backend::Symbol=:auto,
)
    coefficient_backend in (:auto, :int128, :bigint) ||
        throw(ArgumentError(
            "coefficient_backend must be :auto, :int128, or :bigint",
        ))

    weights = pseq_validate_c(c)
    raw_term = pseq_collect_positive(term, "term")
    all(value -> value >= 2, raw_term) ||
        throw(ArgumentError("term entries must be at least 2"))

    input_weight = sum(BigInt, weights)
    term_weight = sum(BigInt, raw_term)
    term_weight == input_weight || return BigInt(0)

    T = eltype(weights)
    target = T[convert(T, value) for value in raw_term]

    if coefficient_backend === :bigint
        return pseq_target_coefficient(weights, target, BigInt)
    elseif coefficient_backend === :int128
        return pseq_target_coefficient(weights, target, Int128)
    end

    try
        return pseq_target_coefficient(weights, target, Int128)
    catch err
        err isa OverflowError || rethrow()
        return pseq_target_coefficient(weights, target, BigInt)
    end
end

drop1_coefficient(index, term; kwargs...) =
    drop1_coefficient_from_c(pseq_index_to_c(index), term; kwargs...)

"""
    show_drop1(io, expansion; limit=20)
    show_drop1(expansion; limit=20)

Drop1 展開を辞書順で表示する。項数が `limit` を超える場合は残りを省略する。
元の辞書は変更しない。
"""
function show_drop1(
    io::IO,
    expansion::AbstractDict;
    limit::Integer=20,
)
    limit >= 0 || throw(ArgumentError("limit must be nonnegative"))

    words = [word for word in keys(expansion) if !iszero(expansion[word])]
    sort!(words)
    term_count = length(words)
    shown = Int(min(limit, term_count))

    println(io, "Drop1 展開：", term_count, " 項")
    if term_count == 0
        println(io, "  0")
        return nothing
    end

    for i in 1:shown
        word = words[i]
        coefficient = expansion[word]
        print(io, coefficient < 0 ? "  − " : "  + ")
        print(io, abs(coefficient), " × ")
        show(io, word)
        println(io)
    end

    omitted = term_count - shown
    omitted > 0 && println(io, "  … 残り ", omitted, " 項を省略")
    return nothing
end

show_drop1(expansion::AbstractDict; kwargs...) =
    show_drop1(stdout, expansion; kwargs...)

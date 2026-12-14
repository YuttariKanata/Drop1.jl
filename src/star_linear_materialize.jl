# Bottom-up polynomial DP for the exact linear weighted automaton.
#
# The old DFS expands every accepting path separately. Here each basis state
# gets one sparse polynomial for its remaining output suffix. Words are
# hash-consed in an append-only trie, and each state's polynomial is computed
# once in increasing total-weight order. Reference counts release child
# polynomials after their final parent has consumed them.
#
# Coefficients are kept as integer numerators over one common denominator per
# node. This avoids a Rational{BigInt} multiplication and gcd normalization
# for every polynomial term.

struct PSeqStarWordPool
    parents::Vector{Int}
    labels::Vector{Int}
    ids::Dict{Tuple{Int,Int},Int}
end

PSeqStarWordPool() = PSeqStarWordPool(
    Int[0], Int[0], Dict{Tuple{Int,Int},Int}(),
)

@inline function pseq_star_word_append!(
    words::PSeqStarWordPool,
    parent_id::Int,
    label_id::Int,
)
    key = (parent_id, label_id)
    word_id = get(words.ids, key, 0)
    word_id != 0 && return word_id

    word_id = length(words.parents) + 1
    push!(words.parents, parent_id)
    push!(words.labels, label_id)
    words.ids[key] = word_id
    return word_id
end

@inline function pseq_star_int_accumulate_product!(
    target::Dict{Int,BigInt},
    word_id::Int,
    factor::BigInt,
    coefficient::BigInt,
)
    (iszero(factor) || iszero(coefficient)) && return nothing

    current = get(target, word_id, nothing)
    if current === nothing
        product = BigInt(0)
        InPlace.mul!(product, factor, coefficient)
        iszero(product) || (target[word_id] = product)
    else
        InPlace.addmul!(current, factor, coefficient)
        iszero(current) && delete!(target, word_id)
    end
    return nothing
end

function pseq_star_word_to_tuple(
    pool::PSeqPool{T},
    words::PSeqStarWordPool,
    word_id::Int,
) where {T<:Integer}
    1 <= word_id <= length(words.parents) ||
        throw(BoundsError(words.parents, word_id))

    depth = 0
    cursor = word_id
    while cursor != 1
        cursor >= 2 || error("invalid persistent-word parent chain")
        depth += 1
        cursor = @inbounds words.parents[cursor]
    end

    values = Vector{T}(undef, depth)
    cursor = word_id
    for i in depth:-1:1
        label_id = @inbounds words.labels[cursor]
        values[i] = @inbounds pool.values[label_id]
        cursor = @inbounds words.parents[cursor]
    end
    return Tuple(values)
end

function pseq_star_materialize_linear_automaton(
    pool::PSeqPool{T},
    nodes::Vector{PSeqStarLinearNode},
    root_ids::Vector{Int},
    root_weights::Vector{Rational{BigInt}},
    node_totals::Vector{W},
) where {T<:Integer,W<:Integer}
    node_count = length(nodes)
    length(node_totals) == node_count ||
        throw(DimensionMismatch("node and total-weight counts differ"))
    length(root_ids) == length(root_weights) ||
        throw(DimensionMismatch("root IDs and root weights differ"))

    remaining_uses = zeros(Int, node_count)
    for source_id in eachindex(nodes)
        source_weight = @inbounds node_totals[source_id]
        for branch in (@inbounds nodes[source_id]).branches
            child_id = branch.child_id
            1 <= child_id <= node_count ||
                throw(BoundsError(nodes, child_id))
            child_weight = @inbounds node_totals[child_id]
            source_weight > child_weight ||
                error("linear automaton is not acyclic by total weight")
            remaining_uses[child_id] += 1
        end
    end

    for root_id in root_ids
        1 <= root_id <= node_count || throw(BoundsError(nodes, root_id))
        remaining_uses[root_id] += 1
    end

    # A table for a lower-weight child is ready before its parent is visited.
    order = sortperm(node_totals)
    tables = Vector{Union{Nothing,Dict{Int,BigInt}}}(undef, node_count)
    fill!(tables, nothing)
    denominators = Vector{BigInt}(undef, node_count)
    words = PSeqStarWordPool()

    live_entries = 0
    peak_live_entries = 0
    total_table_entries = 0
    term_updates = 0
    processed_nodes = 0
    released_tables = 0
    max_denominator_bits = 1

    for node_id in order
        # Nodes not connected to any parent or requested root cannot affect
        # the final series.
        remaining_uses[node_id] == 0 && continue

        node = @inbounds nodes[node_id]
        node_denominator = BigInt(denominator(node.terminal))

        # Find a common denominator for terminal + all weighted child series.
        for branch in node.branches
            iszero(branch.weight) && continue
            child_id = branch.child_id
            child_table = @inbounds tables[child_id]
            child_table === nothing &&
                error("child polynomial $child_id was not computed before node $node_id")
            isempty(child_table) && continue

            branch_denominator =
                BigInt(denominator(branch.weight)) *
                (@inbounds denominators[child_id])
            node_denominator = lcm(node_denominator, branch_denominator)
        end

        polynomial = Dict{Int,BigInt}()
        if !iszero(node.terminal)
            terminal_scale = div(
                node_denominator, BigInt(denominator(node.terminal)),
            )
            terminal_coefficient =
                BigInt(numerator(node.terminal)) * terminal_scale
            iszero(terminal_coefficient) ||
                (polynomial[1] = terminal_coefficient)
        end

        # Append the current edge label to the child's already-reversed word.
        # This matches the output orientation of the original root-to-leaf DFS.
        for branch in node.branches
            iszero(branch.weight) && continue
            child_id = branch.child_id
            child_table = @inbounds tables[child_id]
            child_table === nothing &&
                error("child polynomial $child_id was released too early")
            isempty(child_table) && continue

            child_denominator = @inbounds denominators[child_id]
            branch_denominator =
                BigInt(denominator(branch.weight)) * child_denominator
            factor = BigInt(numerator(branch.weight)) *
                div(node_denominator, branch_denominator)
            iszero(factor) && continue

            for (child_word, child_coefficient) in child_table
                word_id = pseq_star_word_append!(
                    words, child_word, branch.label_id,
                )
                pseq_star_int_accumulate_product!(
                    polynomial, word_id, factor, child_coefficient,
                )
                term_updates += 1
            end
        end

        tables[node_id] = polynomial
        denominators[node_id] = node_denominator
        live_entries += length(polynomial)
        total_table_entries += length(polynomial)
        peak_live_entries = max(peak_live_entries, live_entries)
        max_denominator_bits = max(
            max_denominator_bits, ndigits(node_denominator; base=2),
        )
        processed_nodes += 1

        # Release a child immediately after the last incoming branch uses it.
        for branch in node.branches
            child_id = branch.child_id
            remaining_uses[child_id] -= 1
            remaining_uses[child_id] >= 0 ||
                error("negative polynomial reference count")
            if remaining_uses[child_id] == 0
                child_table = @inbounds tables[child_id]
                if child_table !== nothing
                    live_entries -= length(child_table)
                    tables[child_id] = nothing
                    released_tables += 1
                end
            end
        end
    end

    # Combine root polynomials with one final common denominator.
    output_denominator = BigInt(1)
    for i in eachindex(root_ids)
        root_id = root_ids[i]
        root_weight = root_weights[i]
        iszero(root_weight) && continue
        root_table = @inbounds tables[root_id]
        root_table === nothing &&
            error("root polynomial $root_id is unavailable")
        isempty(root_table) && continue
        root_denominator =
            BigInt(denominator(root_weight)) *
            (@inbounds denominators[root_id])
        output_denominator = lcm(output_denominator, root_denominator)
    end

    output_polynomial = Dict{Int,BigInt}()
    for i in eachindex(root_ids)
        root_id = root_ids[i]
        root_weight = root_weights[i]
        iszero(root_weight) && continue
        root_table = @inbounds tables[root_id]
        root_table === nothing &&
            error("root polynomial $root_id is unavailable")
        isempty(root_table) && continue

        root_denominator =
            BigInt(denominator(root_weight)) *
            (@inbounds denominators[root_id])
        factor = BigInt(numerator(root_weight)) *
            div(output_denominator, root_denominator)
        for (word_id, coefficient) in root_table
            pseq_star_int_accumulate_product!(
                output_polynomial, word_id, factor, coefficient,
            )
        end
    end

    result = Dict{Tuple,BigInt}()
    sizehint!(result, length(output_polynomial))
    for (word_id, coefficient_numerator) in output_polynomial
        remainder = rem(coefficient_numerator, output_denominator)
        iszero(remainder) ||
            error("linear weighted automaton produced a non-integral output coefficient")
        coefficient = div(coefficient_numerator, output_denominator)
        iszero(coefficient) && continue
        word = pseq_star_word_to_tuple(pool, words, word_id)
        result[word] = coefficient
    end

    stats = (
        dp_nodes_processed=processed_nodes,
        dp_term_updates=term_updates,
        dp_word_ids=length(words.parents) - 1,
        dp_peak_live_entries=peak_live_entries,
        dp_total_table_entries=total_table_entries,
        dp_tables_released=released_tables,
        dp_max_denominator_bits=max_denominator_bits,
        dp_output_denominator_bits=ndigits(output_denominator; base=2),
        dp_output_words=length(result),
    )
    return result, stats
end

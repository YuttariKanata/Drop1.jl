"""
    drop1_coefficient(index, term; coefficient_backend=:auto)
    drop1_coefficient_from_c(c, term; coefficient_backend=:auto)

Drop1 の形式的展開における、指定した 1 項の整数係数だけを計算する。
全展開の辞書は構築しない。戻り値は常に `BigInt`。

`term` は 2 以上の整数からなる非空の添字。`coefficient_backend` は
`:auto`（Int128 で計算し、overflow 時に BigInt で再計算）、
`:int128`、`:bigint` を指定できる。
"""
function pseq_target_coefficient(
    weights::Vector{T},
    term::Vector{T},
    ::Type{C},
) where {T<:Integer,C<:Integer}
    pool = PSeqPool{T}(; small_value_limit=Int(min(maximum(weights), 16)))
    root_id = pseq_intern_sequence!(pool, weights)
    kernel = PSeqKernel(T, C)
    workspace = PSeqTransitionWorkspace(C)
    state_weights = T[]

    current = Dict{Int,C}(root_id => one(C))
    following = Dict{Int,C}()

    for target_label in Iterators.reverse(term)
        empty!(following)

        for (state_id, state_coefficient) in current
            iszero(state_coefficient) && continue
            state_node = @inbounds pool.nodes[state_id]
            state_node.total < target_label && continue

            pseq_state_weights!(state_weights, pool, state_id)
            edges = pseq_transitions!(
                workspace,
                state_weights,
                state_node.total,
                pool,
                kernel;
                target_final_weight=target_label,
            )

            for (edge_key, edge_coefficient) in edges
                pseq_accumulate_product!(
                    following,
                    edge_key.child_id,
                    state_coefficient,
                    edge_coefficient,
                    1,
                )
            end
        end

        filter!(pair -> !iszero(pair.second), following)
        isempty(following) && return BigInt(0)
        current, following = following, current
    end

    coefficient = get(current, PSEQ_EMPTY_ID, zero(C))
    return pseq_output_coefficient(C, coefficient)
end

# Exact bottom-up minimization of the weighted acyclic reverse-trie.
#
# Each node denotes the residual series
#   P(q) = terminal(q) + sum_b scale(b) * x_label(b) * P(child(b)).
# Children are canonicalized first. Their scalar factors are pushed onto the
# incoming branches, then the GCD (with a fixed sign convention) is factored
# from the complete residual. Hash-consing the resulting signature merges
# nodes whose residual series are exactly proportional.
#
# No floating-point arithmetic or rational normalization is used.

struct PSeqSeriesSignature{C<:Integer}
    terminal::C
    branches::Vector{PSeqTrieBranch{C}}
    fingerprint::UInt
end

function pseq_series_signature(
    terminal::C,
    branches::Vector{PSeqTrieBranch{C}},
) where {C<:Integer}
    fingerprint = hash(length(branches), hash(terminal))
    for branch in branches
        fingerprint = hash(
            branch.child_id,
            hash(branch.scale, hash(branch.label_id, fingerprint)),
        )
    end
    return PSeqSeriesSignature{C}(terminal, branches, fingerprint)
end

Base.hash(signature::PSeqSeriesSignature, h::UInt) =
    hash(signature.fingerprint, h)

function Base.isequal(
    a::PSeqSeriesSignature{C},
    b::PSeqSeriesSignature{C},
) where {C}
    a.fingerprint == b.fingerprint || return false
    isequal(a.terminal, b.terminal) || return false
    length(a.branches) == length(b.branches) || return false
    @inbounds for i in eachindex(a.branches)
        x = a.branches[i]
        y = b.branches[i]
        (x.label_id == y.label_id &&
         isequal(x.scale, y.scale) &&
         x.child_id == y.child_id) || return false
    end
    return true
end

function pseq_trie_postorder(
    nodes::Vector{PSeqTrieNode{C}},
    root_id::Int,
) where {C<:Integer}
    1 <= root_id <= length(nodes) ||
        throw(BoundsError(nodes, root_id))

    colors = zeros(UInt8, length(nodes))
    order = Int[]
    node_stack = Int[root_id]
    next_branch = Int[1]
    colors[root_id] = 0x01

    while !isempty(node_stack)
        node_id = node_stack[end]
        branch_index = next_branch[end]
        branches = (@inbounds nodes[node_id]).branches

        if branch_index <= length(branches)
            next_branch[end] = branch_index + 1
            child_id = (@inbounds branches[branch_index]).child_id
            1 <= child_id <= length(nodes) ||
                throw(BoundsError(nodes, child_id))
            color = @inbounds colors[child_id]
            if color == 0x00
                colors[child_id] = 0x01
                push!(node_stack, child_id)
                push!(next_branch, 1)
            elseif color == 0x01
                error("cycle detected in reverse-trie DAG")
            end
        else
            colors[node_id] = 0x02
            push!(order, node_id)
            pop!(node_stack)
            pop!(next_branch)
        end
    end
    return order
end

function pseq_minimize_reverse_trie(
    nodes::Vector{PSeqTrieNode{C}},
    root_id::Int,
    root_scale::C,
) where {C<:Integer}
    order = pseq_trie_postorder(nodes, root_id)
    old_to_new = zeros(Int, length(nodes))
    factors = Vector{C}(undef, length(nodes))

    canonical_nodes = PSeqTrieNode{C}[]
    signatures = Dict{PSeqSeriesSignature{C},Int}()
    zero_signature = pseq_series_signature(zero(C), PSeqTrieBranch{C}[])
    zero_id = 0

    for old_id in order
        old_node = @inbounds nodes[old_id]
        adjusted = PSeqTrieBranch{C}[]
        sizehint!(adjusted, length(old_node.branches))
        divisor = pseq_coeff_abs(C, old_node.terminal)

        for branch in old_node.branches
            child_id = @inbounds old_to_new[branch.child_id]
            child_id != 0 || error("reverse-trie postorder invariant failed")
            zero_id != 0 && child_id == zero_id && continue

            child_factor = @inbounds factors[branch.child_id]
            weight = pseq_coeff_mul(C, branch.scale, child_factor)
            iszero(weight) && continue
            push!(adjusted, PSeqTrieBranch{C}(
                branch.label_id, weight, child_id,
            ))
            divisor = gcd(divisor, pseq_coeff_abs(C, weight))
        end

        sort!(adjusted; by=branch -> branch.label_id)
        first_nonzero = if !iszero(old_node.terminal)
            old_node.terminal
        elseif isempty(adjusted)
            zero(C)
        else
            first(adjusted).scale
        end

        if iszero(divisor)
            if zero_id == 0
                zero_id = length(canonical_nodes) + 1
                push!(canonical_nodes, PSeqTrieNode{C}(
                    zero(C), PSeqTrieBranch{C}[],
                ))
                signatures[zero_signature] = zero_id
            end
            old_to_new[old_id] = zero_id
            factors[old_id] = one(C)
            continue
        end

        scale = first_nonzero < zero(C) ?
            pseq_coeff_sub(C, zero(C), divisor) : divisor
        normalized_terminal = div(old_node.terminal, scale)
        normalized_branches = Vector{PSeqTrieBranch{C}}(undef, length(adjusted))
        @inbounds for i in eachindex(adjusted)
            branch = adjusted[i]
            normalized_branches[i] = PSeqTrieBranch{C}(
                branch.label_id, div(branch.scale, scale), branch.child_id,
            )
        end

        for i in 2:length(normalized_branches)
            normalized_branches[i - 1].label_id < normalized_branches[i].label_id ||
                error("reverse-trie node is not deterministic by label")
        end

        signature = pseq_series_signature(
            normalized_terminal, normalized_branches,
        )
        canonical_id = get(signatures, signature, 0)
        if canonical_id == 0
            canonical_id = length(canonical_nodes) + 1
            push!(canonical_nodes, PSeqTrieNode{C}(
                normalized_terminal, normalized_branches,
            ))
            signatures[signature] = canonical_id
        end

        old_to_new[old_id] = canonical_id
        factors[old_id] = scale
    end

    new_root_id = @inbounds old_to_new[root_id]
    root_factor = @inbounds factors[root_id]
    new_root_scale = pseq_coeff_mul(C, root_scale, root_factor)
    new_edge_count = 0
    for node in canonical_nodes
        new_edge_count += length(node.branches)
    end

    suffix_merges = length(order) - length(canonical_nodes)
    return canonical_nodes, new_root_id, new_root_scale,
           new_edge_count, suffix_merges
end

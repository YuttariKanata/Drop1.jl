# Phase-level benchmark for the weighted reverse-trie solver.
#
# Run in the Julia REPL:
#   include("drop1_persistent.jl")
#   include("benchmark_reverse_trie_phases.jl")
#   benchmark_reverse_trie_phases(; warmup=true)
#
# The :spa path measures direct NFA-to-CSR construction. The :dict path keeps
# the independent Dict graph builder and Dict determinizer as a reference.

if !isdefined(@__MODULE__, :drop1_persistent)
    include(joinpath(@__DIR__, "drop1_persistent.jl"))
end

function benchmark_reverse_trie_phases(;
    index=ntuple(i -> isodd(i) ? 1 : 3, 16),
    warmup::Bool=false,
    determinize_backend::Symbol=:spa,
    minimize_trie::Bool=true,
)
    if warmup
        drop1_persistent(
            index;
            solver_backend=:reverse_trie,
            coefficient_backend=:int128,
            determinize_backend,
            minimize_trie,
        )
    end

    weights = pseq_index_to_c(index)
    T = eltype(weights)
    pool = PSeqPool{T}(; small_value_limit=Int(min(maximum(weights), 16)))
    root_id = pseq_intern_sequence!(pool, weights)
    kernel = PSeqKernel(T, Int128)

    if determinize_backend === :spa
        GC.gc()
        nfa_run = @timed pseq_build_state_automaton_csr(root_id, pool, kernel)
        label_ids, offsets, automaton_edges, root_slot, terminal_slot,
        nfa_states, transition_edges = nfa_run.value
        nfa_retained_bytes = Base.summarysize(
            (label_ids, offsets, automaton_edges),
        )

        GC.gc()
        trie_run = @timed pseq_weighted_determinize_spa(
            label_ids, offsets, automaton_edges, root_slot, terminal_slot,
            Int128,
        )
    elseif determinize_backend === :dict
        GC.gc()
        nfa_run = @timed pseq_build_state_automaton(root_id, pool, kernel)
        graph, nfa_states, transition_edges = nfa_run.value
        nfa_retained_bytes = Base.summarysize(graph)

        GC.gc()
        trie_run = @timed pseq_weighted_determinize(
            graph, root_id, Int128; backend=:dict,
        )
    else
        throw(ArgumentError("determinize_backend must be :spa or :dict"))
    end

    nodes, root_trie_id, root_scale, trie_edges_before, max_width = trie_run.value

    if minimize_trie
        GC.gc()
        minimize_run = @timed pseq_minimize_reverse_trie(
            nodes, root_trie_id, root_scale,
        )
        nodes, root_trie_id, root_scale, trie_edges, suffix_merges = minimize_run.value
    else
        minimize_run = nothing
        trie_edges = trie_edges_before
        suffix_merges = 0
    end

    GC.gc()
    output_run = @timed pseq_materialize_reverse_trie(
        pool, nodes, root_trie_id, root_scale,
    )
    result = output_run.value

    minimize_stats = minimize_run === nothing ? nothing : (
        seconds=minimize_run.time,
        allocated_bytes=minimize_run.bytes,
        gc_seconds=minimize_run.gctime,
        retained_bytes=Base.summarysize(nodes),
    )

    return (
        input_index=Tuple(index),
        total_weight=sum(weights),
        nfa_states=nfa_states,
        nfa_edges=transition_edges,
        nfa_storage=determinize_backend === :spa ? :direct_csr : :dict_graph,
        determinize_backend=determinize_backend,
        trie_states_before_minimization=length(trie_run.value[1]),
        trie_states=length(nodes),
        trie_edges_before_minimization=trie_edges_before,
        trie_edges=trie_edges,
        suffix_series_merges=suffix_merges,
        max_subset_width=max_width,
        output_terms=length(result),
        nfa_build=(
            seconds=nfa_run.time,
            allocated_bytes=nfa_run.bytes,
            gc_seconds=nfa_run.gctime,
            retained_bytes=nfa_retained_bytes,
        ),
        determinize=(
            seconds=trie_run.time,
            allocated_bytes=trie_run.bytes,
            gc_seconds=trie_run.gctime,
            retained_bytes=Base.summarysize(trie_run.value[1]),
        ),
        minimize=minimize_stats,
        materialize=(
            seconds=output_run.time,
            allocated_bytes=output_run.bytes,
            gc_seconds=output_run.gctime,
            retained_bytes=Base.summarysize(result),
        ),
    )
end

println("Reverse-trie phase benchmark loaded.")
println("Run benchmark_reverse_trie_phases(; warmup=true) in a fresh REPL session.")

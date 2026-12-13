# Phase-level benchmark for the weighted reverse-trie solver.
#
# Run in the Julia REPL:
#   include("drop1_persistent.jl")
#   include("benchmark_reverse_trie_phases.jl")
#   benchmark_reverse_trie_phases()
#
# Set warmup=true in a fresh session to compile the complete path before timing.
# The default stress index is (1,3)^8 and produces 588,088 output terms.

if !isdefined(@__MODULE__, :drop1_persistent)
    include(joinpath(@__DIR__, "drop1_persistent.jl"))
end

function benchmark_reverse_trie_phases(;
    index=ntuple(i -> isodd(i) ? 1 : 3, 16),
    warmup::Bool=false,
)
    if warmup
        drop1_persistent(
            index;
            solver_backend=:reverse_trie,
            coefficient_backend=:int128,
        )
    end

    weights = pseq_index_to_c(index)
    T = eltype(weights)
    pool = PSeqPool{T}(; small_value_limit=Int(min(maximum(weights), 16)))
    root_id = pseq_intern_sequence!(pool, weights)
    kernel = PSeqKernel(T, Int128)

    GC.gc()
    graph_run = @timed pseq_build_state_automaton(root_id, pool, kernel)
    graph, graph_states, transition_edges = graph_run.value

    GC.gc()
    trie_run = @timed pseq_weighted_determinize(graph, root_id, Int128)
    nodes, root_trie_id, root_scale, trie_edges, max_width = trie_run.value

    GC.gc()
    output_run = @timed pseq_materialize_reverse_trie(
        pool, nodes, root_trie_id, root_scale,
    )
    result = output_run.value

    return (
        input_index=Tuple(index),
        total_weight=sum(weights),
        nfa_states=graph_states,
        nfa_edges=transition_edges,
        trie_states=length(nodes),
        trie_edges=trie_edges,
        max_subset_width=max_width,
        output_terms=length(result),
        graph=(
            seconds=graph_run.time,
            allocated_bytes=graph_run.bytes,
            allocations=graph_run.allocs,
            gc_seconds=graph_run.gctime,
            retained_bytes=Base.summarysize(graph),
        ),
        determinize=(
            seconds=trie_run.time,
            allocated_bytes=trie_run.bytes,
            allocations=trie_run.allocs,
            gc_seconds=trie_run.gctime,
            retained_bytes=Base.summarysize(nodes),
        ),
        materialize=(
            seconds=output_run.time,
            allocated_bytes=output_run.bytes,
            allocations=output_run.allocs,
            gc_seconds=output_run.gctime,
            retained_bytes=Base.summarysize(result),
        ),
    )
end

println("Reverse-trie phase benchmark loaded.")
println("Run benchmark_reverse_trie_phases(; warmup=true) in a fresh REPL session.")

using Test
using Random
using InPlace
using Drop1

# Private implementation bindings used only by the invariant tests.
using Drop1: PSEQ_EMPTY_ID,
    PSeqKernel, PSeqPool, PSeqTransitionLayer, PSeqTransitionWorkspace,
    PSeqTrieBranch, PSeqTrieNode, PSeqTrieWalkFrame,
    pseq_accumulate_borrowed!, pseq_accumulate_owned!,
    pseq_accumulate_product!, pseq_accumulate_signed!,
    pseq_append!, pseq_append_digit!, pseq_build_state_automaton,
    pseq_check_invariants, pseq_checked_mul_int128, pseq_gamma_binomial!,
    pseq_intern_sequence!, pseq_intern_value!, pseq_length,
    pseq_materialize_reverse_trie, pseq_materialize_tuple,
    pseq_materialize_vector, pseq_minimize_reverse_trie,
    pseq_normalize_weighted_state, pseq_state_weights, pseq_state_weights!,
    pseq_transition_layer_accumulate_borrowed!,
    pseq_transition_layer_accumulate_product!,
    pseq_transition_layer_accumulate_signed!, pseq_transition_layer_reset!,
    pseq_transition_slot, pseq_transitions, pseq_transitions!,
    pseq_validate_c, pseq_weighted_determinize_spa

if !isdefined(@__MODULE__, :Drop1Fast)
    include(joinpath(@__DIR__, "reference", "drop1_fast.jl"))
end

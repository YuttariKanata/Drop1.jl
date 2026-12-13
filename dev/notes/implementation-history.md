> Archived development notes from the pre-package layout. The root `README.md` is the authoritative user documentation. File paths and defaults below may describe the earlier include-based layout.

# Persistent Drop1 components

The repository-root `drop1_persistent.jl` is the public entry point. It includes
these files into `Main`; no module wrapper is introduced, matching the REPL
workflow used by the project.

- `sequence_pool.jl`: hash-consed persistent sequences, value interning,
  materialization, input validation, and index-to-c conversion.
- `coefficients.jl`: an `Int64`-keyed binomial cache, transition key types,
  and coefficient accumulation helpers for both `Int128` and `BigInt`.

Input entries supplied as `BigInt` are normalized to `Int` whenever the total
weight fits. This avoids unnecessarily specializing the entire solver on
`BigInt`. Only genuinely out-of-range total weights use BigInt state values.
Binomial arguments fitting Int64 use the native-key cache; larger arguments
are evaluated exactly without inserting mutable BigInt keys into a Dict. Cache
values use the selected coefficient type.

- `transitions.jl`: generation and aggregation of one-step Drop1 transitions.
  The four dynamic-programming layers use stamped sparse accumulators indexed
  directly by persistent sequence ID and boundary bit. Each layer stores only
  touched slots for iteration; generation stamps avoid clearing its value
  buffer between steps. The transition workspace is reused across all NFA
  states, and coefficient updates preserve checked Int128 arithmetic and
  BigInt ownership semantics.
- `solver.jl`: the reference explicit-stack solver that materializes a sparse polynomial for each state.
- `reverse_trie.jl`: the weighted reverse-trie solver, direct reachable-NFA-to-CSR builder, and reference nested-Dict graph builder.
- `determinize_spa.jl`: Gustavson-style dense/sparse weighted subset construction over CSR arrays; it also retains graph-to-CSR conversion for reference use.
- `series_minimize.jl`: exact bottom-up suffix-series minimization by pushing child factors to incoming edges, GCD normalization, and structural hash-consing.
- `api.jl`: public entry points and optional statistics.
- `self_test.jl`: small internal invariant and known-value checks.

Run the public API with `include("drop1_persistent.jl")`, then
`drop1_persistent(index)` or `drop1_persistent_from_c(c)`.
Run the independent correctness suite with `include("test_drop1_persistent.jl")`.

## VS Code profiling

The repository-root `profile_drop1.jl` provides helpers for the VS Code Julia
extension's built-in CPU and allocation flame-graph viewers. Load it in the
integrated Julia REPL:

```julia
include("profile_drop1.jl")
prof()                       # CPU profile of the baseline index
alloc_prof()                 # allocation profile of the baseline index
prof_c(c=(13, 13))            # CPU profile from c directly
prof_stress(warmup=false)     # CPU profile of index (1,3)^8
alloc_prof_stress(warmup=false)
```

The stress case is expensive, so its helpers default to `warmup=false`.
In a fresh Julia session, use `prepare_prof!(; index=drop1_profile_stress_index())`
once before `prof_stress(warmup=false)` to separate compilation from runtime.
For a smaller input, `prof()` and `alloc_prof()` warm up automatically.

Run these helpers in the integrated VS Code Julia REPL. The `@profview` and
`@profview_allocs` macros are supplied by the VS Code Julia extension; they
are not standalone Julia or PProf macros.

## Coefficient arithmetic

The public API defaults to an Int128 coefficient engine. All intermediate
transition, memo, and output-accumulation dictionaries store Int128 values, so
the common path avoids BigInt allocation and GMP operations.

If a binomial coefficient, product, or accumulated coefficient exceeds the
Int128 range, the attempt raises OverflowError internally and the public API
restarts the computation with BigInt. This keeps the result exact without
imposing a coefficient-size limit. The returned public result remains
Dict{Tuple,BigInt} in either mode.

For diagnosis and benchmarking, the backend can be selected explicitly:

```julia
drop1_persistent(index; coefficient_backend=:int128)
drop1_persistent(index; coefficient_backend=:bigint)
drop1_persistent(index; with_stats=true) # reports the selected backend
```

The explicit Int128 mode throws on overflow; the default :auto mode performs
the exact BigInt retry.

## Int128 checked multiplication

The Int128 coefficient path uses `pseq_checked_mul_int128` instead of
`Base.Checked.checked_mul` for multiplication-heavy kernels. It computes the
exact 256-bit product from four 64x64-to-128 partial products, then checks the
upper limbs and the signed Int128 boundary before returning the low 128-bit
two's-complement result. It handles `typemin(Int128)` without taking its
signed absolute value. Overflow still raises `OverflowError`, so the public
`:auto` backend can retry the entire calculation with BigInt.

The implementation is covered by boundary cross-products, deterministic
random full-width pairs checked against BigInt, and random successful products
above 64-bit magnitude. It deliberately does not replace checked addition or
subtraction.

Compare the new helper with Julia's generic checked multiplication on
wide operands using the standalone microbenchmark:

```julia
include("drop1_persistent.jl")
include("benchmark_int128_mul.jl")
benchmark_int128_mul()
```

The benchmark first verifies identical checksums, then reports the median time
for 50,000 multiplications of approximately 96-bit by 31-bit signed operands.
It is a focused arithmetic microbenchmark; the phase benchmark remains the
authoritative measure of end-to-end Drop1 performance.

## Solver backends

The dictionary solver remains the default reference implementation:

```julia
drop1_persistent(index; solver_backend=:dict)
```

The experimental weighted reverse-trie solver is selectable independently:

```julia
drop1_persistent(index; solver_backend=:reverse_trie)
result, stats = drop1_persistent(index;
    solver_backend=:reverse_trie,
    with_stats=true,
)
```

The reverse-trie backend interprets each transition as a weighted automaton
edge labelled by the final index entry. It performs weighted subset
construction: for every reversed output prefix, it aggregates the coefficient
vector over all automaton states reached by that prefix. Coefficient vectors
are normalized by their common signed gcd and hash-consed, so proportional
continuation states share one trie-DAG node. The final dictionary is generated
by walking the resulting DAG.

This avoids constructing and merging a full sparse polynomial for every
intermediate solver state. It does not avoid the unavoidable cost of producing
the requested final terms, and weighted subset construction can itself create
many states. Therefore `:dict` is still the default until stress benchmarks
establish which backend is better for each workload.

The reverse-trie statistics report the number of transition edges, trie-DAG
states and edges, and the maximum number of automaton states in a weighted
subset vector. The same `coefficient_backend=:auto|:int128|:bigint` options
apply to both solvers.

## Transition-layer sparse accumulators

NFA construction reuses one `PSeqTransitionWorkspace` across all reachable
states. Its four DP layers are stamped sparse accumulators rather than
`Dict{PSeqStateKey,C}` tables. A state key `(sequence_id, boundary_bit)` is
encoded as a direct integer slot. Each layer keeps a value array, generation
stamps, and a touched-slot list; it visits only touched slots and does not
clear the entire value array between steps. Arrays grow geometrically as new
persistent sequence IDs are interned.

The NFA builder also reuses one weight-vector buffer while reconstructing
persistent sequences, avoiding one temporary vector allocation per NFA state.
The production `:spa` path now writes each discovered NFA transition directly
to CSR edge arrays, rather than first allocating a `Dict{Int,Vector{...}}` and
then converting that graph. A compact state-slot map is maintained during the
reachability traversal; label IDs are compressed to dense slots once, after
all reachable transitions have been collected. The `:dict` path retains the
independent nested-Dict graph builder as a correctness reference. These
changes preserve the exact Int128 checked-arithmetic path and the BigInt
copy/ownership rules.

## Weighted subset construction backends

The reverse-trie solver now supports two determinization implementations:

```julia
drop1_persistent(index; solver_backend=:reverse_trie,
    determinize_backend=:spa, minimize_trie=true)
drop1_persistent(index; solver_backend=:reverse_trie,
    determinize_backend=:dict, minimize_trie=false)
```

`:dict` preserves the original nested-Dict grouping implementation and graph
builder as a reference. `:spa` constructs the reachable NFA directly in CSR
arrays, avoiding the intermediate per-state adjacency vectors, and then
groups transitions with a Gustavson-style sparse accumulator.
When `number_of_labels * number_of_states` is below a fixed memory budget, the
accumulator is a flat dense value array plus generation stamps and active lists.
For larger products it falls back to reusable per-label dictionaries. The
fallback avoids a quadratic dense allocation and does not impose an input
representation limit.

The public option `max_dense_slots` is currently an internal determinizer
setting; the default is 8,000,000 accumulator cells. Backend diagnostics are
available through `with_stats=true`, including `determinize_storage`,
`determinize_accumulator_slots`, and CSR state/edge counts.

## Exact suffix-series minimization

After determinization, `minimize_trie=true` performs a bottom-up canonicalization
of the acyclic weighted trie. For a node with residual series

`P(q) = terminal(q) + sum_b scale(b) * x_label(b) * P(child(b))`,

the children's canonical scalar factors are absorbed into incoming branch
weights. The GCD of the terminal coefficient and all adjusted branch weights
is factored out, using a fixed sign convention. The normalized terminal and
ordered branch list form a structural signature. Equal signatures are
hash-consed.

This is exact over integers: no floating-point or rational arithmetic is used.
The GCD is the content of the residual series because deterministic outgoing
labels have disjoint first-symbol support and each child residual is primitive.
The option `minimize_trie=false` disables this pass for direct comparisons.
Statistics report pre/post state and edge counts plus `suffix_series_merges`.

The minimizer uses checked coefficient multiplication. With
`coefficient_backend=:auto`, an Int128 overflow discards the partial run and
recomputes the entire calculation using BigInt, as in the other solver stages.

## Reproducing the large reverse-trie result

The stress index `(1,3)^8` has 588,088 output terms. On the reference Julia 1.13.5 session, the dictionary backend took 213.20 s and allocated 10.078 GiB; the weighted reverse-trie backend took 5.10 s and allocated 2.829 GiB. A full `Dict` equality check confirmed that all 588,088 coefficients agreed. The complete phase breakdown and run-specific structural counts are recorded in the repository-root `records.md`.

### Phase-level profiling

Load and run the phase benchmark in the Julia REPL:

```julia
include("drop1_persistent.jl")
include("benchmark_reverse_trie_phases.jl")
benchmark_reverse_trie_phases(; warmup=true)
```

`warmup=true` runs the complete reverse-trie path once before measuring each phase. Use `warmup=false` only after the relevant methods have already been compiled in the current session. The helper reports NFA construction, weighted determinization, and output materialization separately, including elapsed time, allocations, GC time, and `Base.summarysize` of each retained structure. For `determinize_backend=:spa`,
it measures direct CSR generation; for `:dict`, it measures the reference
nested-Dict graph builder. It uses the explicit `:int128` coefficient backend
and is intended for inputs whose intermediate coefficients fit in Int128.

### Test runtime and local reference cache

The regular stress tests explicitly use the `:reverse_trie` backend so they
exercise the production fast path rather than the deliberately slow Dict
reference solver. The very deep 128-entry representation-limit regression is
kept separate in `test_deep_representation.jl` because its first-run JIT
compilation is expensive on some Julia sessions. Run it when changing input
normalization, sequence representation, or solver-depth handling:

```julia
include("test_deep_representation.jl")
```

The full `(1,3)^8` equivalence test still compares all 588,088 coefficients
against the independent Dict solver, but it saves that exact reference result
under the repository-root `.test_cache/` directory using Julia Serialization.
That directory is ignored by Git. The first run for a Julia patch version
computes the Dict reference (several minutes); subsequent runs deserialize
the cached result and only recompute the reverse-trie candidate. The cache
filename includes the Julia major, minor, and patch version, and the stored
metadata is validated before reuse. Delete `.test_cache/` to force a fresh
reference calculation.

### Full large-input equivalence test

The following test deliberately runs the slow dictionary reference and compares every term:

```julia
include("test_reverse_trie_full_equivalence.jl")
```

This is separate from the regular test suite because the dictionary reference takes several minutes on the 588,088-term stress input. It checks the output term count, the known all-twos coefficient, and exact equality of the complete dictionaries.

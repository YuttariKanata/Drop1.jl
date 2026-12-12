# Persistent Drop1 components

The repository-root `drop1_persistent.jl` is the public entry point. It includes
these files into `Main`; no module wrapper is introduced, matching the REPL
workflow used by the project.

- `sequence_pool.jl`: hash-consed persistent sequences, value interning,
  materialization, input validation, and index-to-c conversion.
- `coefficients.jl`: on-demand binomial cache, transition key types, and
  BigInt accumulation helpers with explicit ownership contracts.
- `transitions.jl`: generation and aggregation of one-step Drop1 transitions.
- `solver.jl`: explicit-stack memoized evaluation (no recursive Julia calls).
- `api.jl`: public entry points and optional statistics.
- `self_test.jl`: small internal invariant and known-value checks.

Run the public API with `include("drop1_persistent.jl")`, then
`drop1_persistent(index)` or `drop1_persistent_from_c(c)`.
Run the independent correctness suite with `include("test_drop1_persistent.jl")`.

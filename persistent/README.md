# Persistent Drop1 components

The repository-root `drop1_persistent.jl` is the public entry point. It includes
these files into `Main`; no module wrapper is introduced, matching the REPL
workflow used by the project.

- `sequence_pool.jl`: hash-consed persistent sequences, value interning,
  materialization, input validation, and index-to-c conversion.
- `coefficients.jl`: an `Int64`-keyed binomial cache (with exact `BigInt`
  coefficient values), transition key types, and BigInt accumulation helpers
  with explicit ownership contracts.

Input entries supplied as `BigInt` are normalized to `Int` whenever the total
weight fits. This avoids unnecessarily specializing the entire solver on
`BigInt`. Only genuinely out-of-range total weights use BigInt state values.
Binomial arguments fitting Int64 use the native-key cache; larger arguments
are evaluated exactly without inserting mutable BigInt keys into a Dict.
- `transitions.jl`: generation and aggregation of one-step Drop1 transitions.
- `solver.jl`: explicit-stack memoized evaluation (no recursive Julia calls).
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

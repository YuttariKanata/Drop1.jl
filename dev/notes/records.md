# Drop1 benchmark records

Each `include("benchmark.jl")` appends a new benchmark report below.

## Benchmark: 2026-12-11 06:46:46

- Drop1 version: `1`
- Julia: `1.13.5`
- CPU: `znver3`
- Threads: `1`
- BenchmarkTools samples: `3`; evaluations per sample: `1`

### All admissible indexes, weight 12

- Number of indexes: **935**
- Minimum / median / maximum: 0.609408 s / 0.610914 s / 0.613503 s
- Median allocated memory: 299.27 MiB
- Median allocations: 8136899
- Median GC time: 0.096404 s (15.78%)

### Fixed baseline index

```julia
(3, 1, 4, 1, 1, 1, 1, 5, 1, 1, 3)
```

- Minimum / median / maximum: 1.511161 s / 1.654277 s / 1.741877 s
- Median allocated memory: 486.29 MiB
- Median allocations: 14744632
- Median GC time: 0.210280 s (12.71%)

## Benchmark: 2026-12-11 20:08:01

- Drop1 version: `2`
- Julia: `1.13.5`
- CPU: `znver3`
- Threads: `1`
- BenchmarkTools samples: `3`; evaluations per sample: `1`

### All admissible indexes, weight 12

- Number of indexes: **935**
- Minimum / median / maximum: 0.498832 s / 0.573740 s / 0.579044 s
- Median allocated memory: 261.22 MiB
- Median allocations: 7438025
- Median GC time: 0.099326 s (17.31%)

### Fixed baseline index

```julia
(3, 1, 4, 1, 1, 1, 1, 5, 1, 1, 3)
```

- Minimum / median / maximum: 0.985760 s / 0.989332 s / 1.080267 s
- Median allocated memory: 277.96 MiB
- Median allocations: 7246905
- Median GC time: 0.074060 s (7.49%)

## Benchmark: 2026-12-12 00:55:24

- Drop1 version: `3`
- Julia: `1.13.5`
- CPU: `znver3`
- Threads: `1`
- BenchmarkTools samples: `3`; evaluations per sample: `1`

### All admissible indexes, weight 12

- Number of indexes: **935**
- Minimum / median / maximum: 0.522586 s / 0.523377 s / 0.546717 s
- Median allocated memory: 281.42 MiB
- Median allocations: 7362085
- Median GC time: 0.072762 s (13.90%)

### Fixed baseline index

```julia
(3, 1, 4, 1, 1, 1, 1, 5, 1, 1, 3)
```

- Minimum / median / maximum: 0.925322 s / 0.956562 s / 1.028409 s
- Median allocated memory: 287.04 MiB
- Median allocations: 7154525
- Median GC time: 0.078514 s (8.21%)

## Reverse-trie full equivalence and phase profile: 2026-12-13

### Full coefficient comparison

- Julia: `1.13.5`
- Input index: `(1, 3)^8`
- Converted input: `c = (2, 2, ..., 2)` (16 entries; total weight 32)
- Coefficient backend: `:int128`
- Output terms: **588,088**

| Solver | Elapsed time | Allocated memory | Allocations | GC time |
|---|---:|---:|---:|---:|
| `:dict` | 213.202281 s | 10.078 GiB | 12.75 M | 0.38% |
| `:reverse_trie` (first run) | 5.097820 s | 2.829 GiB | 11.16 M | 28.50% |
| `:reverse_trie` (repeat) | 5.435758 s | 2.829 GiB | 11.15 M | 33.06% |

The first reverse-trie run was approximately **41.82x faster** than the dictionary solver. The repeated run was approximately **39.22x faster**. The first run reduced allocated bytes by approximately **71.9%**.

The full dictionaries were compared with `reference == candidate`; **all 588,088 coefficients agreed**. The all-twos coefficient was also checked as `19_391_512_145`.

The timing numbers are manual single-run `@time` measurements, not BenchmarkTools statistics. The first-run timing includes the reported 1.77% compilation component; the dictionary run reports 3.40%.

### Phase-level profile

Each phase was timed separately after `GC.gc()` using `@time`.

| Phase | Time | Allocated memory | Allocations | GC time | Retained structure size |
|---|---:|---:|---:|---:|---:|
| NFA construction (`pseq_build_state_automaton`) | 2.265537 s | 1.763 GiB | 646.98 k | 42.47% | 60,831,528 B |
| Weighted determinization | 1.724988 s | 734.920 MiB | 4.39 M | 12.99% | 27,638,200 B |
| Output materialization | 0.706723 s | 362.356 MiB | 6.11 M | 15.94% | 76,185,568 B |

Structural counts:

- Reachable NFA states: **8,651**
- Weighted NFA edges: **1,881,062**
- Reverse-trie DAG states: **111,086**
- Reverse-trie DAG edges: **364,830**
- Maximum subset-vector width: **818**
- Materialized output terms: **588,088**

`Base.summarysize` values above describe each reported structure individually. They are not process peak-RSS measurements and do not include the other live objects.

### Immediate optimization implication

NFA construction is the first target: it accounts for about 48% of the sum of the three measured phase times and about 62% of their allocated bytes. Determinization is the second target, while materialization is the smallest of these three phase costs.

The high allocation and GC share during NFA construction suggest investigating reusable transition workspaces and a compact adjacency representation before changing the mathematics. The many per-subset dictionaries in weighted determinization remain a separate target for reusable grouping buffers or a sparse accumulator.

Reproduction scripts:

- `benchmark_reverse_trie_phases.jl`: phase-level timing and retained-size report.
- `test_reverse_trie_full_equivalence.jl`: intentionally long-running full comparison of every output coefficient.

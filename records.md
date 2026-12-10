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

## Benchmark: 2026-12-11 07:12:50

- Drop1 version: `2`
- Julia: `1.13.5`
- CPU: `znver3`
- Threads: `1`
- BenchmarkTools samples: `3`; evaluations per sample: `1`

### All admissible indexes, weight 12

- Number of indexes: **935**
- Minimum / median / maximum: 0.541385 s / 0.546814 s / 0.550924 s
- Median allocated memory: 267.32 MiB
- Median allocations: 7720940
- Median GC time: 0.092790 s (16.97%)

### Fixed baseline index

```julia
(3, 1, 4, 1, 1, 1, 1, 5, 1, 1, 3)
```

- Minimum / median / maximum: 1.508935 s / 1.526049 s / 1.690900 s
- Median allocated memory: 444.28 MiB
- Median allocations: 14141513
- Median GC time: 0.185655 s (12.17%)


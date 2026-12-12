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

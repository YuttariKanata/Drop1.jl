using Drop1
using BenchmarkTools

index = ntuple(i -> isodd(i) ? 1 : 3, 18)
target = ntuple(_ -> 2, 18)
expected = big(-2404879675441)

@assert drop1_coefficient(index, target) == expected

println("Drop1 single-coefficient benchmark")
println("index = (1, 3)^9, target = (2)^18")
println("coefficient = ", expected)
display(@benchmark drop1_coefficient($index, $target) samples=1000 evals=1)

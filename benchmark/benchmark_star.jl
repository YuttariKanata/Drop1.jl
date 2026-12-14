using BenchmarkTools
using Drop1

function benchmark_star_case(label, index; samples::Int=20)
    fused = drop1_star(index)
    reference = drop1_star_reference(index)
    fused == reference ||
        error("fused/reference mismatch for $label: $index")

    ordinary_trial = @benchmark drop1($index) samples=$samples evals=1
    fused_trial = @benchmark drop1_star($index) samples=$samples evals=1
    reference_trial = @benchmark drop1_star_reference($index) samples=$samples evals=1

    ordinary_time = minimum(ordinary_trial).time / 1.0e6
    fused_time = minimum(fused_trial).time / 1.0e6
    reference_time = minimum(reference_trial).time / 1.0e6

    println(
        rpad(label, 18),
        lpad(string(length(index)), 7),
        lpad(string(length(fused)), 10),
        lpad(string(round(ordinary_time; digits=3)), 13),
        lpad(string(round(fused_time; digits=3)), 13),
        lpad(string(round(reference_time; digits=3)), 14),
        lpad(string(round(fused_time / ordinary_time; digits=2)), 12),
    )
    return (
        ordinary=ordinary_trial,
        fused=fused_trial,
        reference=reference_trial,
    )
end

function benchmark_star(; samples::Int=20)
    cases = (
        ("depth-3", (3, 1, 2)),
        ("depth-5", (2, 1, 2, 1, 2)),
        ("depth-7", (2, 1, 3, 1, 2, 1, 2)),
    )

    println(
        rpad("case", 18),
        lpad("depth", 7),
        lpad("terms", 10),
        lpad("ordinary best", 13),
        lpad("star best", 13),
        lpad("ref best", 14),
        lpad("star/ordinary", 12),
    )
    println("-"^97)

    results = map(cases) do item
        label, index = item
        benchmark_star_case(label, index; samples)
    end
    return results
end

benchmark_star()

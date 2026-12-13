using Test
using Serialization

if !isdefined(@__MODULE__, :drop1_persistent)
    include(joinpath(@__DIR__, "drop1_persistent.jl"))
end

function pseq_full_equivalence_cache_path()
    version = VERSION
    filename = "reverse_trie_full_equivalence_julia_$(version.major).$(version.minor).$(version.patch).jls"
    return joinpath(@__DIR__, ".test_cache", filename)
end

function pseq_load_or_build_full_reference(index)
    cache_path = pseq_full_equivalence_cache_path()

    if isfile(cache_path)
        cached = try
            open(deserialize, cache_path)
        catch err
            @warn "Could not read full-equivalence cache; rebuilding it." exception=(err, catch_backtrace())
            nothing
        end

        if cached isa NamedTuple &&
           hasproperty(cached, :schema) &&
           cached.schema == 1 &&
           cached.julia_version == string(VERSION) &&
           cached.index == index &&
           cached.solver_backend === :dict &&
           cached.coefficient_backend === :int128 &&
           cached.result isa Dict{Tuple,BigInt}
            println("Loaded cached Dict reference: ", cache_path)
            return cached.result
        end
    end

    println("Building the Dict reference once; this first run is intentionally slow.")
    reference = drop1_persistent(
        index;
        solver_backend=:dict,
        coefficient_backend=:int128,
    )
    length(reference) == 588_088 ||
        error("unexpected Dict reference term count: $(length(reference))")

    mkpath(dirname(cache_path))
    temporary_path = cache_path * ".tmp"
    open(temporary_path, "w") do io
        serialize(io, (
            schema=1,
            julia_version=string(VERSION),
            index=index,
            solver_backend=:dict,
            coefficient_backend=:int128,
            result=reference,
        ))
    end
    mv(temporary_path, cache_path; force=true)
    println("Saved Dict reference cache: ", cache_path)
    return reference
end

# The independent Dict reference is computed only the first time for this
# Julia patch version. Subsequent runs load the exact 588,088-term result from
# the ignored local cache and rerun only the reverse-trie implementation.
@testset "Full reverse-trie equivalence: (1,3)^8" begin
    index = ntuple(i -> isodd(i) ? 1 : 3, 16)
    all_twos = ntuple(_ -> 2, 16)

    reference = pseq_load_or_build_full_reference(index)
    @test length(reference) == 588_088

    GC.gc()
    candidate = drop1_persistent(
        index;
        solver_backend=:reverse_trie,
        coefficient_backend=:int128,
    )

    @test length(candidate) == 588_088
    @test candidate[all_twos] == big(19_391_512_145)
    @test reference == candidate

    println("All 588,088 coefficients agree.")
end

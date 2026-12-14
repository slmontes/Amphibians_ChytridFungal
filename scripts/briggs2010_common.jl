# Shared by scripts/briggs2010_fig3.jl and scripts/briggs2010_fig4.jl: the settings of the
# paper's figures by name, and their composites, composed once in a separate Julia process
# (scripts/briggs2010_compose.jl) and cached in scripts/cache/. Composing a large net
# leaves gigabytes of memory behind in the process that did it, so the simulations load
# only the compiled arrays (`briggs_compiled`) in a fresh process.
using Briggs2010, Serialization

const CACHE = joinpath(@__DIR__, "cache")
"""The setting at which each composite the figures use is composed. Other settings of the
same structure are reached with `briggs_at`, which evaluates the net's rates at their
parameters: one composite serves all of Fig. 4, whose panels differ only in parameters."""
briggs_named(name) = Dict(
    "unstructured" => () -> briggs_unstructured(; f = 0.15, γ = 1e-6),
    "external" => () -> briggs_unstructured(; f = 0.1, γ = 1e-4, εZ = 1000.0),
    "tadpole" => () -> briggs_tadpole(; f = 0.05, γ_adult = 1e-6),
    "fig4" => () -> briggs_fullstage(; γ_adult = 1e-6),
)[name]()

"""The composite `name`, from the cache (composed first, in its own process, if missing)."""
function load_net(name)
    path = joinpath(CACHE, "$name.jls")
    if !isfile(path)
        run(`$(Base.julia_cmd()) --project=$(dirname(@__DIR__)) $(joinpath(@__DIR__, "briggs2010_compose.jl")) $name`)
    end
    return BriggsNet(deserialize(path))
end

# Compose one of the Briggs et al. (2010) composites named in briggs2010_common.jl and
# cache its compiled form in scripts/cache/<name>.jls. Called by `load_net` when the
# cache is missing; to recompose, delete the file.
#   julia --project scripts/briggs2010_compose.jl fig4
include(joinpath(@__DIR__, "briggs2010_common.jl"))
using Printf

name = only(ARGS)
t = @elapsed bn = BriggsNet(briggs_named(name))
mkpath(CACHE)
serialize(joinpath(CACHE, "$name.jls"), briggs_compiled(bn))
@printf("composed %s: %d species, %d transitions, %.0f s\n", name, length(bn.sm.cn.species),
        length(bn.sm.cn.transitions), t)

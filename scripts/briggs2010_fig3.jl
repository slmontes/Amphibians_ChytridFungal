# Briggs et al. (2010) Fig. 3 with the composed per-frog nets: the probability that frogs
# and Bd persist for 10 years over a grid of reinfection fraction f and encounter rate γ
# (panels A, C, E), and the loads on individual frogs through one summer at the starred
# parameters (B, D, F). Writes CSV files that vignettes/briggs2010 reads.
# Run from the recipe folder, one thread per parallel run:
#   julia -t 5 --project scripts/briggs2010_fig3.jl unstructured   # A, B   (~2 min)
#   julia -t 5 --project scripts/briggs2010_fig3.jl external       # C, D   (~5 min)
#   julia -t 5 --project scripts/briggs2010_fig3.jl tadpole-check  # E at 10 points, 3 runs, and F (~1 h)
# A full map of E (64 points, 10 runs each) would take most of a day on a laptop, so E is
# checked at points chosen inside, above and below the region where the paper shows
# persistence. Each variant's grid is one composite evaluated at each point's parameters
# (`briggs_at`).
include(joinpath(@__DIR__, "briggs2010_common.jl"))
using Printf

const OUT = joinpath(@__DIR__, "..", "vignettes", "briggs2010")
const YEARS, S0 = 10, 10      # S0: sporangia on the one infected frog (the paper gives none)
variant = isempty(ARGS) ? "unstructured" : ARGS[1]
mkpath(OUT)

# grids and runs per point (the paper used 100 runs on a finer grid)
if variant in ("unstructured", "external")
    fs, γs, RUNS = 0.0:0.1:1.0, 10.0 .^ (-7:0.5:-2), 40
    εZ = variant == "external" ? 1000.0 : 0.0
    setting(f, γ) = briggs_unstructured(; f, γ, εZ)
    star = variant == "external" ? (0.1, 1e-4) : (0.15, 1e-6)
    panel = variant == "external" ? ("C", "D") : ("A", "B")
elseif variant == "tadpole-check"
    RUNS = 3
    setting(f, γ) = briggs_tadpole(; f, γ_adult = γ)
    star = (0.05, 1e-6)
    panel = ("E", "F")
else
    error("unknown variant $variant: unstructured, external or tadpole-check")
end

bn = load_net(startswith(variant, "tadpole") ? "tadpole" : variant)   # composed at `star`
@printf("%s: %d species, %d transitions\n", variant, length(bn.sm.cn.species), length(bn.sm.cn.transitions))
focal = startswith(variant, "tadpole") ? :adult : :frog
Xf, Sf = briggs_stage_indices(bn, focal)

# the start of a run: frogs at their ceiling, one infected; with tadpoles, after a
# 4-year Bd-free burn-in from 100 adults, so that the tadpole stage is filled
function start(seed)
    if startswith(variant, "tadpole")
        r = simulate_briggs(bn, briggs_state(bn; counts = Dict(:adult => 100)); years = 4,
                            seed = 10_000 + seed, stop = false)
        u = copy(r.u)
        u[Sf[findfirst(>(0), u[Xf])]] = S0
        return u
    end
    return briggs_state(bn; counts = Dict(:frog => 100), infected = :frog, S0)
end

# panels A, C, E: outcome of every run at every grid point, in parallel. The check of E
# runs only points chosen inside, above and below the region where the paper's Fig. 3E
# shows frogs and Bd persisting (regions read by eye from that figure)
CHECK = variant == "tadpole-check" ? [
    (0.05, 1e-6, "persist"),  (0.0, 1e-4, "persist"),     (0.05, 1e-3, "persist"),
    (0.3, 1e-7, "persist"),   (0.5, 1e-8, "persist"),     (0.8, 1e-9, "persist"),
    (0.05, 1e-2, "extinct"),  (0.5, 1e-5, "extinct"),     (0.8, 1e-5, "extinct"),
    (0.0, 1e-8, "Bd lost")] : nothing
points = CHECK === nothing ? [(f, γ) for γ in γs for f in fs] : [(f, γ) for (f, γ, _) in CHECK]
jobs = [(i, r) for i in eachindex(points) for r in 1:RUNS]
outcome = Vector{Tuple{Bool,Bool}}(undef, length(jobs))
nets = [briggs_at(bn, setting(p...)) for p in points]      # the composite at each point
done = Threads.Atomic{Int}(0)
t0 = time()
Threads.@threads :greedy for n in eachindex(jobs)
    i, r = jobs[n]
    res = simulate_briggs(nets[i], start(r); years = YEARS, seed = r)
    outcome[n] = briggs_status(bn, res.years[end])   # (frogs alive, Bd present) at the last summer's end
    k = Threads.atomic_add!(done, 1) + 1
    (k % 50 == 0 || CHECK !== nothing) && (@printf("%d/%d runs, %.0f s\n", k, length(jobs), time() - t0); flush(stdout))
end
name = CHECK === nothing ? "fig3$(lowercase(panel[1])).csv" : "fig3e_check.csv"
open(joinpath(OUT, name), "w") do io
    println(io, "# scripts/briggs2010_fig3.jl $variant: $RUNS runs per point, $YEARS years, one frog infected with $S0 sporangia")
    println(io, "f,gamma,", CHECK === nothing ? "" : "paper,", "runs,both,frogs_only,bd_only,neither")
    for (i, (f, γ)) in enumerate(points)
        o = [outcome[n] for n in eachindex(jobs) if jobs[n][1] == i]
        @printf(io, "%g,%g,%s%d,%d,%d,%d,%d\n", f, γ, CHECK === nothing ? "" : CHECK[i][3] * ",", RUNS,
                count(==((true, true)), o), count(==((true, false)), o), count(==((false, true)), o),
                count(==((false, false)), o))
    end
end

# panels B, D, F: daily loads on each frog of the focal stage through the summer of year 5
# of a run at the starred parameters that is still going then
for seed in 1:50
    res = simulate_briggs(bn, start(seed); years = 5, seed, daily = [5])
    haskey(res.summers, 5) || continue
    sm = res.summers[5]
    open(joinpath(OUT, "fig3$(lowercase(panel[2])).csv"), "w") do io
        println(io, "# scripts/briggs2010_fig3.jl $variant: summer of year 5, seed $seed, f = $(star[1]), gamma = $(star[2]); frogs of stage $focal alive that day")
        println(io, "day,frog,S")
        for (t, u) in zip(sm.t, sm.u), j in eachindex(Xf)
            u[Xf[j]] > 0 && @printf(io, "%g,%d,%g\n", t, j, u[Sf[j]])
        end
    end
    @printf("panel %s: seed %d\n", panel[2], seed)
    break
end
@printf("done in %.0f s\n", time() - t0)

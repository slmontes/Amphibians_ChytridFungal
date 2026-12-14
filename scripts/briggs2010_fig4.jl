# Briggs et al. (2010) Fig. 4 with the composed per-frog net of the full R. muscosa/R.
# sierrae stage structure: 19 Bd-free years, then Bd invades at the start of year 20 (one
# adult with 10 sporangia; the paper does not say how it is introduced), and the run goes
# on to year 51 (A), 50 (B) or 40 (C). Writes CSV files that vignettes/briggs2010 reads.
# Run from the recipe folder:  julia -t 5 --project scripts/briggs2010_fig4.jl   (~20 min)
# One composite serves the three panels: they differ only in parameters (`briggs_at`).
include(joinpath(@__DIR__, "briggs2010_common.jl"))
using Printf

const OUT = joinpath(@__DIR__, "..", "vignettes", "briggs2010")
const SEEDS, INVADE = 1:3, 20
const STAGES = (:adult, :sub1, :sub2, :tad1, :tad2, :tad3)

settings = Dict("a" => briggs_fullstage(; γ_adult = 1e-6),
                "b" => briggs_fullstage(; γ_adult = 1e-4),
                "c" => briggs_fullstage(; γ_adult = 1e-3, γ_sub = 1e-3, γ_tad = 1e-3,
                                        Smax_sub = 10_000.0, Smax_tad = 10_000.0))
years = Dict("a" => 51, "b" => 50, "c" => 40)

t0 = time()
net = load_net("fig4")
nets = Dict(p => briggs_at(net, s) for (p, s) in settings)   # the one composite at each panel's parameters
@printf("composite: %d transitions, %.0f s\n", length(net.sm.cn.transitions), time() - t0); flush(stdout)

function summary(bn, u)
    out = Dict{Symbol,Float64}(:Z => u[bn.idx[:Z]])
    for st in STAGES
        X, S = briggs_stage_indices(bn, st)
        n = sum(u[X])
        out[st] = n
        out[Symbol(:S_, st)] = n > 0 ? sum(u[X] .* u[S]) / n : NaN
    end
    return out
end

# PANELS=a (say) reruns only those panels and leaves the other panels' files alone
const PANELS = split(get(ENV, "PANELS", "abc"), "")
jobs = [(p, s) for p in ("a", "b", "c") if p in PANELS for s in SEEDS]
results = Vector{Any}(undef, length(jobs))
Threads.@threads :greedy for n in eachindex(jobs)
    p, seed = jobs[n]
    bn = nets[p]
    t = time()
    pre = simulate_briggs(bn, briggs_state(bn; counts = Dict(:adult => 100)); years = INVADE - 1,
                          seed, stop = false)
    u = copy(pre.u)
    Xa, Sa = briggs_stage_indices(bn, :adult)
    u[Sa[findfirst(>(0), u[Xa])]] = 10
    post = simulate_briggs(bn, u; years = years[p] - INVADE + 1, seed = 1000 + seed,
                           daily = p == "a" ? [years["a"] - INVADE + 1] : Int[], stop = false,
                           verbose = p == "b" && seed == first(SEEDS))   # phase timings of one run
    starts, ends = vcat(pre.starts, post.starts), vcat(pre.years, post.years)
    results[n] = (p, seed, [summary(bn, x) for x in starts], [summary(bn, x) for x in ends],
                  post.summers, bn)
    @printf("panel %s seed %d: %d years in %.0f s\n", p, seed, length(ends), time() - t); flush(stdout)
end

for p in ("a", "b", "c")
    p in PANELS || continue
    open(joinpath(OUT, "fig4$(p)_years.csv"), "w") do io
        println(io, "# scripts/briggs2010_fig4.jl panel $p: counts at the start of each summer (stage) and at its end (stage_end), zoospores at its end, and mean load per stage at its start (S0_stage) and at its end (S_stage); Bd invades at the start of year $INVADE")
        println(io, "seed,year,", join(STAGES, ","), ",", join(["$(st)_end" for st in STAGES], ","), ",Z,",
                join(["S0_$st" for st in STAGES], ","), ",", join(["S_$st" for st in STAGES], ","))
        for (q, seed, starts, ends, _, _) in results
            q == p || continue
            for y in eachindex(ends)
                a, b = starts[y], ends[y]
                println(io, seed, ",", y, ",", join([a[st] for st in STAGES], ","), ",",
                        join([b[st] for st in STAGES], ","), ",", b[:Z], ",",
                        join([a[Symbol(:S_, st)] for st in STAGES], ","), ",",
                        join([b[Symbol(:S_, st)] for st in STAGES], ","))
            end
        end
    end
end
# panel A, year 51: daily loads on adults and first-year subadults, and zoospores, one
# file per seed (whether the subadults die within that summer depends on the run's
# zoospore level that year)
for (q, seed, _, ends, summers, bn) in sort(results; by = r -> r[2])
    (q == "a" && !isempty(summers)) || continue
    sm = only(values(summers))
    open(joinpath(OUT, "fig4a_year51_seed$seed.csv"), "w") do io
        println(io, "# scripts/briggs2010_fig4.jl panel a, seed $seed: the summer of year 51")
        println(io, "day,stage,frog,S")
        for (t, u) in zip(sm.t, sm.u)
            @printf(io, "%g,Z,0,%g\n", t, u[bn.idx[:Z]])
            for st in (:adult, :sub1)
                X, S = briggs_stage_indices(bn, st)
                for j in eachindex(X)
                    u[X[j]] > 0 && @printf(io, "%g,%s,%d,%g\n", t, st, j, u[S[j]])
                end
            end
        end
    end
end
@printf("done in %.0f s; files in %s\n", time() - t0, OUT)

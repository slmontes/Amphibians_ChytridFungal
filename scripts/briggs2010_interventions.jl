# Management programmes on the full stage structure of Briggs et al. (2010) Fig. 4: each
# programme (scripts/briggs2010_programs.jl, written with CategoricalInterventions) runs on
# the panel's composite, with the seeds of scripts/briggs2010_fig4.jl, so each run is
# paired with the Fig. 4 run without management: the same 19 Bd-free years, one adult
# with 10 sporangia at the start of year 20, then the programme. Writes one CSV per
# programme, in the format of the Fig. 4 files, for part 2 of the management vignette.
# Run from the recipe folder, in the vignettes' environment:
#   julia -t 5 --project=vignettes scripts/briggs2010_interventions.jl     (~1.5 h)
#   ONLY=B_both julia -t 3 --project=vignettes scripts/briggs2010_interventions.jl
include(joinpath(@__DIR__, "briggs2010_common.jl"))
include(joinpath(@__DIR__, "briggs2010_programs.jl"))
using Printf

const OUT = joinpath(@__DIR__, "..", "vignettes", "briggs2010_management")
const SEEDS, INVADE = 1:3, 20
const STAGES = (:adult, :sub1, :sub2, :tad1, :tad2, :tad3)
settings = Dict("A" => briggs_fullstage(; γ_adult = 1e-6), "B" => briggs_fullstage(; γ_adult = 1e-4),
                "C" => briggs_fullstage(; γ_adult = 1e-3, γ_sub = 1e-3, γ_tad = 1e-3,
                                        Smax_sub = 10_000.0, Smax_tad = 10_000.0))
years = Dict("A" => 51, "B" => 50, "C" => 50)   # C past Fig. 4's 40 years, to follow the programmes' end

t0 = time()
net = load_net("fig4")
programs = briggs_programs(briggs_model(net))
only_ = get(ENV, "ONLY", "")
isempty(only_) || filter!(x -> x[1] in split(only_, ","), programs)
nets = Dict(p => briggs_at(net, s) for (p, s) in settings if any(x -> x[2] == p, programs))
@printf("%d programmes, composite of %d transitions, %.0f s\n", length(programs),
        length(net.sm.cn.transitions), time() - t0); flush(stdout)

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

jobs = [(k, seed) for k in eachindex(programs) for seed in SEEDS]
results = Vector{Any}(undef, length(jobs))
Threads.@threads :greedy for n in eachindex(jobs)
    k, seed = jobs[n]
    id, panel, _, program = programs[k]
    bn = nets[panel]
    t = time()
    pre = simulate_briggs(bn, briggs_state(bn; counts = Dict(:adult => 100)); years = INVADE - 1,
                          seed, stop = false)
    u = copy(pre.u)
    Xa, Sa = briggs_stage_indices(bn, :adult)
    u[Sa[findfirst(>(0), u[Xa])]] = 10
    # the simulator's year y of this run is year y + INVADE − 1 of the programme
    sched = briggs_schedule(program, bn; offset = INVADE - 1)
    post = simulate_briggs(bn, u; years = years[panel] - INVADE + 1, seed = 1000 + seed, stop = false,
                           parameters = sched.parameters, pulse = sched.pulse)
    starts, ends = vcat(pre.starts, post.starts), vcat(pre.years, post.years)
    results[n] = (id, seed, [summary(bn, x) for x in starts], [summary(bn, x) for x in ends])
    @printf("%s seed %d: %d years in %.0f s\n", id, seed, length(ends), time() - t); flush(stdout)
end

for (id, panel, description, _) in programs
    open(joinpath(OUT, "interventions_$(id).csv"), "w") do io
        println(io, "# scripts/briggs2010_interventions.jl, panel $panel: $description. Counts at the start of each summer (stage) and at its end (stage_end), zoospores at its end, and mean load per stage at its start (S0_stage) and at its end (S_stage); Bd invades at the start of year $INVADE")
        println(io, "seed,year,", join(STAGES, ","), ",", join(["$(st)_end" for st in STAGES], ","), ",Z,",
                join(["S0_$st" for st in STAGES], ","), ",", join(["S_$st" for st in STAGES], ","))
        for (q, seed, starts, ends) in results
            q == id || continue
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
@printf("done in %.0f s; files in %s\n", time() - t0, basename(OUT))

# 2. The summer of the composed per-frog net against Briggs et al. (2010)'s individual-based
#    model written directly as one reaction system (test/reference_individual.jl): rate by
#    rate at random states, and the die-off share over a year around the density threshold.

using Briggs2010, JumpProcesses, Random, Statistics, Test
include("reference_individual.jl")

@testset "2. per-frog composed net = Briggs et al.'s individual model" begin
    br = briggs2010()
    chem = (V = br["V"], μ = br["mu"], η = br["eta"], f = br["f"])
    frog = (γ = br["gamma"], ν = br["nu"], σ = br["sigma"], Smax = br["Smax"])
    setting(N) = BriggsSetting(; variant = :unstructured, η = chem.η, σ = frog.σ, μ = chem.μ,
        V = chem.V, θZ = 0.1, R = 4.0, K = N, slots = Dict(:frog => N),
        stages = [BriggsStage(; name = :frog, γ = frog.γ, ν = frog.ν, f = chem.f, Smax = frog.Smax, θ = 0.9)])
    # the summer phase alone, as a stochastic model of the composite's summer transitions
    function summer_model(bn)
        cn, a = bn.sm.cn, findall(==(:summer), bn.phase)
        return StochasticModel(Briggs2010._subnet(cn, a))
    end

    N = 30
    bn = BriggsNet(setting(N))
    sm = summer_model(bn)
    sp, tr = sm.cn.species, sm.cn.transitions
    X, S = briggs_stage_indices(bn, :frog)
    # 5 Bd events + Bd death per frog, zoospore death
    @test length(tr) == 6N + 1

    # rate by rate, the composite fires as the reference does: at random states with some
    # frogs dead, each reference event's rate equals that of the composite's transition of
    # the same name, and a dead frog fires nothing
    _, ref_rate! = briggs_individual(N, chem, frog)
    rng = Xoshiro(7)
    out_ref, out_net = zeros(5N + 1), zeros(length(tr))
    tid = Dict(t => i for (i, t) in enumerate(tr))
    worst, dead_fire = 0.0, 0.0
    for _ in 1:20
        loads = Float64.(rand(rng, 0:12_000, N)); Z = rand(rng, 0:10^6)
        alive = loads .< frog.Smax
        ref_rate!(out_ref, vcat(loads, Z), nothing, 0.0)
        u = zeros(length(sp)); u[bn.idx[:Z]] = Z
        for j in 1:N
            u[X[j]] = alive[j]
            u[bn.idx[Symbol(:E_frog_, j)]] = !alive[j]
            u[S[j]] = loads[j]
        end
        for t in eachindex(tr)
            out_net[t] = sm.cn.k[t] * Briggs2010._kinetics(sm.cn, t, u)
        end
        for j in 1:N, (e, ev) in enumerate((:establish, :uptake, :reinfect, :clear, :shed))
            r, ref = out_net[tid[Symbol(:summer__, ev, :_frog_, j)]], out_ref[5(j - 1) + e]
            worst = max(worst, abs(r - ref) / max(1.0, ref))
            alive[j] || (dead_fire = max(dead_fire, r))
        end
        worst = max(worst, abs(out_net[tid[:summer__die_Z]] - out_ref[end]) / max(1.0, out_ref[end]))
    end
    @test worst < 1e-12
    @test dead_fire == 0

    # die-off share by day 365 from 5 sporangia per frog, at pond sizes around the threshold
    # (N* ≈ 23): the composite and the reference agree within sampling error. Both run with
    # a small τ-leap tolerance (at 0.05 the reference kills far too many frogs at N = 30).
    runs = 30
    for (n, lo, hi) in ((20, 0.0, 0.0), (30, 0.4, 0.65), (60, 1.0, 1.0))
        bnn = BriggsNet(setting(n))
        smn = summer_model(bnn)
        Xn, Sn = briggs_stage_indices(bnn, :frog)
        u0 = zeros(length(smn.cn.species)); u0[Xn] .= 1; u0[Sn] .= 5
        net = [1 - sum(simulate_stochastic(smn, u0; saveat = 365.0, seed = s, epsilon = 0.01).u[end][Xn]) / n
               for s in 1:runs]
        ref = [count(>=(frog.Smax), solve(briggs_individual_problem(n, chem, frog; S0 = 5, seed = 100 + s),
                     SimpleExplicitTauLeaping(; epsilon = 0.01); saveat = 365.0).u[end][1:n]) / n for s in 1:runs]
        @test lo <= mean(net) <= hi
        @test lo <= mean(ref) <= hi
        se = sqrt((var(net) + var(ref)) / runs)
        @test abs(mean(net) - mean(ref)) <= max(4se, 1e-9)
    end
end

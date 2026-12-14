# 1. Briggs et al. (2010) Fig. 2 from the composite of per-frog nets, read as an ODE: the
#    density threshold, the Fig. 2C curves (extracted from the PDF's vector paths) and the
#    Fig. 2B contours (digitised from the raster), and the dynamics below and above the
#    threshold. Data in data/briggs2010/, loaded by src/data.jl.

using Briggs2010, LinearAlgebra, OrdinaryDiffEqTsit5, Test

@testset "1. Briggs et al. 2010 Fig. 2 from the composite's vector field" begin
    br = briggs2010()
    stage(; ν = br["nu"], f = br["f"]) =
        BriggsStage(; name = :frog, γ = br["gamma"], ν, f, Smax = br["Smax"], θ = 0.9)
    setting(K; kw...) = BriggsSetting(; variant = :unstructured, η = br["eta"], σ = br["sigma"],
        μ = br["mu"], V = br["V"], θZ = 0.1, R = 4.0, K, slots = Dict(:frog => K), stages = [stage(; kw...)])
    summer(bn, k = bn.sm.cn.k) = [p == :summer ? k[i] : 0.0 for (i, p) in enumerate(bn.phase)]

    bn = BriggsNet(setting(100))
    cn, k = bn.sm.cn, summer(bn)
    rhs! = petri_vectorfield(cn)
    X, S = briggs_stage_indices(bn, :frog)
    function pond(N)                   # N live frogs, the other slots empty
        u = zeros(length(cn.species))
        for j in 1:100
            j <= N ? (u[X[j]] = 1) : (u[bn.idx[Symbol(:E_frog_, j)]] = 1)
        end
        return u
    end
    function growth_rate(N)            # largest eigenvalue of the Jacobian in (S₁…S_N, Z)
        u0, vars = pond(N), vcat(S[1:N], bn.idx[:Z])
        f0 = similar(u0); rhs!(f0, u0, k, 0.0)
        J = zeros(length(vars), length(vars))
        for (c, v) in enumerate(vars)  # affine in S and Z at a live frog: exact differences
            u = copy(u0); u[v] += 1
            fu = similar(u); rhs!(fu, u, k, 0.0)
            J[:, c] = (fu .- f0)[vars]
        end
        return maximum(real, eigvals(J))
    end
    function solve_pond(N; S0, tspan)
        u0 = pond(N); u0[S[1:N]] .= S0
        return solve(ODEProblem(rhs!, u0, tspan, k), Tsit5(); abstol = 1e-10, reltol = 1e-10)
    end
    function days_to_lethal(N)         # first time frog 1 reaches Smax, from one sporangium each
        sol = solve_pond(N; S0 = 1.0, tspan = (0.0, 600.0))
        i = findfirst(u -> u[S[1]] >= br["Smax"], sol.u)
        a, b = sol.t[i-1], sol.t[i]
        for _ in 1:50
            m = (a + b) / 2; sol(m)[S[1]] >= br["Smax"] ? (b = m) : (a = m)
        end
        return b
    end
    function interp(xs, ys, x)         # linear, after averaging points that share an x
        ux = sort(unique(xs))
        uy = [sum(ys[xs .== v]) / count(==(v), xs) for v in ux]
        i = clamp(searchsortedlast(ux, x), 1, length(ux) - 1)
        return uy[i] + (uy[i+1] - uy[i]) * (x - ux[i]) / (ux[i+1] - ux[i])
    end

    # the density threshold: λ changes sign where the paper's linearisation says,
    # det J = 0 at N* = −aμV / (γ(νη(1−f) + a)), a = ηνf − σ (23.15 frogs; legend: "~20")
    λs = growth_rate.(1:100)
    i = findfirst(>(0), λs)
    crossing = (i - 1) - λs[i-1] / (λs[i] - λs[i-1])
    a = br["eta"] * br["nu"] * br["f"] - br["sigma"]
    Nstar = -a * br["mu"] * br["V"] / (br["gamma"] * (br["nu"] * br["eta"] * (1 - br["f"]) + a))
    @test Nstar ≈ 23.148 atol = 0.01
    @test abs(crossing - Nstar) < 0.05
    @test abs(Nstar - br["published"]["density_threshold"]) <= 5.0

    # Fig. 2C, curve against curve: λ(N), and the paper's own curve crosses 0 at N*
    fig = briggs2010_fig2c()
    dλ = [abs(interp(1:100, λs, n) - v) for (n, v) in zip(fig.λ.N, fig.λ.value) if 1 <= n <= 100]
    @test length(dλ) > 50 && sum(dλ) / length(dλ) < 0.002 && maximum(dλ) < 0.01
    j = findfirst(>(0), fig.λ.value)
    paper_crossing = fig.λ.N[j-1] - fig.λ.value[j-1] * (fig.λ.N[j] - fig.λ.N[j-1]) /
                                    (fig.λ.value[j] - fig.λ.value[j-1])
    @test abs(paper_crossing - Nstar) < 0.3
    # days to reach Smax: the legend gives no starting load; growth from one sporangium per
    # frog, solved on the composite, falls on the paper's curve
    for N in (40, 70, 95)                # the extracted curve ends at N = 98
        @test days_to_lethal(N) ≈ interp(fig.days.N, fig.days.value, N) rtol = 0.06
    end

    # Fig. 2B: contours of the growth rate on one frog with no pool feedback, ηνf − σ; in
    # the composite, the diagonal entry of the Jacobian for a frog's sporangia
    bn1 = BriggsNet(setting(1))
    X1, S1 = briggs_stage_indices(bn1, :frog)
    r1! = petri_vectorfield(bn1.sm.cn)
    function self_growth(f, ν)
        k1 = summer(bn1, briggs_at(bn1, setting(1; f, ν)).sm.cn.k)
        u0 = zeros(length(bn1.sm.cn.species)); u0[X1[1]] = 1
        u1 = copy(u0); u1[S1[1]] = 1
        f0, f1 = similar(u0), similar(u0)
        r1!(f0, u0, k1, 0.0); r1!(f1, u1, k1, 0.0)
        return f1[S1[1]] - f0[S1[1]]
    end
    b = briggs2010_fig2b()
    levels = [-0.15, 0.0, 0.15, 0.3, 0.45]
    dev = sort([minimum(abs.(self_growth(f, ν) .- levels)) for (f, ν) in zip(b.f, b.ν)])
    @test length(dev) > 500 && dev[end ÷ 2] < 0.005 && dev[end] < 0.02
    @test self_growth(0.2, 0.1) ≈ br["eta"] * 0.1 * 0.2 - br["sigma"] atol = 1e-12

    # below N* every frog clears its infection; above it every frog reaches Smax, sooner
    # at higher density (not a published figure)
    low = solve_pond(10; S0 = 10.0, tspan = (0.0, 1095.0))
    @test maximum(low.u[end][S[1:10]]) < 1e-6
    reach(N) = (sol = solve_pond(N; S0 = 10.0, tspan = (0.0, 1095.0));
                findfirst(u -> all(u[S[1:N]] .>= br["Smax"]), sol.u) === nothing ? Inf :
                sol.t[findfirst(u -> all(u[S[1:N]] .>= br["Smax"]), sol.u)])
    @test isfinite(reach(30)) && reach(60) < reach(30)
end

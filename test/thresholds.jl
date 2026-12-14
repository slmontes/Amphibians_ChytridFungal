# 8. The next-generation matrix of the composite (src/ngm.jl): R₀ against the closed form
#    of Briggs et al.'s equations, and against the growth rate's threshold; lumping
#    interchangeable slots into stages is exact; and the type-reproduction number of a
#    reservoir is the control threshold for its infections.

using Briggs2010, LinearAlgebra, Test

# chains through the groups `e` folded into the others (as ContACT's `eliminate_groups`)
fold(K, e) = (k = setdiff(axes(K, 1), e); K[k, k] + K[k, e] * ((I - K[e, e]) \ K[e, k]))
ρ(K) = maximum(abs, eigvals(K))

@testset "8. thresholds from the next-generation matrix" begin
    br = briggs2010()
    η, σ, μ, V, γ, ν, f = br["eta"], br["sigma"], br["mu"], br["V"], br["gamma"], br["nu"], br["f"]
    pond(K) = BriggsSetting(; variant = :unstructured, η, σ, μ, V,
        stages = [BriggsStage(; name = :frog, γ, ν, f, Smax = br["Smax"], θ = 0.9)],
        θZ = 0.1, R = 4.0, K, slots = Dict(:frog => K))

    # R₀ of N frogs: self-reinfection, plus zoospores shed over a sporangium's life times
    # the chance that one establishes on a frog
    bn = BriggsNet(pond(100))
    R0(N) = ρ(fold(first(briggs_next_generation(bn, briggs_state(bn; counts = Dict(:frog => N)))), [2]))
    for N in (1, 10, 23, 24, 60, 100)
        K, lab = briggs_next_generation(bn, briggs_state(bn; counts = Dict(:frog => N)))
        @test lab == [:frog, :pool]
        @test K ≈ [η * ν * f / σ  ν * γ * N / V / (γ * N / V + μ); η * (1 - f) / σ  0]
        @test R0(N) ≈ η * ν * f / σ + η * (1 - f) / σ * ν * γ * N / V / (γ * N / V + μ)
    end
    # R₀ = 1 where the growth rate changes sign: between 23 and 24 frogs (23.15)
    @test R0(23) < 1 < R0(24)

    # lumping interchangeable slots by stage is exact: the same R₀ as one group per slot
    s = briggs_fullstage(; γ_adult = 1e-4, tad_slots = 12, adult_slots = 8)
    bf = BriggsNet(s)
    u0 = briggs_state(bf; counts = Dict(:adult => 2, :sub1 => 3, :sub2 => 2, :tad1 => 5, :tad2 => 4, :tad3 => 2))
    K, lab = briggs_next_generation(bf, u0)
    @test lab == [:adult, :sub1, :sub2, :tad1, :tad2, :tad3, :pool]
    singles = Pair{Symbol,Vector{Int}}[]
    for st in (:adult, :sub1, :sub2, :tad1, :tad2, :tad3)
        X, S = briggs_stage_indices(bf, st)
        append!(singles, [Symbol(st, j) => [S[j]] for j in eachindex(X) if u0[X[j]] > 0])
    end
    push!(singles, :pool => [bf.idx[:Z]])
    Kfull, _ = next_generation(bf.sm.cn, u0, singles)
    @test ρ(fold(K, [7])) ≈ ρ(fold(Kfull, [length(singles)])) rtol = 1e-10

    # a reservoir: the control threshold of its type-reproduction number is the fraction
    # of its infections to prevent (here, by cutting establishment on it)
    reservoir = Briggs2010.Block(:reservoir, [:Z, :Xr, :L], [
        TransitionSpec(:establish_res, [:Z, :Xr], [:Xr, :L], param(:ν_res, ν) * param(:γ, γ) / param(:V, V); phase = :summer),
        TransitionSpec(:uptake_res, [:Z, :Xr], [:Xr], one_minus(param(:ν_res, ν)) * param(:γ, γ) / param(:V, V); phase = :summer),
        TransitionSpec(:clear_res, [:L], [], param(:σ_res, 0.4); phase = :summer),
        TransitionSpec(:shed_res, [:L], [:L, :Z], param(:η, η); phase = :summer)])
    blocks = vcat(briggs_blocks(pond(40)), [reservoir])
    cn = CompiledNet(blocks)
    idx = Dict(x => i for (i, x) in enumerate(cn.species))
    function H(c, N, R)
        u = zeros(length(c.species))
        foreach(j -> u[idx[Symbol(j <= N ? :frog_ : :E_frog_, j)]] = 1, 1:40)
        u[idx[:Xr]] = R
        g = [:frog => [idx[Symbol(:S_frog_, j)] for j in 1:N], :reservoir => [idx[:L]], :pool => [idx[:Z]]]
        fold(first(next_generation(c, u, g)), [3])
    end
    h = H(cn, 20, 20)
    @test h[1, 1] < 1 < ρ(h)                     # 20 frogs alone: no; with the reservoir: yes
    T = ρ(fold(h, [1]))                          # the reservoir's type-reproduction number
    p = 1 - 1 / T
    @test ρ(H(with_parameters(cn, Dict(:ν_res => ν * (1 - p))), 20, 20)) ≈ 1 rtol = 1e-10
    # culling the same fraction is not enough: the reservoir also removed zoospores
    @test ρ(H(cn, 20, 20 * (1 - p))) > 1
end

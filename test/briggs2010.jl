# 3. Briggs et al. (2010)'s stochastic model variants (their Figs. 3 and 4) as composed
#    per-frog nets (src/model.jl): the composition, and the yearly events against the
#    distributions the paper's SI Methods give.

using Briggs2010, Statistics, Test
using AlgebraicPetri: snames, tnames, tprop, inputs, outputs, nt

@testset "3. Briggs et al. 2010 model variants as composed per-frog nets" begin
    sig(n) = Set((tnames(n)[t], tprop(n, t), sort(Symbol.(snames(n)[inputs(n, t)])),
                  sort(Symbol.(snames(n)[outputs(n, t)]))) for t in 1:nt(n))
    # composing in a tree gives the flat composite, for every variant
    for s in (briggs_unstructured(; f = 0.2, γ = 1e-5, K = 12, εZ = 5.0),
              briggs_tadpole(; f = 0.2, γ_adult = 1e-6, K = 6, tadpole_slots = 14),
              briggs_fullstage(; γ_adult = 1e-5, tad_slots = 12, adult_slots = 8))
        b = briggs_blocks(s)
        tree, flat = compose_tree(b; batch = 4), Briggs2010.compose(b)
        @test Set(snames(tree)) == Set(snames(flat)) && sig(tree) == sig(flat)
    end

    # one Bd-free year of the unstructured model, against the SI Methods: each frog
    # survives the winter with probability θF = 0.9, and each survivor has Poisson(R = 4)
    # recruits, all kept while there are free places (here 700 slots for 100 frogs)
    s = briggs_unstructured(; f = 0.2, γ = 1e-6, K = 700)
    bn = BriggsNet(s)
    X, S = briggs_stage_indices(bn, :frog)
    u0 = briggs_state(bn; counts = Dict(:frog => 100))
    runs = 200
    next = [sum(simulate_briggs(bn, u0; years = 1, seed, stop = false).u[X]) for seed in 1:runs]
    # survivors N ~ Bin(100, 0.9) and recruits ~ Poisson(4N): next year 5N on average,
    # variance 25 Var N + 4 E N = 25·9 + 360
    @test abs(mean(next) - 450) < 4 * sqrt((25 * 9 + 360) / runs)
    @test abs(var(next) / (25 * 9 + 360) - 1) < 0.3

    # the ceiling: with K = 100 slots the population is back at exactly 100
    s = briggs_unstructured(; f = 0.2, γ = 1e-6)
    bn = BriggsNet(s)
    X, _ = briggs_stage_indices(bn, :frog)
    u0 = briggs_state(bn; counts = Dict(:frog => 100))
    @test all(seed -> sum(simulate_briggs(bn, u0; years = 2, seed, stop = false).u[X]) == 100, 1:10)

    # tadpoles: loads are held at Smax and tadpoles do not die of Bd; Bd kills adults at Smax
    s = briggs_tadpole(; f = 0.5, γ_adult = 1e-4, K = 10, tadpole_slots = 60)
    bn = BriggsNet(s)
    Xt, St = briggs_stage_indices(bn, :tadpole)
    Xa, Sa = briggs_stage_indices(bn, :adult)
    u = simulate_briggs(bn, briggs_state(bn; counts = Dict(:adult => 10)); years = 2, seed = 1, stop = false).u
    u[Sa[1]] = 10
    r = simulate_briggs(bn, u; years = 1, seed = 2, daily = [1], stop = false)
    day = r.summers[1].u
    @test sum(day[1][Xt]) == sum(day[end][Xt]) > 0                 # no tadpole died in summer
    @test maximum(maximum(v[St] .* v[Xt]) for v in day) <= 1.01 * 10_000
    @test maximum(maximum(v[St] .* v[Xt]) for v in day) >= 10_000  # and they reach it
    @test maximum(maximum(v[Sa] .* v[Xa]) for v in day) <= 1.01 * 10_000
end

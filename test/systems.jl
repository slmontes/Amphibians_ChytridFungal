# 6. The year as data, and open systems composed: each transition's phase is carried into
#    the composite and fits its year; a year is a vector of `Phase`s that the simulator
#    composes; and blocks read as open systems and composed (src/systems.jl) give the
#    composite net's dynamics, as an ODE and as a jump process, alone or with boxes
#    written as functions.

using Briggs2010, Random, Test
using Briggs2010: tokens, hill

@testset "6. phases as data, and open systems composed" begin
    settings = (briggs_unstructured(; f = 0.2, γ = 1e-4, K = 6, εZ = 5.0),
                briggs_tadpole(; f = 0.2, γ_adult = 1e-5, K = 3, tadpole_slots = 5),
                briggs_fullstage(; γ_adult = 1e-4, tad_slots = 5, adult_slots = 3))

    # phases: carried by the maps, in the year, and as the transitions are named
    for s in settings
        cn = BriggsNet(s).sm.cn
        names = Set(ph.name for ph in briggs_year(s))
        @test all(in(names), cn.phase)
        @test all(Symbol(first(split(string(t), "__"))) == p for (t, p) in zip(cn.transitions, cn.phase))
        @test count(ph -> ph.observed, briggs_year(s)) == 1
    end
    s = settings[1]
    bn = BriggsNet(s)
    u0 = briggs_state(bn; counts = Dict(:frog => 4), infected = :frog, S0 = 10)
    # the year is an argument: the default year, given explicitly, gives the same run
    a = simulate_briggs(bn, u0; years = 2, seed = 5, stop = false)
    b = simulate_briggs(bn, u0; years = 2, seed = 5, stop = false, year = briggs_year(s))
    @test a.years == b.years && a.u == b.u
    # a year without a phase its transitions need, or simulating a factor law exactly, is refused
    @test_throws ErrorException simulate_briggs(bn, u0; years = 1, year = briggs_year(s)[1:end-1])
    bad = [ph.name == :summer ? Phase(:summer, 100, :exact; observed = true) : ph for ph in briggs_year(s)]
    @test_throws ErrorException simulate_briggs(bn, u0; years = 1, year = bad)

    # management over time: no change is no change, draw for draw; a schedule that sets
    # another setting's parameters is that setting's net; a pulse edits the state
    c = simulate_briggs(bn, u0; years = 2, seed = 5, stop = false, parameters = y -> Dict{Symbol,Float64}())
    @test c.years == a.years && c.u == a.u
    s2 = briggs_unstructured(; f = 0.5, γ = 3e-4, K = 6, εZ = 5.0)
    other = Dict(x => v for (x, v) in briggs_parameters(s2) if haskey(parameter_values(bn.sm.cn), x))
    d = simulate_briggs(bn, u0; years = 2, seed = 5, stop = false, parameters = y -> other)
    e = simulate_briggs(briggs_at(bn, s2), u0; years = 2, seed = 5, stop = false)
    @test d.years == e.years && d.years != a.years
    z = bn.idx[:Z]
    g = simulate_briggs(bn, u0; years = 3, seed = 5, stop = false, pulse = (y, u, rng) -> y == 2 && (u[z] = 0.0))
    @test g.starts[2][z] == 0 && a.years[1] == g.years[1]

    # open systems: the blocks read as systems and composed give the composite net's
    # vector field and jumps, for every variant, for one phase or all
    rng = Xoshiro(3)
    function random_state(species)
        u = rand(rng, 0:1, length(species)) .* 1.0
        for (i, x) in enumerate(species)
            startswith(string(x), "S_") && (u[i] = 2e4 * rand(rng))
            x in (:Z, :eggs, :meta) && (u[i] = 1e5 * rand(rng))
        end
        return u
    end
    for s in settings, phases in ((:summer,), nothing)
        blocks = briggs_blocks(s)
        cn = CompiledNet(blocks)
        sys = compose_systems([b.name => open_system(b; phases) for b in blocks])
        @test Set(sys.states) == Set(cn.species)
        pos = [findfirst(==(x), cn.species) for x in sys.states]     # sys state i is species pos[i]
        on = phases === nothing ? trues(length(cn.k)) : [p in phases for p in cn.phase]
        k = [on[i] ? cn.k[i] : 0.0 for i in eachindex(cn.k)]
        f!, g! = system_vectorfield(sys), petri_vectorfield(cn)
        # the jumps: by transition name, the same rate and the same change
        jp = system_problem(sys, zeros(length(sys.states)))
        sm = StochasticModel(cn)
        @test Set(sys.net.transitions) == Set(cn.transitions[on])
        ti = Dict(t => i for (i, t) in enumerate(cn.transitions))
        @test all(sort([pos[x] => d for (x, d) in jp.massaction_jump.net_stoch[j]]) == sm.change[ti[t]]
                  for (j, t) in enumerate(sys.net.transitions))
        for _ in 1:8
            u = random_state(cn.species)
            da, db = zero(u), zeros(length(pos))
            g!(da, u, k, 0.0); f!(db, u[pos], nothing, 0.0)
            @test da[pos] ≈ db rtol = 1e-12 atol = 1e-12
            ra, rb = zeros(length(cn.k)), zeros(length(sys.net.k))
            stochastic_problem(sm, u).regular_jump.rate(ra, u, cn.k, 0.0)
            jp.regular_jump.rate(rb, u[pos], nothing, 0.0)
            @test rb ≈ [ra[ti[t]] for t in sys.net.transitions] rtol = 1e-12
        end
    end

    # composites compose again: two halves composed give the flat composite
    blocks = briggs_blocks(settings[3])
    h = length(blocks) ÷ 2
    flat = compose_systems([b.name => open_system(b) for b in blocks])
    halves = compose_systems([:first => compose_systems([b.name => open_system(b) for b in blocks[1:h]]),
                              :second => compose_systems([b.name => open_system(b) for b in blocks[h+1:end]])])
    @test Set(halves.states) == Set(flat.states)
    pos = [findfirst(==(x), flat.states) for x in halves.states]
    u = random_state(flat.states)
    da, db = zero(u), zeros(length(pos))
    system_vectorfield(flat)(da, u, nothing, 0.0); system_vectorfield(halves)(db, u[pos], nothing, 0.0)
    @test da[pos] ≈ db rtol = 1e-12

    # boxes written as functions compose with blocks at the states they share; a box given
    # as jumps has its ODE reading derived from them, Σ rate × change
    host = Briggs2010.Block(:host, [:A, :S], [TransitionSpec(:die, [:A, :S], [:S], 0.3, tokens(:A) * hill(:S, 100.0, 2.0))])
    source = FunctionSystem([:A, :S, :W]; ports = [:A, :S],
        jumps = [FunctionJump((u, p, t) -> 5.0, [2 => 1]),
                 FunctionJump((u, p, t) -> 0.1 * u[2], [2 => -1, 3 => 1]; reactants = [2 => 1])])
    sys = compose_systems([:host => open_system(host), :source => source]; outer = [:A])
    @test sys.states == [:A, :S, Symbol("source.W")] && sys.ports == [:A]
    du = zeros(3); system_vectorfield(sys)(du, [2.0, 100.0, 0.0], nothing, 0.0)
    @test du ≈ [-0.3 * 2 * 0.5, 5.0 - 0.1 * 100.0, 0.1 * 100.0]
    jp = system_problem(sys, [2.0, 100.0, 0.0])
    r = zeros(3); jp.regular_jump.rate(r, [2.0, 100.0, 0.0], nothing, 0.0)
    @test r ≈ [0.3 * 2 * 0.5, 5.0, 10.0]

    # a box given only a vector field has an ODE reading and no stochastic one; a box given
    # both a vector field and jumps is refused, since the two could disagree
    drift = FunctionSystem([:S]; vectorfield! = (du, u, p, t) -> (du[1] = -0.5 * u[1]))
    sys2 = compose_systems([:host => open_system(host), :drift => drift])
    du2 = zeros(2); system_vectorfield(sys2)(du2, [2.0, 100.0], nothing, 0.0)
    @test du2 ≈ [-0.3 * 2 * 0.5, -0.5 * 100.0]
    @test_throws ErrorException system_problem(sys2, [2.0, 100.0])
    @test_throws ErrorException FunctionSystem([:S]; vectorfield! = (du, u, p, t) -> nothing,
                                               jumps = [FunctionJump((u, p, t) -> 1.0, [1 => 1])])
end

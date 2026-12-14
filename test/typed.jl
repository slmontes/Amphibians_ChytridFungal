# 5. Typed blocks, stratification and lumping (src/typed.jl), and laws carried by the
#    gluing maps (src/petri.jl): the model's blocks are typed and built as products, the
#    lumping is exact, and a renamed block keeps its laws.

using Briggs2010, Random, Test
using Briggs2010: tokens, atleast, below, hill

@testset "5. typed blocks, stratification, lumping and maps" begin
    T = BRIGGS_TYPES
    s = briggs_fullstage(; γ_adult = 1e-4, tad_slots = 3, adult_slots = 2)

    # typing: every block of every variant is a morphism into the type net
    for v in (briggs_unstructured(; f = 0.2, γ = 1e-4, K = 3, εZ = 5.0),
              briggs_tadpole(; f = 0.2, γ_adult = 1e-5, K = 2, tadpole_slots = 3), s)
        for line in keys(v.slots)
            @test typing(briggs_line_structure(v, line), T) isa Any
        end
        @test typing(briggs_pool_block(v), T) isa Any
    end
    @test typing(briggs_mechanism(), T) isa Any
    # a transition whose arcs do not fit its event type is refused
    bad = Briggs2010.Block(:bad, [:Z, :X, :S], [TransitionSpec(:t, [:Z, :X], [:X], 1.0; type = :establish)];
                           types = Dict(:Z => :Pool, :X => :Frog, :S => :Load))
    @test_throws ErrorException typing(bad, T)
    # composition refuses to glue species of different types
    a = Briggs2010.Block(:a, [:Z], [TransitionSpec(:a_die, [:Z], [], 1.0; type = :pool_die)]; types = Dict(:Z => :Pool))
    b = Briggs2010.Block(:b, [:Z], [TransitionSpec(:b_die, [:Z], [], 1.0)]; types = Dict(:Z => :Eggs))
    @test_throws ErrorException Briggs2010.compose([a, b])

    # stratification: mechanism × the adult line's structure has one transition per event
    # and stage, at that stage's rate, before lumping
    P = stratify(briggs_mechanism(), briggs_line_structure(s, :adult), T)
    est = [t for t in P.transitions if startswith(string(t.name), "summer__establish_adult_#@")]
    @test [Symbol(last(split(string(t.name), "@"))) for t in est] == [:adult, :sub1, :sub2]
    g = Dict(st.name => st for st in s.stages)
    @test [t.law.k for t in est] ≈ [g[x].ν * g[x].γ / s.V for x in (:adult, :sub1, :sub2)]
    @test rate_expr(est[2]) == tokens(:Z) * tokens(Symbol("sub1_#"))
    # a tadpole's growth carries its stage's cap; Bd death its stage's threshold
    Pt = stratify(briggs_mechanism(), briggs_line_structure(s, :tad), T)
    t2 = only(t for t in Pt.transitions if t.name == Symbol("summer__establish_tad_#@tad2"))
    @test rate_expr(t2) == tokens(:Z) * tokens(Symbol("tad2_#")) * below(Symbol("S_tad_#"), param(:Smax_tad2, 1000.0))
    die = only(t for t in P.transitions if t.name == Symbol("summer__bd_die_sub1_#"))
    @test rate_expr(die) == tokens(Symbol("sub1_#")) * atleast(Symbol("S_adult_#"), param(:Smax_sub1, 1000.0))

    # lumping is exact: the lumped slot has the vector field of the product
    for line in (:adult, :tad)
        full = stratify(briggs_mechanism(), briggs_line_structure(s, line), T)
        lumped = briggs_slot_template(s, line)
        @test length(lumped.transitions) == length(full.transitions) - 10
        a, b = CompiledNet([full]), CompiledNet([lumped])
        @test a.species == b.species
        fa, fb = petri_vectorfield(a), petri_vectorfield(b)
        rng = Xoshiro(2)
        for _ in 1:30
            u = rand(rng, 0:1, length(a.species)) .* 1.0
            u[findfirst(==(:Z), a.species)] = 1e5 * rand(rng)
            u[findfirst(x -> startswith(string(x), "S_"), a.species)] = rand(rng, (0.0, 500.0, 1000.0, 5000.0))
            da, db = zero(u), zero(u)
            fa(da, u, a.k, 0.0); fb(db, u, b.k, 0.0)
            @test db ≈ da rtol = 1e-12
        end
    end
    # transitions that differ by more than catalysts cannot be lumped
    c = Briggs2010.Block(:c, [:A, :B, :C], [TransitionSpec(:x, [:A], [:B], 1.0), TransitionSpec(:y, [:A], [:C], 2.0)])
    @test_throws ErrorException lump(c, [:xy => [:x, :y]])

    # laws travel with a renamed block, and are carried into the composite by its map
    host = Briggs2010.Block(:host, [:A, :S, :D],
        [TransitionSpec(:die, [:A, :S], [:D, :S], 0.3, tokens(:A) * hill(:S, 100.0, 2.0))])
    copies = [rename(host, x -> x == :D ? :D : Symbol(x, "_", i); name = Symbol(:host_, i)) for i in 1:2]
    @test rate_expr(copies[2].transitions[1]) == tokens(:A_2) * hill(:S_2, 100.0, 2.0)
    cn = CompiledNet(copies)
    @test sort(cn.species) == [:A_1, :A_2, :D, :S_1, :S_2]
    u = zeros(length(cn.species))
    for (x, v) in (:A_1 => 2.0, :S_1 => 100.0, :A_2 => 5.0, :S_2 => 200.0)
        u[findfirst(==(x), cn.species)] = v
    end
    du = zero(u); petri_vectorfield(cn)(du, u, cn.k, 0.0)
    @test du[findfirst(==(:D), cn.species)] ≈ 0.3 * 2 * 0.5 + 0.3 * 5 * 0.8
    # the tree and the flat composite carry every law to the same species
    blocks = briggs_blocks(s)
    flat = CompiledNet(blocks)
    net, maps = compose_tree(blocks; batch = 3, maps = true)
    tree = CompiledNet(net, blocks, maps)
    sig(c) = Set((c.transitions[t], c.kind[t], c.consts[t], c.species[c.reads[t]]) for t in eachindex(c.transitions))
    @test sig(tree) == sig(flat)
end

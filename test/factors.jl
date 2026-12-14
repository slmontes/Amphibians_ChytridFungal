# 4. Rate laws composed from factors (src/factors.jl): the expression algebra, the laws of
#    the Briggs model in that form, and laws the Briggs model does not need, used with no
#    change to the package. (Tiers 1–3 check the model built from these laws against the
#    paper.)

using Briggs2010, Test
using Briggs2010: tokens, atleast, below, saturating, hill, logistic, MASS, FACTORS

@testset "4. rate laws composed from factors" begin
    # the algebra: products distribute over sums, and an expression survives storage
    e = tokens(:Z) * (0.5 * tokens(:X1) * below(:S, 1e4) + tokens(:X2))
    @test length(e.terms) == 2
    @test sprint(show, e) == "0.5 × Z × X1 × below(S, 10000.0) + Z × X2"
    t = TransitionSpec(:t, [:Z], [], 2.0, e)
    @test t.law.kind == FACTORS && t.law.reads == [:Z, :X1, :S, :X2]
    @test rate_expr(t.law) == e
    # a plain product of the inputs is stored as mass action (usable in exact phases)
    @test TransitionSpec(:m, [:S, :X], [:X], 2.0, tokens(:X) * tokens(:S)).law.kind == MASS
    @test TransitionSpec(:m, [:S], [:X], 2.0, tokens(:X) * tokens(:S)).law.kind == FACTORS
    @test below(:S, Inf) == RateExpr(1.0)

    # the Briggs laws: every transition is mass action or a factor law, and the laws of a
    # slot read as the paper's events
    for s in (briggs_unstructured(; f = 0.2, γ = 1e-4, K = 4),
              briggs_tadpole(; f = 0.2, γ_adult = 1e-5, K = 2, tadpole_slots = 3),
              briggs_fullstage(; γ_adult = 1e-4, tad_slots = 3, adult_slots = 2))
        @test all(in((MASS, FACTORS)), BriggsNet(s).sm.cn.kind)
    end
    s = briggs_tadpole(; f = 0.2, γ_adult = 1e-5, K = 2, tadpole_slots = 3)
    law(block, event) = (t = only(t for t in block.transitions if endswith(string(t.name), event));
                         rate_expr(t.law, t.inputs))
    adult, tad = briggs_slot_block(s, :adult, 1), briggs_slot_block(s, :tad, 1)
    @test law(adult, "bd_die_adult_1") == tokens(:adult_1) * atleast(:S_adult_1, param(:Smax_adult, 10_000))
    @test law(adult, "establish_adult_1") == tokens(:Z) * tokens(:adult_1)
    @test law(tad, "establish_tadpole_1") == tokens(:Z) * tokens(:tadpole_1) * below(:S_tad_1, param(:Smax_tadpole, 10_000))
    f = briggs_fullstage(; γ_adult = 1e-4, tad_slots = 3, adult_slots = 2)
    e = law(briggs_slot_block(f, :adult, 1), "establish_adult_1")
    # one transition for all three stages: Z × Σ wᵢ Xᵢ, weights relative to the fastest
    # stage (subadults meet 10 times as many zoospores as adults here)
    @test [pvalue(w) for (w, _) in e.terms] ≈ [0.1, 1.0, 1.0]
    @test [[f.species for f in fs] for (_, fs) in e.terms] == [[:Z, :adult_1], [:Z, :sub1_1], [:Z, :sub2_1]]

    # laws the Briggs model does not have, composed with no change to the package: a host whose
    # Bd death hazard rises with its load (Hill), and births limited by food (saturating)
    # and crowding (logistic), in two blocks that share the host species A
    host = Block(:host, [:A, :S, :D], [
        TransitionSpec(:die, [:A], [:D], 0.3, tokens(:A) * hill(:S, 100.0, 2.0))])
    births = Block(:births, [:A, :Q, :T], [
        TransitionSpec(:breed, [:A], [:A, :T], 4.0, tokens(:A) * saturating(:Q, 5.0) * logistic(:T, 50.0)),
        TransitionSpec(:eat, [:Q], [], 0.1, tokens(:Q) * atleast(:A, 1.0))])
    cn = CompiledNet([host, births])
    @test sort(cn.species) == [:A, :D, :Q, :S, :T]
    rhs! = petri_vectorfield(cn)
    for (A, S, Q, T) in ((10.0, 50.0, 8.0, 20.0), (3.0, 300.0, 1.0, 60.0), (0.0, 80.0, 4.0, 5.0))
        u = zeros(5)
        u[findfirst(==(:A), cn.species)], u[findfirst(==(:S), cn.species)] = A, S
        u[findfirst(==(:Q), cn.species)], u[findfirst(==(:T), cn.species)] = Q, T
        du = zero(u); rhs!(du, u, cn.k, 0.0)
        die = 0.3A * (S / 100)^2 / (1 + (S / 100)^2)
        breed = 4A * Q / (Q + 5) * max(0, 1 - T / 50)
        eat = 0.1Q * (A >= 1)
        @test du[findfirst(==(:D), cn.species)] ≈ die
        @test du[findfirst(==(:T), cn.species)] ≈ breed
        @test du[findfirst(==(:Q), cn.species)] ≈ -eat
        @test du[findfirst(==(:A), cn.species)] ≈ -die
    end
end

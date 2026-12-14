# 7. Parameters on the interface, and the composition tree as a nested wiring diagram:
#    rates and law constants are expressions in named parameters, shared by name across
#    blocks, so a net is evaluated at another setting without rebuilding it; and the
#    grouping of blocks is a tree of diagrams whose substitution (Catlab's `ocompose`)
#    gives back the flat diagram.

using Briggs2010, Catlab, Test
using Briggs2010: tokens
using Catlab.WiringDiagrams: nboxes, njunctions

@testset "7. parameters on the interface, and the composition tree" begin
    # parameters by name: the blocks' are the setting's (those its rates use)
    s = briggs_unstructured(; f = 0.2, γ = 1e-4, K = 5)
    blocks = briggs_blocks(s)
    P = parameter_values(blocks)
    @test P[:γ_frog] == 1e-4 && P[:f_frog] == 0.2 && P[:θZ] == 0.1
    @test all(P[x] == v for (x, v) in briggs_parameters(s) if haskey(P, x))
    # one parameter with two values in two blocks is refused, as two types are
    a = Briggs2010.Block(:a, [:X], [TransitionSpec(:a_die, [:X], [], param(:δ, 0.1))])
    b = Briggs2010.Block(:b, [:X], [TransitionSpec(:b_die, [:X], [], param(:δ, 0.2))])
    @test_throws ErrorException Briggs2010.compose([a, b])
    c = Briggs2010.Block(:c, [:X], [TransitionSpec(:c_die, [:X], [], 2 * param(:δ, 0.1))])
    cn = CompiledNet([a, c])
    @test parameter_values(cn) == Dict(:δ => 0.1)
    # one parameter, changed once, moves every rate that uses it
    @test sort(cn.k) ≈ [0.1, 0.2] && sort(with_parameters(cn, Dict(:δ => 0.5)).k) ≈ [0.5, 1.0]

    # a net at other parameter values is the net built there, array for array
    arrays(cn) = (cn.species, cn.transitions, cn.k, cn.kind, cn.inputs, cn.outputs, cn.reads, cn.consts, cn.phase)
    for (s1, s2) in ((briggs_unstructured(; f = 0.2, γ = 1e-4, K = 5), briggs_unstructured(; f = 0.6, γ = 3e-6, K = 5)),
                     (briggs_tadpole(; f = 0.05, γ_adult = 1e-6, K = 2, tadpole_slots = 3),
                      briggs_tadpole(; f = 0.4, γ_adult = 1e-8, K = 2, tadpole_slots = 3)),
                     # Fig. 4A and Fig. 4C: every γ, and the subadults' and tadpoles' Smax, differ
                     (briggs_fullstage(; γ_adult = 1e-6, tad_slots = 4, adult_slots = 3),
                      briggs_fullstage(; γ_adult = 1e-3, γ_sub = 1e-3, γ_tad = 1e-3, Smax_sub = 10_000.0,
                                       Smax_tad = 10_000.0, tad_slots = 4, adult_slots = 3)))
        at = briggs_at(BriggsNet(s1), s2)
        built = BriggsNet(s2)
        @test arrays(at.sm.cn) == arrays(built.sm.cn)
        @test at.sm.change == built.sm.change && at.setting == s2
    end
    # a net evaluated at other values remembers them: a later change of some parameters
    # starts from those values, not from the ones the net was composed at
    s1 = briggs_fullstage(; γ_adult = 1e-6, tad_slots = 4, adult_slots = 3)
    s2 = briggs_fullstage(; γ_adult = 1e-4, tad_slots = 4, adult_slots = 3)
    at2 = briggs_at(BriggsNet(s1), s2).sm.cn
    @test parameter_values(at2)[:γ_tad1] == 1e-2
    change = Dict(:ν_adult => 0.02, :ν_sub1 => 0.02, :ν_sub2 => 0.02)
    both = merge(Dict(x => v for (x, v) in briggs_parameters(s2) if haskey(parameter_values(at2), x)), change)
    @test arrays(with_parameters(at2, change)) == arrays(with_parameters(BriggsNet(s2).sm.cn, both))
    # only parameters move: another structure, or an unknown parameter, is refused
    bn = BriggsNet(briggs_unstructured(; f = 0.2, γ = 1e-4, K = 5))
    @test_throws ErrorException briggs_at(bn, briggs_unstructured(; f = 0.2, γ = 1e-4, K = 6))
    @test_throws ErrorException briggs_at(bn, briggs_unstructured(; f = 0.2, γ = 1e-4, K = 5, εZ = 10.0))
    @test_throws ErrorException with_parameters(bn.sm.cn, Dict(:γ_frogs => 1.0))
    # a rate constant reads as its parameters
    t = only(t for t in briggs_slot_block(s, :frog, 1).transitions if occursin("establish", string(t.name)))
    @test sprint(show, t.law.kexpr) == "ν_frog·γ_frog/V"

    # the composition tree: a nested diagram whose substitution is the flat diagram
    s = briggs_fullstage(; γ_adult = 1e-4, tad_slots = 9, adult_slots = 6)
    blocks = briggs_blocks(s)
    tree = composition_tree(blocks; batch = 4)
    @test leaves(tree) == blocks
    @test tree_depth(tree) == 2 && length(tree.children) == 4      # 16 blocks in 4 groups of 4
    flat = composition_diagram(blocks)
    nested = flat_diagram(tree)
    @test nboxes(nested) == nboxes(flat) && njunctions(nested) == njunctions(flat)
    @test is_isomorphic(nested, flat)
    # each group exposes exactly the species its blocks share with blocks outside it
    for g in tree.children
        inside = Set(s for b in leaves(g) for s in b.species)
        outside = Set(s for b in blocks if !(b in leaves(g)) for s in b.species)
        @test Set(g.ports) == intersect(inside, outside)
    end
    # composing along the tree gives the flat composite, and each block's map into it
    net, maps = Briggs2010.compose(tree; maps = true)
    cn_tree, cn_flat = CompiledNet(net, blocks, maps), CompiledNet(blocks)
    sig(c) = Set((c.transitions[t], c.kind[t], c.k[t], c.consts[t], c.species[c.inputs[t]], c.species[c.outputs[t]],
                  c.species[c.reads[t]]) for t in eachindex(c.transitions))
    @test sig(cn_tree) == sig(cn_flat)
end

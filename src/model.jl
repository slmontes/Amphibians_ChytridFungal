# Briggs, Knapp & Vredenburg (2010)'s stochastic models (their Figs. 3 and 4; SI Methods)
# as composed open Petri nets.
#
# Their model follows each frog's sporangia S and a shared zoospore pool Z through a
# 100-day summer, then applies a winter and a spring: overwinter survival (binomial with
# probability θ), reproduction (Poisson with mean R per adult) under a ceiling K, and, in
# the stage-structured variants, metamorphosis and ageing between stages. Here every part
# of that year is a transition of one composite net, built from one open Petri net per
# frog slot and composed with `oapply` (`compose_tree`). The year is a sequence of phases;
# each transition belongs to one phase (the prefix of its name, before "__") and fires only
# in it, so a phase is the composite with the other transitions' rate constants set to 0.
#
#   summer (100 days)   Briggs et al.'s Bd events on each frog; death at Smax (rate law
#                       X × atleast(S, Smax)), or for tadpoles a load capped at Smax (growth
#                       × below(S, Smax)); zoospore death μ; an external source εZ
#   winter (1)          each frog X → empty at rate −ln θ, so it survives with probability
#                       θ; each zoospore dies at rate −ln θZ (in the phase `decay`)
#   spring phases (1)   reproduction: each adult lays eggs (a count species) at rate R, so
#                       Poisson(R) of them; eggs fill empty slots (eggs + E → new frog, fast
#                       mass action) until eggs or slots run out, and the rest are lost: the
#                       ceiling K is the number of slots. Metamorphosis at rate −ln(1 − m),
#                       moving a tadpole to the metamorph count (its load is lost) and from
#                       there into an adult or subadult slot; ageing between year classes.
#   decay (1)           a dead frog's sporangia vanish (S + E → E, fast), before any new frog
#                       takes a slot. Until then they are inert: only a live frog sheds or
#                       is counted. (Removing them during the summer instead would hold the
#                       τ-leap steps to ~10⁻⁴ day while frogs die, for no change in the model.)
#
# Rates "fast" are `BRIGGS_FAST` per unit time over a phase of length 1, so they finish
# (a token is left with probability e^−50).

const BRIGGS_FAST = 50.0

"""Rate (per day) at which a frog whose load has reached its Smax dies: on average 2.4 hours
later. (Briggs et al. kill it at the end of their time step. A faster rate would make no
visible difference to the model, but when hundreds of frogs reach Smax together, as a
cohort of subadults does, τ-leaping would have to take steps of ~10⁻⁵ day so that none of
them dies twice in one step.)"""
const BRIGGS_KILL = 10.0

"""
    BriggsStage(name; γ, f, ν = 0.1, Smax = 10_000, dies = true, θ)

One host stage of Briggs et al.'s model: its zoospore encounter rate γ, establishment
fraction ν and self-reinfection fraction f, its maximum load Smax (at which it dies if
`dies`, or else at which its load is held, as for tadpoles), and its overwinter survival θ.
"""
Base.@kwdef struct BriggsStage
    name::Symbol
    γ::Float64
    f::Float64
    ν::Float64 = 0.1
    Smax::Float64 = 10_000.0
    dies::Bool = true
    θ::Float64
end

"""
    BriggsSetting(variant; stages, ...)

One of Briggs et al.'s model variants with its parameters. `variant` is `:unstructured`
(their Fig. 3A–D; `εZ > 0` for the external source), `:tadpole` (Fig. 3E–F) or
`:fullstage` (Fig. 4). `slots` gives the number of frog slots per line (`:frog`, or `:tad`
and `:adult`); in the unstructured model the frog slots are the ceiling K.
"""
Base.@kwdef struct BriggsSetting
    variant::Symbol
    stages::Vector{BriggsStage}
    η::Float64 = 17.5
    σ::Float64 = 0.2
    μ::Float64 = 1.0
    V::Float64 = 1.0
    θZ::Float64
    εZ::Float64 = 0.0
    R::Float64
    K::Int = 100
    m::Float64 = 0.5
    ω::Float64 = 1.0
    pF::Float64 = 1.0
    summer::Float64 = 100.0
    slots::Dict{Symbol,Int}
end

briggs_stage(s::BriggsSetting, name) = only(filter(g -> g.name == name, s.stages))

"""Fig. 3A–D: unstructured host model (Briggs et al. 2010, Fig. 3 legend)."""
briggs_unstructured(; f, γ, εZ = 0.0, K = 100) =
    BriggsSetting(; variant = :unstructured, θZ = 0.1, R = 4.0, K, εZ,
                  stages = [BriggsStage(; name = :frog, γ, f, θ = 0.9)],
                  slots = Dict(:frog => K))

"""Fig. 3E–F: model with a long-lived tadpole stage (γ_tadpole = 100 γ_adult; K = 100
adults, as in Fig. 3A, since the legend lists no other)."""
briggs_tadpole(; f, γ_adult, K = 100, tadpole_slots = 5_000) =
    BriggsSetting(; variant = :tadpole, θZ = 0.1, R = 40.0, K, m = 0.5,
                  stages = [BriggsStage(; name = :adult, γ = γ_adult, f, θ = 0.9),
                            BriggsStage(; name = :tadpole, γ = 100γ_adult, f, dies = false, θ = 0.2)],
                  slots = Dict(:adult => K, :tad => tadpole_slots))

"""Fig. 4: full R. muscosa/R. sierrae stage structure (Briggs et al. 2010, Fig. 4 legend)."""
briggs_fullstage(; γ_adult, γ_sub = 10γ_adult, γ_tad = 100γ_adult, Smax_adult = 10_000.0,
                 Smax_sub = 1_000.0, Smax_tad = 1_000.0, tad_slots = 6_500, adult_slots = 2_500) =
    BriggsSetting(; variant = :fullstage, θZ = 0.5, R = 100.0, K = 100, m = 0.5, ω = 0.9, pF = 0.25,
                  stages = [BriggsStage(; name = :adult, γ = γ_adult, f = 0.1, Smax = Smax_adult, θ = 0.9),
                            BriggsStage(; name = :sub1, γ = γ_sub, f = 0.1, Smax = Smax_sub, θ = 0.7),
                            BriggsStage(; name = :sub2, γ = γ_sub, f = 0.1, Smax = Smax_sub, θ = 0.7),
                            BriggsStage(; name = :tad1, γ = γ_tad, f = 0.1, Smax = Smax_tad, dies = false, θ = 0.7),
                            BriggsStage(; name = :tad2, γ = γ_tad, f = 0.1, Smax = Smax_tad, dies = false, θ = 0.7),
                            BriggsStage(; name = :tad3, γ = γ_tad, f = 0.1, Smax = Smax_tad, dies = false, θ = 0.7)],
                  slots = Dict(:tad => tad_slots, :adult => adult_slots))

# the stages living in each line of slots, and the phases of a year, in order
_briggs_lines(s::BriggsSetting) =
    s.variant == :unstructured ? Dict(:frog => [:frog]) :
    s.variant == :tadpole ? Dict(:adult => [:adult], :tad => [:tadpole]) :
    Dict(:adult => [:adult, :sub1, :sub2, :breeder], :tad => [:tad1, :tad2, :tad3])

"""
    Phase(name, duration, method; observed = false)

One phase of a year: the transitions whose phase is `name` fire, alone, for `duration`
days. `method` is `:tau` (adaptive τ-leaping, for phases that move millions of tokens:
the summer, and `decay`, zoospores dying over winter and dead frogs' loads vanishing) or
`:exact` (an SSA, for phases that move single frogs and counts, about 10⁴ events a year;
their laws must be mass action). The end of an `observed` phase is the year's
observation: its state is recorded, and a run may stop there.
"""
struct Phase
    name::Symbol
    duration::Float64
    method::Symbol
    observed::Bool
    function Phase(name, duration, method; observed::Bool = false)
        method in (:tau, :exact) || error("phase $name: method must be :tau or :exact")
        new(Symbol(name), float(duration), method, observed)
    end
end

"""
    briggs_year(s) -> Vector{Phase}

The year of setting `s`, in order: the summer (`s.summer` days, observed at its end),
then the winter and the spring's events, one day each. A year is the composition of its
phases' steps, each a stochastic map of the state (`simulate_briggs` applies them in
turn), so a year with other phases, or in another order, is another vector of `Phase`s.
"""
function briggs_year(s::BriggsSetting)
    order = Dict(
        :unstructured => [:summer, :winter, :decay, :lay, :place, :clean],
        :tadpole => [:summer, :winter, :lay, :metamorph, :decay, :recruit, :place, :clean],
        :fullstage => [:summer, :winter, :choose, :lay, :lay_end, :recruit, :lose, :age_sub,
                       :metamorph, :age_tad2, :meta_survive, :decay, :meta_place, :age_tad1,
                       :place, :clean])[s.variant]
    return [Phase(ph, ph == :summer ? s.summer : 1.0, ph in (:summer, :decay) ? :tau : :exact;
                  observed = ph == :summer) for ph in order]
end

briggs_species(stage, j) = Symbol(stage, "_", j)
_tr(phase, event, id) = Symbol(phase, "__", event, "_", id)

# --- the model as typed blocks ---------------------------------------------------------
#
# Every block is typed over `BRIGGS_TYPES`: its species are a zoospore pool, counts of eggs,
# metamorphs and open adult places, a slot's empty token and load, and frog tokens (one per
# stage); its events are the kinds of event of the year. A slot is the product
# (`stratify`) of the mechanism, which says once how each kind of event fires, with its
# line's structure, which says which stages the slot's frog passes through, what each
# does, and at which rates. The summer events of a slot whose frog may be at several
# stages are then lumped into one transition per event (`lump`): exact, and as small as
# a one-stage slot. Each line's slot is built once, named with "#" for the slot, and
# renamed for every slot.

"""The type net of Briggs et al.'s model: the types of its species and of its events."""
const BRIGGS_TYPES = type_net([:Pool, :Eggs, :Meta, :Places, :Empty, :Load, :Frog], [
    :decay => ((:Load, :Empty) => (:Empty,)),
    :establish => ((:Pool, :Frog) => (:Frog, :Load)),
    :uptake => ((:Pool, :Frog) => (:Frog,)),
    :reinfect => ((:Load, :Frog) => (:Load, :Load, :Frog)),
    :clear => ((:Load, :Frog) => (:Frog,)),
    :shed => ((:Load, :Frog) => (:Load, :Frog, :Pool)),
    :bd_die => ((:Frog, :Load) => (:Empty, :Load)),
    :bd_die_open => ((:Frog, :Load) => (:Empty, :Load, :Places)),
    :die => ((:Frog,) => (:Empty,)),
    :die_open => ((:Frog,) => (:Empty, :Places)),
    :lay => ((:Frog,) => (:Frog, :Eggs)),
    :hatch => ((:Eggs, :Empty) => (:Frog,)),
    :settle => ((:Meta, :Empty) => (:Frog,)),
    :metamorph => ((:Frog,) => (:Empty, :Meta)),
    :change => ((:Frog,) => (:Frog,)),
    :promote => ((:Frog, :Places) => (:Frog,)),
    :pool_die => ((:Pool,) => ()),
    :pool_source => (() => (:Pool,)),
    :eggs_lose => ((:Eggs,) => ()),
    :meta_lose => ((:Meta,) => ())])

const _BRIGGS_POOL_EVENTS = (:pool_die, :pool_source, :eggs_lose, :meta_lose)

"""
    briggs_mechanism() -> Block

How each kind of event of a frog slot fires: one species per type (`Z`, `eggs`, `meta`,
`open`, `E`, `S`, `X`) and one transition per event type, all at rate constant 1. Every
event is mass action except Bd death, whose rate is the frog's token alone (its trigger,
the load reaching Smax, is a factor of the stage).
"""
function briggs_mechanism()
    T = BRIGGS_TYPES
    name = Dict(:Pool => :Z, :Eggs => :eggs, :Meta => :meta, :Places => :open, :Empty => :E,
                :Load => :S, :Frog => :X)
    arcs(t, f, g) = [name[snames(T)[T[a, g]]] for a in incident(T, t, f)]
    ts = map(filter(t -> !(tnames(T)[t] in _BRIGGS_POOL_EVENTS), parts(T, :T))) do t
        e, ins, outs = tnames(T)[t], arcs(t, :it, :is), arcs(t, :ot, :os)
        e in (:bd_die, :bd_die_open) ? TransitionSpec(e, ins, outs, 1.0, tokens(:X); type = e) :
                                       TransitionSpec(e, ins, outs, 1.0; type = e)
    end
    return Block(:mechanism, collect(values(name)), ts; types = Dict(v => k for (k, v) in name))
end

# The structure of a slot of `line`, named with "#" for the slot: its species, its events
# in order with their types, rate constants and extra factors, and the groups to lump.
function _briggs_line(s::BriggsSetting, line::Symbol)
    j = "#"
    E, S = Symbol(:E_, line, :_, j), Symbol(:S_, line, :_, j)
    X(st) = briggs_species(st, j)
    F = BRIGGS_FAST
    ts, groups = TransitionSpec[], Pair{Symbol,Vector{Symbol}}[]
    # an event named phase__event_id, firing in `phase`
    evn(name, phase, type, ins, outs, k, e = RateExpr(1.0)) =
        push!(ts, TransitionSpec(name, ins, outs, k, e; type, phase))
    ev((phase, event, id), type, ins, outs, k, e = RateExpr(1.0)) =
        evn(_tr(phase, event, id), phase, type, ins, outs, k, e)
    # the parameters, by name: the setting's, and each stage's (γ_adult, Smax_tad1, ...)
    P = briggs_parameters(s)
    p(x) = param(x, P[x])
    ps(x, g) = p(Symbol(x, :_, g.name))
    η, σ, V = p(:η), p(:σ), p(:V)
    cap(g) = g.dies ? RateExpr(1.0) : below(S, ps(:Smax, g))      # a tadpole's load stops at its Smax
    # Briggs et al.'s summer events (each its own type): (event, inputs, outputs, rate constant, capped)
    summer(g, Xg) = [(:establish, (:Z, Xg), (Xg, S), ps(:ν, g) * ps(:γ, g) / V, true),
                     (:uptake, (:Z, Xg), (Xg,), one_minus(ps(:ν, g)) * ps(:γ, g) / V, false),
                     (:reinfect, (S, Xg), (S, S, Xg), η * ps(:ν, g) * ps(:f, g), true),
                     (:clear, (S, Xg), (Xg,), σ, false),
                     (:shed, (S, Xg), (S, Xg, :Z), η * one_minus(ps(:f, g)), false)]
    bd_die(g, open) = ev((:summer, :bd_die, Symbol(g.name, "_", j)), open ? :bd_die_open : :bd_die,
                         (X(g.name), S), open ? (E, S, :open) : (E, S), BRIGGS_KILL, atleast(S, ps(:Smax, g)))
    winter(g, open) = ev((:winter, :die, Symbol(g.name, "_", j)), open ? :die_open : :die,
                         (X(g.name),), open ? (E, :open) : (E,), neglog(ps(:θ, g)))
    one_stage(g) = (foreach(((e, i, o, k, c),) -> ev((:summer, e, Symbol(g.name, "_", j)), e, i, o, k,
                                                         c ? cap(g) : RateExpr(1.0)), summer(g, X(g.name)));
                    g.dies && bd_die(g, false); winter(g, false))
    # one transition per event and stage, lumped into one per event
    function staged(gs)
        for (n, e) in enumerate((:establish, :uptake, :reinfect, :clear, :shed))
            lumped = _tr(:summer, e, Symbol(line, "_", j))
            members = Symbol[]
            for g in gs
                (_, i, o, k, c) = summer(g, X(g.name))[n]
                push!(members, Symbol(lumped, "@", g.name))
                evn(last(members), :summer, e, i, o, k, c ? cap(g) : RateExpr(1.0))
            end
            push!(groups, lumped => members)
        end
    end
    v = s.variant
    ev((:decay, :decay, Symbol(line, :_, j)), :decay, (S, E), (E,), F)
    if v == :unstructured
        g = briggs_stage(s, :frog)
        one_stage(g)
        ev((:lay, :lay, Symbol(:frog_, j)), :lay, (X(:frog),), (X(:frog), :eggs), p(:R))
        ev((:place, :place, Symbol(:frog_, j)), :hatch, (:eggs, E), (X(:frog),), F)
        legs = [:Z, :eggs, E, S, X(:frog)]
    elseif v == :tadpole && line == :adult
        g = briggs_stage(s, :adult)
        one_stage(g)
        ev((:lay, :lay, Symbol(:adult_, j)), :lay, (X(:adult),), (X(:adult), :eggs), p(:R))
        ev((:recruit, :recruit, Symbol(:adult_, j)), :settle, (:meta, E), (X(:adult),), F)
        legs = [:Z, :eggs, :meta, E, S, X(:adult)]
    elseif v == :tadpole && line == :tad
        g = briggs_stage(s, :tadpole)
        one_stage(g)
        ev((:metamorph, :metamorph, Symbol(:tadpole_, j)), :metamorph, (X(:tadpole),), (E, :meta), neglog(one_minus(p(:m))))
        ev((:place, :place, Symbol(:tadpole_, j)), :hatch, (:eggs, E), (X(:tadpole),), F)
        legs = [:Z, :eggs, :meta, E, S, X(:tadpole)]
    elseif v == :fullstage && line == :adult
        gs = [briggs_stage(s, st) for st in (:adult, :sub1, :sub2)]
        staged(gs)
        for g in gs
            g.dies && bd_die(g, g.name == :adult)
            winter(g, g.name == :adult)
        end
        ev((:choose, :choose, Symbol(:adult_, j)), :change, (X(:adult),), (X(:breeder),), neglog(one_minus(p(:pF))))
        ev((:lay, :lay, Symbol(:breeder_, j)), :lay, (X(:breeder),), (X(:breeder), :eggs), p(:R))
        ev((:lay_end, :lay_end, Symbol(:breeder_, j)), :change, (X(:breeder),), (X(:adult),), F)
        ev((:recruit, :recruit, Symbol(:sub2_, j)), :promote, (X(:sub2), :open), (X(:adult),), F)
        ev((:lose, :lose, Symbol(:sub2_, j)), :die, (X(:sub2),), (E,), F)
        ev((:age_sub, :age, Symbol(:sub1_, j)), :change, (X(:sub1),), (X(:sub2),), F)
        ev((:meta_place, :place, Symbol(:sub1_, j)), :settle, (:meta, E), (X(:sub1),), F)
        legs = [:Z, :eggs, :meta, :open, E, S, X(:adult), X(:sub1), X(:sub2), X(:breeder)]
    elseif v == :fullstage && line == :tad
        gs = [briggs_stage(s, st) for st in (:tad1, :tad2, :tad3)]
        staged(gs)
        foreach(g -> winter(g, false), gs)
        ev((:metamorph, :metamorph, Symbol(:tad2_, j)), :metamorph, (X(:tad2),), (E, :meta), neglog(one_minus(p(:m))))
        ev((:metamorph, :metamorph, Symbol(:tad3_, j)), :metamorph, (X(:tad3),), (E, :meta), F)
        ev((:age_tad2, :age, Symbol(:tad2_, j)), :change, (X(:tad2),), (X(:tad3),), F)
        ev((:age_tad1, :age, Symbol(:tad1_, j)), :change, (X(:tad1),), (X(:tad2),), F)
        ev((:place, :place, Symbol(:tad1_, j)), :hatch, (:eggs, E), (X(:tad1),), F)
        legs = [:Z, :eggs, :meta, E, S, X(:tad1), X(:tad2), X(:tad3)]
    else
        error("no line $line in variant $v")
    end
    ty = Dict(:Z => :Pool, :eggs => :Eggs, :meta => :Meta, :open => :Places, E => :Empty, S => :Load)
    types = Dict(x => get(ty, x, :Frog) for x in legs)
    return Block(Symbol(:slot_, line, :_, j), legs, ts; types), groups
end

"""
    briggs_line_structure(s, line) -> Block

The structure of a slot of `line` in setting `s`, named with "#" for the slot: the
stages its frog passes through, each stage's events with their types, rate constants and
extra factors (a cap on the load, the Bd death threshold), before the mechanism is
multiplied in.
"""
briggs_line_structure(s::BriggsSetting, line::Symbol) = first(_briggs_line(s, line))

"""
    briggs_slot_template(s, line) -> Block

A slot of `line`, named with "#" for the slot: the mechanism multiplied by the line's
structure (`stratify`), its stage-structured summer events lumped.
"""
function briggs_slot_template(s::BriggsSetting, line::Symbol)
    str, groups = _briggs_line(s, line)
    return lump(stratify(briggs_mechanism(), str, BRIGGS_TYPES), groups)
end

_slot(template, line, j) = rename(template, x -> Symbol(replace(string(x), "#" => string(j)));
                                  name = Symbol(:slot_, line, :_, j))

"""
    briggs_slot_block(s, line, j) -> Block

Slot `j` of `line` in setting `s`: every event of the frog it holds, through the year.
Legs: the slot's empty, sporangia and stage species, the zoospores and the count species
(eggs, metamorphs, open adult places) its events use.
"""
briggs_slot_block(s::BriggsSetting, line::Symbol, j::Integer) = _slot(briggs_slot_template(s, line), line, j)

"""The zoospore pool and the count species: zoospore death (summer μ, winter −ln θZ), the
external source εZ, and the loss of eggs and metamorphs left over in spring."""
function briggs_pool_block(s::BriggsSetting)
    P = briggs_parameters(s)
    p(x) = param(x, P[x])
    ts = [TransitionSpec(_tr(:summer, :die, :Z), (:Z,), (), p(:μ); type = :pool_die, phase = :summer),
          TransitionSpec(_tr(:decay, :die, :Z), (:Z,), (), neglog(p(:θZ)); type = :pool_die, phase = :decay),
          TransitionSpec(_tr(:clean, :lose, :eggs), (:eggs,), (), BRIGGS_FAST; type = :eggs_lose, phase = :clean)]
    s.εZ > 0 && push!(ts, TransitionSpec(_tr(:summer, :source, :Z), (), (:Z,), p(:εZ); type = :pool_source, phase = :summer))
    legs = [:Z, :eggs]
    if s.variant != :unstructured
        ph = s.variant == :tadpole ? :place : :age_tad1
        push!(ts, TransitionSpec(_tr(ph, :lose, :meta), (:meta,), (), BRIGGS_FAST; type = :meta_lose, phase = ph))
        s.variant == :fullstage &&
            push!(ts, TransitionSpec(_tr(:meta_survive, :die, :meta), (:meta,), (), neglog(p(:ω)); type = :meta_lose, phase = :meta_survive))
        push!(legs, :meta)
    end
    ty = Dict(:Z => :Pool, :eggs => :Eggs, :meta => :Meta)
    b = Block(:pool, legs, ts; types = Dict(x => ty[x] for x in legs))
    typing(b, BRIGGS_TYPES)
    return b
end

"""All blocks of setting `s`: one per slot (each line's slot built once and renamed),
then the pool."""
function briggs_blocks(s::BriggsSetting)
    lines = sort(collect(keys(s.slots)))
    templates = Dict(line => briggs_slot_template(s, line) for line in lines)
    return vcat([_slot(templates[line], line, j) for line in lines for j in 1:s.slots[line]],
                [briggs_pool_block(s)])
end

"""
    BriggsNet(s; batch = 16)

The composite of setting `s`'s blocks (`compose_tree`), compiled, with the phase of each
transition. Its rates are expressions in the setting's parameters, so
[`briggs_at`](@ref) gives the net of another setting of the same structure without
rebuilding it: one composite serves a whole parameter grid.
"""
struct BriggsNet
    setting::BriggsSetting
    sm::StochasticModel
    phase::Vector{Symbol}
    idx::Dict{Symbol,Int}
end

function BriggsNet(s::BriggsSetting; batch::Integer = 16)
    blocks = briggs_blocks(s)
    sm = StochasticModel(blocks; tree = true, batch)
    _check_year(sm.cn, briggs_year(s))
    return BriggsNet(s, sm, sm.cn.phase, Dict(x => i for (i, x) in enumerate(sm.cn.species)))
end

# every transition fires in a phase of the year, and those of exact phases by mass action
function _check_year(cn::CompiledNet, year)
    byname = Dict(ph.name => ph for ph in year)
    length(byname) == length(year) || error("a phase appears twice in the year")
    for (i, ph) in enumerate(cn.phase)
        haskey(byname, ph) || error("$(cn.transitions[i]): its phase $ph is not in the year")
        byname[ph].method == :exact && cn.kind[i] != MASS &&
            error("$(cn.transitions[i]): a transition of an exact phase must be mass action")
    end
end

"""
    briggs_compiled(bn) -> NamedTuple
    BriggsNet(compiled)

What a simulation needs of `bn`: its setting, species, transitions with their laws and
arcs, and phases, as plain arrays, without the Catlab composite. Save it with
Serialization after composing, and rebuild the `BriggsNet` from it in a fresh Julia
process: composing a large landscape leaves gigabytes of memory behind (a 228,000-
transition composite left a 24 GB footprint on an 18 GB machine), which a simulation run
in the same process then has to swap.
"""
function briggs_compiled(bn::BriggsNet)
    cn = bn.sm.cn
    return (setting = bn.setting, species = cn.species, transitions = cn.transitions, k = cn.k,
            kind = cn.kind, inputs = cn.inputs, outputs = cn.outputs, reads = cn.reads,
            consts = cn.consts, phase = cn.phase, kexpr = cn.kexpr, cexprs = cn.cexprs)
end

function BriggsNet(c::NamedTuple)
    cn = CompiledNet(ChytridNet(), Block[], c.species, c.transitions, c.k, c.kind, c.inputs,
                      c.outputs, c.reads, c.consts, c.phase, c.kexpr, c.cexprs)
    return BriggsNet(c.setting, StochasticModel(cn), c.phase,
                     Dict(x => i for (i, x) in enumerate(c.species)))
end

"""
    briggs_parameters(s) -> Dict

The parameters of setting `s` by name: `η`, `σ`, `μ`, `V`, `θZ`, `εZ`, `R`, `m`, `ω`,
`pF`, and for each stage `γ_stage`, `ν_stage`, `f_stage`, `Smax_stage` and `θ_stage`.
"""
function briggs_parameters(s::BriggsSetting)
    P = Dict{Symbol,Float64}(:η => s.η, :σ => s.σ, :μ => s.μ, :V => s.V, :θZ => s.θZ, :εZ => s.εZ,
                             :R => s.R, :m => s.m, :ω => s.ω, :pF => s.pF)
    for g in s.stages, (x, v) in ((:γ, g.γ), (:ν, g.ν), (:f, g.f), (:Smax, g.Smax), (:θ, g.θ))
        P[Symbol(x, :_, g.name)] = v
    end
    return P
end

# what a setting fixes about the structure of its composite, rather than its parameters
_structure(s::BriggsSetting) = (s.variant, s.slots, [(g.name, g.dies) for g in s.stages], s.εZ > 0)

"""
    briggs_at(bn, s) -> BriggsNet

The net of setting `s`, from `bn`, the net of another setting of the same structure
(variant, slots, stages, whether there is an external source): every rate and law
constant evaluated at `s`'s parameters ([`with_parameters`](@ref)), with no block rebuilt.
"""
function briggs_at(bn::BriggsNet, s::BriggsSetting)
    _structure(s) == _structure(bn.setting) ||
        error("briggs_at: setting $(s.variant) has another structure than the net's; build a new BriggsNet")
    cn = bn.sm.cn
    known = parameter_values(cn)
    P = Dict(x => v for (x, v) in briggs_parameters(s) if haskey(known, x))
    sm = StochasticModel(with_parameters(cn, P), bn.sm.reactants, bn.sm.change)
    return BriggsNet(s, sm, bn.phase, bn.idx)
end

"""Indices of the stage species `st` (all slots) and of their slots' sporangia."""
function briggs_stage_indices(bn::BriggsNet, st::Symbol)
    line = only(l for (l, sts) in _briggs_lines(bn.setting) if st in sts)
    n = bn.setting.slots[line]
    return [bn.idx[briggs_species(st, j)] for j in 1:n], [bn.idx[Symbol(:S_, line, :_, j)] for j in 1:n]
end

"""
    briggs_state(bn; counts, infected = nothing, S0 = 10)

A state at the start of a summer: `counts` (stage => number) uninfected frogs in
consecutive slots, the rest of each line empty, no zoospores; `infected = stage` gives
the first frog of that stage `S0` sporangia.
"""
function briggs_state(bn::BriggsNet; counts, infected = nothing, S0 = 10)
    s = bn.setting
    u = zeros(length(bn.sm.cn.species))
    for (line, sts) in _briggs_lines(s)
        j = 0
        for st in sts, _ in 1:get(counts, st, 0)
            j += 1
            j <= s.slots[line] || error("more $line frogs than slots")
            u[bn.idx[briggs_species(st, j)]] = 1
            st == infected && u[bn.idx[Symbol(:S_, line, :_, j)]] == 0 && (u[bn.idx[Symbol(:S_, line, :_, j)]] = S0; infected = nothing)
        end
        for i in j+1:s.slots[line]
            u[bn.idx[Symbol(:E_, line, :_, i)]] = 1
        end
    end
    s.variant == :fullstage && (u[bn.idx[:open]] = s.K - get(counts, :adult, 0))
    return u
end

"""Frogs alive, and Bd present (zoospores, or sporangia on a live frog), in state `u`."""
function briggs_status(bn::BriggsNet, u)
    alive, load = 0.0, u[bn.idx[:Z]]
    for sts in values(_briggs_lines(bn.setting)), st in sts
        X, S = briggs_stage_indices(bn, st)
        for (x, y) in zip(X, S)
            alive += u[x]
            load += u[x] * u[y]
        end
    end
    return alive > 0, load > 0
end

"""
    simulate_briggs(bn, u0; years, year = briggs_year(bn.setting), seed = 1, epsilon = 0.01,
                    daily = Int[], stop = true, parameters = nothing, pulse = nothing)
        -> (years, starts, summers, u)

Run `years` years from `u0` (the start of a year). A year is the composition of its
phases' steps (`year`, a vector of [`Phase`](@ref)s): each phase is the composite with only
that phase's transitions, run for its duration, by adaptive τ-leaping or exactly, by a
JumpProcesses SSA (`aggregator`, by default `Direct`: aggregators with a dependency graph,
such as `DirectCR`, are slower here, because every placement of an egg shares the egg count
with every other, which makes the graph quadratic in the slots). Returns the states at
the end of each year's observed phase, the summer (`years`), and at the start of each
year (`starts`), the daily states of the observed phase in the years in `daily`, and the
final state `u` (the start of the next year). With `stop`, the run ends early once frogs
or Bd are gone (Bd cannot return without an external source; frogs cannot return).

Management over time: `parameters(y)`, if given, is a `Dict` of the parameters (by name)
that differ from the net's in year `y` (empty for none), and the year runs on the net at
those values (`with_parameters`, built once per distinct set); `pulse(y, u, rng)`, if
given, edits the state `u` in place at the start of year `y`. Without them a run is the
same, draw for draw, as before they existed.
"""
function simulate_briggs(bn::BriggsNet, u0::AbstractVector; years::Integer, year = briggs_year(bn.setting),
                         seed::Integer = 1, epsilon = 0.01, daily = Int[],
                         stop::Bool = true, rng = Xoshiro(seed), aggregator = Direct(),
                         verbose::Bool = false, parameters = nothing, pulse = nothing)
    cn = bn.sm.cn
    _check_year(cn, year)
    # the phase steps of each parameter set used, built once
    cache = Dict{Any,Dict{Symbol,Any}}()
    steps(P) = get!(cache, P) do
        b = (P === nothing || isempty(P)) ? bn :
            BriggsNet(bn.setting, StochasticModel(with_parameters(cn, P), bn.sm.reactants, bn.sm.change), bn.phase, bn.idx)
        Dict{Symbol,Any}(ph.name => _phase_step(b, ph, aggregator, epsilon) for ph in year)
    end
    u = float.(collect(u0))
    starts, ends, summers = Vector{Vector{Float64}}(), Vector{Vector{Float64}}(), Dict{Int,Any}()
    for y in 1:years
        pulse === nothing || pulse(y, u, rng)
        push!(starts, copy(u))
        step = steps(parameters === nothing ? nothing : parameters(y))
        for ph in year
            tph = time()
            # τ-leaping keeps every step unless given a save time strictly inside the
            # span; one at mid-phase (plus the end) keeps two states
            save = ph.observed && y in daily ? (0.0:1.0:ph.duration) : [ph.duration / 2, ph.duration]
            sol = step[ph.name](u, rng, save)
            verbose && (println("year $y, $(ph.name): $(round(time() - tph; digits = 1)) s"); flush(stdout))
            ph.observed && y in daily && (summers[y] = (t = sol.t, u = sol.u))
            u = copy(sol.u[end])
            if ph.observed
                push!(ends, copy(u))
                frogs, bd = briggs_status(bn, u)
                stop && (!frogs || (!bd && bn.setting.εZ == 0)) && return (years = ends, starts, summers, u)
            end
        end
    end
    return (years = ends, starts, summers, u)
end

# One phase as a step of the state: a function (u, rng, save) -> solution that runs the
# phase's transitions alone for its duration.
function _phase_step(bn::BriggsNet, ph::Phase, aggregator, epsilon)
    cn, a = bn.sm.cn, findall(==(ph.name), bn.sm.cn.phase)
    if ph.method == :tau
        sm = StochasticModel(_subnet(cn, a))
        return (u, rng, save) -> solve(stochastic_problem(sm, u; tspan = (0.0, ph.duration), rng),
                                       SimpleExplicitTauLeaping(; epsilon); saveat = save)
    end
    jumps = MassActionJump(cn.k[a], bn.sm.reactants[a], bn.sm.change[a]; scale_rates = false)
    # alias_jump = true: SSAStepper's default aliases the problem's RNG only on thread 1
    # and elsewhere draws from a copy that never advances, so phases would repeat random
    # numbers and runs would depend on the thread
    return (u, rng, save) -> solve(JumpProblem(DiscreteProblem(u, (0.0, ph.duration)), aggregator, jumps;
                                               rng, save_positions = (false, false)),
                                   SSAStepper(); alias_jump = true)
end

# Typed blocks, stratification and exact lumping.
#
# A type net is a small Petri net whose species are kinds of species (a frog token, a
# load, the zoospore pool) and whose transitions are kinds of events (infection, death).
# A block is typed by giving each species and each transition its type; the typing must
# be a morphism of Petri nets into the type net (every arc of an event goes to a species
# of the type the event's arc expects), which Catlab checks by `homomorphism`. Composition
# of typed blocks glues only species of one type (`_check_types`, src/petri.jl).
#
# Stratification multiplies two typed blocks over their type net: the product has a
# species for every pair of species of one type, and a transition for every pair of
# transitions of one type, with the arcs that agree (Catlab's `pullback` in the category
# of Petri nets). Here the two factors play different roles. The mechanism block says how
# each kind of event fires: its rate law, written once. The structure block says which
# stages exist, what they do and with which parameters: its laws are a rate constant and
# any extra factors, such as a stage's cap on its load, and its phase of the year. A
# product transition fires in the structure transition's phase, at the
# product of the two constants, times the mechanism's law times the structure's factors,
# each carried along its arcs into the product.
#
# Lumping merges transitions of a block into one whose law is the sum of theirs. Where
# they differ only in catalysts (species they read and give back, such as the token of
# the stage a frog is at), the merged transition has their common arcs and changes the
# state exactly as each of them does, at their summed rate: the same process, as an ODE
# and as a jump process (the sum of independent Poisson counts is Poisson). It keeps a
# stage-structured slot as small as one stage's. Lumped transitions are no longer typed.

"""
    type_net(species_types, events) -> LabelledPetriNet

A type net: one species per species type, and one transition per event `name =>
(input types => output types)`.
"""
function type_net(species_types, events)
    T = LabelledPetriNet()
    for s in species_types
        add_species!(T; sname = Symbol(s))
    end
    idx(s) = findfirst(==(Symbol(s)), snames(T))
    for (name, (ins, outs)) in events
        t = add_transition!(T; tname = Symbol(name))
        foreach(s -> add_input!(T, t, idx(s)), ins)
        foreach(s -> add_output!(T, t, idx(s)), outs)
    end
    return T
end

# the block as an unlabelled Petri net, in its own order of species, transitions and arcs
function _petri(b::Block)
    p = PetriNet(length(b.species))
    sidx = Dict(s => i for (i, s) in enumerate(b.species))
    for t in b.transitions
        ti = add_transition!(p)
        foreach(s -> add_input!(p, ti, sidx[s]), t.inputs)
        foreach(s -> add_output!(p, ti, sidx[s]), t.outputs)
    end
    return p
end

"""
    typing(b, T) -> ACSetTransformation

The typing of block `b` as a morphism of Petri nets into the type net `T`, found by
Catlab from the types of `b`'s species and transitions; an error names the transitions
whose arcs do not fit their event's.
"""
function typing(b::Block, T::LabelledPetriNet)
    isempty(b.types) && error("$(b.name) is not typed")
    sty = [findfirst(==(b.types[s]), snames(T)) for s in b.species]
    tty = [findfirst(==(t.type), tnames(T)) for t in b.transitions]
    any(isnothing, sty) && error("$(b.name): a species type is not in the type net")
    any(isnothing, tty) && error("$(b.name): transitions $([t.name for (t, x) in zip(b.transitions, tty) if x === nothing]) have no event type in the type net")
    # arcs: the k-th arc of a type on a transition goes to its event's k-th arc of that
    # type, so the typing is one-to-one on each transition's arcs (a Petri net morphism
    # need not be, and one that sends two arcs to one would double them in a product)
    p, pT = _petri(b), PetriNet(T)
    function arcmap(f, g)
        map(parts(p, f == :it ? :I : :O)) do a
            t = p[a, f]
            mine = [x for x in incident(p, t, f) if sty[p[x, g]] == sty[p[a, g]]]
            theirs = [x for x in incident(pT, tty[t], f) if pT[x, g] == sty[p[a, g]]]
            length(mine) == length(theirs) || return 0
            theirs[findfirst(==(a), mine)]
        end
    end
    I, O = arcmap(:it, :is), arcmap(:ot, :os)
    ok = all(>(0), I) && all(>(0), O) &&
         [length(incident(p, t, :it)) for t in parts(p, :T)] == [length(incident(pT, e, :it)) for e in tty] &&
         [length(incident(p, t, :ot)) for t in parts(p, :T)] == [length(incident(pT, e, :ot)) for e in tty]
    h = ok ? ACSetTransformation(p, pT; S = sty, T = tty, I = I, O = O) : nothing
    if h === nothing || !is_natural(h)
        arcs(t, f) = sort([b.types[s] for s in f(t)])
        tarcs(e, f, g) = sort(snames(T)[T[incident(T, e, f), g]])
        bad = [t.name for (t, e) in zip(b.transitions, tty)
               if arcs(t, x -> x.inputs) != tarcs(e, :it, :is) || arcs(t, x -> x.outputs) != tarcs(e, :ot, :os)]
        error("$(b.name): the arcs of $bad do not fit their event types")
    end
    return h
end

"""
    stratify(mechanism, structure, T; name) -> Block

The product of two blocks typed over `T` (a pullback of Petri nets): a species for each
pair of species of one type, a transition for each pair of transitions of one type. A
pair is named after its `structure` part when that is the only one of its type in
`mechanism`, else `m_s`. A product transition fires at `k_m k_s × law_m × law_s`, each
law carried along the arcs of its transition (so a law may read only species on its
transition's arcs).
"""
function stratify(mech::Block, str::Block, T::LabelledPetriNet; name = str.name)
    fM, fS = typing(mech, T), typing(str, T)
    pb = pullback[ACSetCategory(PetriNet())](fM, fS)
    P, (πM, πS) = ob(pb), legs(pb)
    pM, pS = dom(fM), dom(fS)
    # names: by the structure's part when the mechanism has one part of that type
    single(ty, f) = count(==(ty), f) == 1
    mty_s = [mech.types[s] for s in mech.species]
    mty_t = [t.type for t in mech.transitions]
    function sname(p)
        m, s = πM[:S](p), πS[:S](p)
        single(str.types[str.species[s]], mty_s) ? str.species[s] : Symbol(mech.species[m], :_, str.species[s])
    end
    function tname(p)
        m, s = πM[:T](p), πS[:T](p)
        single(str.transitions[s].type, mty_t) ? str.transitions[s].name :
            Symbol(mech.transitions[m].name, :_, str.transitions[s].name)
    end
    sp = sort(collect(parts(P, :S)); by = p -> (πS[:S](p), πM[:S](p)))
    tp = sort(collect(parts(P, :T)); by = p -> (πS[:T](p), πM[:T](p)))
    species = sname.(sp)
    allunique(species) || error("stratify: product species names collide")
    types = Dict(sname(p) => mech.types[mech.species[πM[:S](p)]] for p in sp)
    ts = map(tp) do p
        m, s = πM[:T](p), πS[:T](p)
        tm, ts_ = mech.transitions[m], str.transitions[s]
        # the product's arcs, in the order of the structure transition's arcs
        pin, pout = incident(P, p, :it), incident(P, p, :ot)
        sin, sout = incident(pS, s, :it), incident(pS, s, :ot)
        pin = sort(pin; by = q -> findfirst(==(πS[:I](q)), sin))
        pout = sort(pout; by = q -> findfirst(==(πS[:O](q)), sout))
        ins, outs = [sname(P[q, :is]) for q in pin], [sname(P[q, :os]) for q in pout]
        # a factor's species, carried along the arc it sits on (inputs first)
        function along(t, net, π, k, x)
            a = findfirst(==(x), t.inputs)
            if a !== nothing
                arc = incident(net, k, :it)[a]
                return sname(P[only(q for q in pin if π[:I](q) == arc), :is])
            end
            a = findfirst(==(x), t.outputs)
            a === nothing && error("$(t.name): its law reads $x, which is not on its arcs")
            arc = incident(net, k, :ot)[a]
            return sname(P[only(q for q in pout if π[:O](q) == arc), :os])
        end
        e = substitute(rate_expr(tm), x -> along(tm, pM, πM, m, x)) *
            substitute(rate_expr(ts_), x -> along(ts_, pS, πS, s, x))
        TransitionSpec(tname(p), ins, outs, tm.law.kexpr * ts_.law.kexpr, e; type = tm.type, phase = ts_.phase)
    end
    return Block(name, species, ts; types)
end

# multiset difference a − b
function _minus(a, b)
    r = copy(a)
    for x in b
        i = findfirst(==(x), r)
        i === nothing && return nothing
        deleteat!(r, i)
    end
    return r
end
_common(vs) = reduce((a, b) -> [x for x in unique(a) for _ in 1:min(count(==(x), a), count(==(x), b))], vs)

"""
    lump(b, groups) -> Block

`b` with each group `name => members` of its transitions merged into one transition
`name`, at the place of the first member. The merged transition has the members' common
arcs, rate constant the largest of theirs, and law Σᵢ (kᵢ/k) lawᵢ (expressions in the
members' parameters, so they follow them); each member must
differ from it only by catalysts (species it reads and gives back), so that the merged
transition changes the state as each member does, at their summed rate.
"""
function lump(b::Block, groups)
    byname = Dict(t.name => t for t in b.transitions)
    first_of = Dict(first(ms) => name for (name, ms) in groups)
    merged = Set(m for (_, ms) in groups for m in ms)
    ts = TransitionSpec[]
    for t in b.transitions
        if haskey(first_of, t.name)
            name = first_of[t.name]
            ms = [byname[m] for m in Dict(groups)[name]]
            ins, outs = _common([m.inputs for m in ms]), _common([m.outputs for m in ms])
            for m in ms
                cin, cout = _minus(m.inputs, ins), _minus(m.outputs, outs)
                (cin !== nothing && cout !== nothing && sort(cin) == sort(cout)) ||
                    error("lump $name: $(m.name) differs from the others by more than catalysts")
            end
            c = [m.law.kexpr for m in ms]                 # the members' rate constants
            k = pmax(c)
            e = reduce(+, [relative(c[i], k) * rate_expr(m) for (i, m) in enumerate(ms)])
            phase = only(unique(m.phase for m in ms))
            push!(ts, TransitionSpec(name, ins, outs, k, e; phase))
        elseif !(t.name in merged)
            push!(ts, t)
        end
    end
    return Block(b.name, b.species, ts; types = b.types)
end

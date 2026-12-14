# Building blocks as open Petri nets (AlgebraicPetri.jl), and their composition.
#
# Each block is a small open Petri net whose legs are its species. Every transition
# carries its rate law as a property (`RateLaw`), so the laws travel through composition
# with the transitions. A composite is computed by `oapply` (a colimit of structured
# cospans) along an undirected wiring diagram (UWD): species that share a junction are
# identified, and transitions, with their laws, are kept as they are. With labelled nets a
# junction can only join species of the same name, so the wiring diagram is determined by
# the species names; what composition adds is that the structure is explicit, drawable and
# checked.
#
# The model is read from the composite alone (`CompiledNet`): stoichiometry from the arcs,
# and each transition's rate from its own law. A law may read only species of its own
# block (checked when the block is built), so the vector field of the composite is the sum
# of the blocks' vector fields. A law is either mass action or an expression composed
# from a few generic factors (`RateExpr`, src/factors.jl), such as a threshold on a load.
# Read with plain mass action (AlgebraicPetri's `vectorfield`), the same arcs would give
# different equations.

using AlgebraicPetri
using Catlab
using Catlab.WiringDiagrams: UntypedRelationDiagram, add_junctions!, add_box!, set_junction!,
                             ports

# Rate-law kinds. The values are stored in the cached composites (scripts/cache/), so
# they must not change.
const MASS, FACTORS = 0, 1
const LAW_KINDS = Dict(
    MASS => "mass action: k × product of inputs",
    FACTORS => "k × a rate expression composed from generic factors (src/factors.jl)")

# The rate law of one transition: kind, rate constant k, and for a factor law the species
# it reads (by name, among the species of its own block) and its expression flattened into
# numbers (src/factors.jl). The rate constant is an expression in named parameters
# (`kexpr`, src/parameters.jl), and so may be any of the law's numbers (`cexprs`: position
# in `consts` => expression); `k` and `consts` hold their current values.
struct RateLaw
    kind::Int
    k::Float64
    reads::Vector{Symbol}
    consts::Vector{Float64}
    kexpr::ParamExpr
    cexprs::Vector{Pair{Int,ParamExpr}}
end
Base.:(==)(a::RateLaw, b::RateLaw) =
    a.kind == b.kind && a.k == b.k && a.reads == b.reads && a.consts == b.consts &&
    a.kexpr == b.kexpr && a.cexprs == b.cexprs
Base.hash(a::RateLaw, h::UInt) = hash((a.kind, a.k, a.reads, a.consts, a.kexpr, a.cexprs), h)

# the parameters of a law, with their current values
function parameter_values(law::RateLaw, into = Dict{Symbol,Float64}())
    parameter_values(law.kexpr, into)
    foreach(((_, e),) -> parameter_values(e, into), law.cexprs)
    return into
end

"""Species and transition property type of the nets here: a `RateLaw` on every
transition, `nothing` on species."""
const NetProp = Union{Nothing,RateLaw}
const ChytridNet = PropertyLabelledPetriNet{NetProp}

# One transition of a building block: name, inputs, outputs (species names, local to the
# block), its law, its event type in a type net (`:untyped` if none; src/typed.jl), and
# the phase of the year in which it fires (`:any` if not given).
struct TransitionSpec
    name::Symbol
    inputs::Vector{Symbol}
    outputs::Vector{Symbol}
    law::RateLaw
    type::Symbol
    phase::Symbol
    function TransitionSpec(name, ins, outs, k, kind = MASS, reads = Symbol[], consts = Float64[];
                            type = :untyped, phase = :any, cexprs = Pair{Int,ParamExpr}[])
        ins, outs, reads = collect(Symbol, ins), collect(Symbol, outs), collect(Symbol, reads)
        kind in (MASS, FACTORS) || error("$name: unknown rate-law kind $kind")
        kind == MASS && !isempty(reads) && error("$name: mass action reads its inputs; give no reads")
        kexpr = k isa ParamExpr ? k : pconst(k)
        consts = collect(Float64, consts)
        cexprs = collect(Pair{Int,ParamExpr}, cexprs)
        for (i, e) in cexprs
            consts[i] = pvalue(e)
        end
        new(Symbol(name), ins, outs, RateLaw(kind, pvalue(kexpr), reads, consts, kexpr, cexprs),
            Symbol(type), Symbol(phase))
    end
end

"""A building block: an open Petri net with one leg per species, and its rate laws. Its
species names are local to it: its laws read them, and a block renamed with
[`rename`](@ref) keeps its laws. `types`, if given, types every species in a type net
(src/typed.jl); composition then glues only species of the same type."""
struct Block
    name::Symbol
    species::Vector{Symbol}
    transitions::Vector{TransitionSpec}
    types::Dict{Symbol,Symbol}
    function Block(name, species, transitions; types = Dict{Symbol,Symbol}())
        species = collect(Symbol, species)
        allunique(species) || error("$name: a species is listed twice")
        for t in transitions
            all(in(species), vcat(t.inputs, t.outputs)) ||
                error("$name: transition $(t.name) has an arc to a species outside the block")
            all(in(species), t.law.reads) ||
                error("$name: the law of $(t.name) reads a species outside the block")
        end
        types = Dict{Symbol,Symbol}(types)
        isempty(types) || Set(keys(types)) == Set(species) ||
            error("$name: a typed block must type every species, and only its species")
        new(Symbol(name), species, collect(TransitionSpec, transitions), types)
    end
end

"""
    rename(b, f; name = b.name) -> Block

`b` with every species and transition name `x` replaced by `f(x)`, its laws included: the
same block under other names (an isomorphism of open nets).
"""
function rename(b::Block, f; name = b.name)
    ts = [TransitionSpec(f(t.name), f.(t.inputs), f.(t.outputs), t.law.kexpr, t.law.kind, f.(t.law.reads),
                         t.law.consts; type = t.type, phase = t.phase, cexprs = t.law.cexprs) for t in b.transitions]
    return Block(name, f.(b.species), ts; types = Dict(f(s) => ty for (s, ty) in b.types))
end

"""The block as an open Petri net with one leg per species, its laws as transition
properties."""
function open_net(b::Block)
    pn = ChytridNet()
    for s in b.species
        add_part!(pn, :S; sname = s, sprop = nothing)
    end
    for t in b.transitions
        ti = add_part!(pn, :T; tname = t.name, tprop = t.law)
        for s in t.inputs
            add_part!(pn, :I; it = ti, is = findfirst(==(s), b.species))
        end
        for s in t.outputs
            add_part!(pn, :O; ot = ti, os = findfirst(==(s), b.species))
        end
    end
    return Open(pn, [[s] for s in b.species]...)
end

# A UWD with one box per (name, ports) pair and one junction per distinct species name.
# Species named in `outer` also get an outer port, in that order.
function _diagram(boxes; outer = Symbol[])
    names = unique(reduce(vcat, [ports for (_, ports) in boxes]))
    jidx = Dict(n => i for (i, n) in enumerate(names))
    d = UntypedRelationDiagram{Symbol,Symbol}(length(outer))
    add_junctions!(d, length(names); variable = names)
    for (k, s) in enumerate(outer)
        set_junction!(d, k, jidx[s]; outer = true)
    end
    for (name, species) in boxes
        box = add_box!(d, length(species); name)
        for (k, s) in enumerate(species)
            set_junction!(d, ports(d, box)[k], jidx[s])
        end
    end
    return d
end

_nets(blocks) = Dict(b.name => open_net(b) for b in blocks)

# typed composition: a junction may join only species of one type
function _check_types(blocks)
    ty = Dict{Symbol,Tuple{Symbol,Symbol}}()
    for b in blocks, (s, t) in b.types
        if haskey(ty, s)
            first(ty[s]) == t || error("species $s is typed $(first(ty[s])) in block $(last(ty[s])) " *
                                       "but $t in block $(b.name): composition must not glue them")
        else
            ty[s] = (t, b.name)
        end
    end
    return nothing
end

"""
    parameter_values(b::Block) / parameter_values(blocks) -> Dict

The parameters of a block, or of blocks composed (identified by name), with their
current values; a parameter with two values is an error.
"""
function parameter_values(blocks::AbstractVector{Block})
    into = Dict{Symbol,Float64}()
    for b in blocks
        try
            foreach(t -> parameter_values(t.law, into), b.transitions)
        catch e
            error("block $(b.name): $(sprint(showerror, e)); composition must not give one parameter two values")
        end
    end
    return into
end
parameter_values(b::Block) = parameter_values([b])

# `oapply` along `d`, with each box's map into the composite (species, transitions)
function _oapply_maps(d, nets::AbstractVector)
    cospan, colim = oapply(d, nets; return_colimit = true)
    maps = map(enumerate(nets)) do (k, n)
        leg, x = legs(colim)[k], apex(n)
        (S = Int[leg[:S](i) for i in parts(x, :S)], T = Int[leg[:T](i) for i in parts(x, :T)])
    end
    return cospan, maps
end

"""
    composition_diagram(blocks; outer = Symbol[]) -> UWD

The undirected wiring diagram that glues `blocks`: one box per block, one junction per
distinct species name, each block's legs wired to the junctions of its species, and an
outer port for each species in `outer`.
"""
composition_diagram(blocks::AbstractVector{Block}; outer = Symbol[]) =
    _diagram([(b.name, b.species) for b in blocks]; outer)

"""
    compose(blocks) -> ChytridNet
    compose(blocks; maps = true) -> (net, maps)

`oapply` the blocks along [`composition_diagram`](@ref) (flat, one level), and return the
composite net. Its transitions carry their rate laws. With `maps`, also each block's map
into the composite: `maps[b].S[i]` is the composite species of block `b`'s species `i`,
and `maps[b].T` likewise for transitions.
"""
function compose(blocks::AbstractVector{Block}; maps::Bool = false)
    _check_types(blocks)
    parameter_values(blocks)
    cospan, m = _oapply_maps(composition_diagram(blocks), [open_net(b) for b in blocks])
    return maps ? (apex(cospan), m) : apex(cospan)
end

# --- the compiled net -------------------------------------------------------------

"""The composed net with its rate laws resolved to species indices, ready to integrate.
Species, transitions and arcs are read from the composite `net`; each law, and each
transition's phase, comes from its block and is carried into the composite by the block's
map (`compose(...; maps = true)`), so a law never looks a species up by name."""
struct CompiledNet
    net::ChytridNet
    blocks::Vector{Block}
    species::Vector{Symbol}
    transitions::Vector{Symbol}
    k::Vector{Float64}                 # rate constants, one per transition
    kind::Vector{Int}
    inputs::Vector{Vector{Int}}
    outputs::Vector{Vector{Int}}
    reads::Vector{Vector{Int}}
    consts::Vector{Vector{Float64}}
    phase::Vector{Symbol}              # the phase of the year in which each transition fires
    kexpr::Vector{ParamExpr}           # each rate constant as an expression in the parameters
    cexprs::Vector{Vector{Pair{Int,ParamExpr}}}   # and the law's constants that are
end

function CompiledNet(net::ChytridNet, blocks::AbstractVector{Block}, maps)
    species = Symbol.(snames(net))
    transitions = Symbol.(tnames(net))
    nt_ = length(transitions)
    ins = [collect(Int, inputs(net, t)) for t in 1:nt_]
    outs = [collect(Int, outputs(net, t)) for t in 1:nt_]
    k, kind = zeros(nt_), fill(-1, nt_)
    reads, consts = Vector{Vector{Int}}(undef, nt_), Vector{Vector{Float64}}(undef, nt_)
    phase = Vector{Symbol}(undef, nt_)
    kexpr, cexprs = Vector{ParamExpr}(undef, nt_), Vector{Vector{Pair{Int,ParamExpr}}}(undef, nt_)
    for (b, m) in zip(blocks, maps)
        local_idx = Dict(s => i for (i, s) in enumerate(b.species))
        for (i, t) in enumerate(b.transitions)
            c = m.T[i]
            kind[c] == -1 || error("transitions $(t.name) and $(transitions[c]) composed into one")
            law = t.law
            tprop(net, c) == law || error("$(t.name): the map into the composite is not its own")
            k[c], kind[c], consts[c], phase[c] = law.k, law.kind, law.consts, t.phase
            kexpr[c], cexprs[c] = law.kexpr, law.cexprs
            reads[c] = [m.S[local_idx[s]] for s in law.reads]    # carried by the block's map
        end
    end
    all(>=(0), kind) || error("a transition of the composite comes from no block")
    return CompiledNet(net, collect(Block, blocks), species, transitions, k, kind, ins, outs, reads, consts,
                       phase, kexpr, cexprs)
end

# the transitions `a` of `cn` alone, as a compiled net on the same species
function _subnet(cn::CompiledNet, a)
    return CompiledNet(cn.net, Block[], cn.species, cn.transitions[a], cn.k[a], cn.kind[a], cn.inputs[a],
                       cn.outputs[a], cn.reads[a], cn.consts[a], cn.phase[a], cn.kexpr[a], cn.cexprs[a])
end

"""The parameters of a compiled net, with their current values."""
function parameter_values(cn::CompiledNet)
    into = Dict{Symbol,Float64}()
    foreach(e -> parameter_values(e, into), cn.kexpr)
    foreach(cs -> foreach(((_, e),) -> parameter_values(e, into), cs), cn.cexprs)
    return into
end

"""
    with_parameters(cn, p) -> CompiledNet

`cn` with its parameters at the values in `p` (name => value; the others at their current
values in `cn`): every rate constant, and every constant of a law, that depends on them is
evaluated again, and the parameters in the expressions take their new values, so that a
later call that changes only some parameters starts from these. The structure, arcs and
laws are shared with `cn`; no block is rebuilt.
"""
function with_parameters(cn::CompiledNet, p::AbstractDict)
    known = parameter_values(cn)
    unknown = [x for x in keys(p) if !haskey(known, Symbol(x))]
    isempty(unknown) || error("the net has no parameters $unknown")
    q = Dict(Symbol(x) => float(v) for (x, v) in p)
    memo = IdDict{ParamExpr,ParamExpr}()
    kexpr = [rebind(e, q, memo) for e in cn.kexpr]
    cexprs = [isempty(cs) ? cs : [i => rebind(e, q, memo) for (i, e) in cs] for cs in cn.cexprs]
    k = [pvalue(e) for e in kexpr]
    consts = map(eachindex(cn.consts)) do t
        isempty(cexprs[t]) && return cn.consts[t]
        c = copy(cn.consts[t])
        for (i, e) in cexprs[t]
            c[i] = pvalue(e)
        end
        c
    end
    return CompiledNet(cn.net, cn.blocks, cn.species, cn.transitions, k, cn.kind, cn.inputs, cn.outputs,
                       cn.reads, consts, cn.phase, kexpr, cexprs)
end
function CompiledNet(blocks::AbstractVector{Block})
    net, maps = compose(blocks; maps = true)
    return CompiledNet(net, blocks, maps)
end

@inline _pos(x) = max(x, 0.0)

@inline function _kinetics(cn::CompiledNet, t, u)
    kind = cn.kind[t]
    if kind == MASS
        r = 1.0
        for i in cn.inputs[t]
            r *= _pos(u[i])
        end
        return r
    end
    kind == FACTORS && return _factor_rate(cn.reads[t], cn.consts[t], u)   # src/factors.jl
    error("unknown rate law $kind")
end

"""
    petri_vectorfield(cn) -> rhs!(du, u, p, t)

The vector field of the compiled net: each transition fires at `p[t] × kinetics`, removing
one token per input arc and adding one per output arc. `p` holds the rate constants in
transition order (a transition whose constant is 0 is switched off).
"""
function petri_vectorfield(cn::CompiledNet)
    nt = length(cn.transitions)
    function rhs!(du, u, p, _)
        fill!(du, 0.0)
        @inbounds for t in 1:nt
            r = p[t] * _kinetics(cn, t, u)
            r == 0 && continue
            for i in cn.inputs[t]
                du[i] -= r
            end
            for o in cn.outputs[t]
                du[o] += r
            end
        end
        return nothing
    end
    return rhs!
end

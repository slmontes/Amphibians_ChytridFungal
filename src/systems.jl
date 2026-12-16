# Open dynamical systems and their composition.
#
# An open system has named states, some of them ports, and dynamics on its states: a
# vector field (its ODE reading), jumps (its stochastic reading), or both. Systems compose
# along an undirected wiring diagram that joins ports of the same name: the composite's
# states are the pushout of the boxes' states over the junctions (Catlab's `pushout` of
# finite sets), its vector field is the sum of the boxes' and its jumps the union of
# theirs, each carried to the composite's states by its box's map. This is the operad
# algebra of "resource sharers" (Libkind et al. 2022, AlgebraicDynamics.jl), with two
# differences that matter here:
#
# - Every map is computed once, when the systems are composed; evaluating the composite
#   gathers each box's states through a precomputed index vector, instead of recomputing
#   the pushout's fibres at every call.
# - A block read as a system (`PetriSystem`) stays data: its laws are re-indexed into one
#   compiled net on the composite's states, so the Petri part of a composite evaluates as
#   fast as the compiled net, and both readings (ODE and jumps) come from the same laws.
#
# A box can also be written as plain functions (`FunctionSystem`): its jumps, from which
# its ODE reading is derived as a net's is from its transitions, so that one description
# gives both readings; or a vector field alone, for a box with only an ODE reading. It
# composes with blocks at the states they share.

abstract type OpenSystem end

"""
    PetriSystem

A block read as an open system: its species are its states and its ports, and its
transitions (of the phases chosen) its dynamics. Make one with [`open_system`](@ref).
"""
struct PetriSystem <: OpenSystem
    name::Symbol
    states::Vector{Symbol}
    net::CompiledNet               # the block's transitions, on its own states
end

"""
    open_system(b; phases = nothing) -> PetriSystem

Block `b` as an open system: one state and one port per species, and its transitions (of
`phases` only, if given) as its dynamics, read through their laws.
"""
function open_system(b::Block; phases = nothing)
    keep = phases === nothing ? b.transitions : [t for t in b.transitions if t.phase in phases]
    bb = Block(b.name, b.species, keep; types = b.types)
    cn = CompiledNet(apex(open_net(bb)), [bb], [(S = collect(eachindex(bb.species)), T = collect(eachindex(keep)))])
    return PetriSystem(b.name, b.species, cn)
end

"""
    FunctionJump(rate, change; reactants = Pair{Int,Int}[])

A jump of a [`FunctionSystem`](@ref): it fires at `rate(u, p, t)` (`u` the system's
states) and changes them by `change` (state => net change). `reactants` (state => count
consumed) guide the τ-leap's choice of step.
"""
struct FunctionJump
    rate::Function
    change::Vector{Pair{Int,Int}}
    reactants::Vector{Pair{Int,Int}}
end
FunctionJump(rate, change; reactants = Pair{Int,Int}[]) =
    FunctionJump(rate, collect(Pair{Int,Int}, change), collect(Pair{Int,Int}, reactants))

"""
    FunctionSystem(states; ports = states, jumps = FunctionJump[])
    FunctionSystem(states; ports = states, vectorfield!)

An open system written as functions: its `states` (names), those of them that are
`ports`, and its dynamics, given one way only:

- `jumps` ([`FunctionJump`](@ref)): its stochastic reading, from which its ODE reading is
  derived as a net's is from its transitions: each state changes at the sum, over the
  jumps, of rate times change. The two readings cannot disagree.
- `vectorfield!(du, u, p, t)` alone: a box with only an ODE reading. It composes into
  [`system_vectorfield`](@ref) but not into [`system_problem`](@ref).

Giving both is an error, since the vector field would duplicate what the jumps fix.
"""
struct FunctionSystem <: OpenSystem
    states::Vector{Symbol}
    ports::Vector{Symbol}
    vectorfield!::Union{Nothing,Function}
    jumps::Vector{FunctionJump}
end
function FunctionSystem(states; ports = states, vectorfield! = nothing, jumps = FunctionJump[])
    states, ports = collect(Symbol, states), collect(Symbol, ports)
    allunique(states) && all(in(states), ports) || error("FunctionSystem: ports must be distinct states")
    jumps = collect(FunctionJump, jumps)
    vectorfield! === nothing || isempty(jumps) ||
        error("FunctionSystem: give jumps (its vector field is derived from them) or a vector field, not both")
    return FunctionSystem(states, ports, vectorfield!, jumps)
end

# the ODE reading of a box: its vector field if it was given one, otherwise its jumps' mean
# change per unit time, Σ rate × change, as a net's transitions give its vector field
_vectorfield(f::FunctionSystem) = f.vectorfield! !== nothing ? f.vectorfield! : _jump_vectorfield(f.jumps)
function _jump_vectorfield(jumps::Vector{FunctionJump})
    return function (du, u, p, t)
        fill!(du, 0)
        for j in jumps
            r = j.rate(u, p, t)
            for (i, c) in j.change
                du[i] += c * r
            end
        end
        return nothing
    end
end

"""
    ComposedSystem

The composite of open systems ([`compose_systems`](@ref)): its states (named after the
junctions; a box's internal state as `box.state`), its ports, the laws of all its Petri
boxes as one compiled net on its states, and its function boxes with their maps.
"""
struct ComposedSystem <: OpenSystem
    states::Vector{Symbol}
    ports::Vector{Symbol}
    net::CompiledNet
    boxes::Vector{Tuple{FunctionSystem,Vector{Int}}}   # local state i ↦ composite state
end

system_states(s::PetriSystem) = s.states
system_states(s::Union{FunctionSystem,ComposedSystem}) = s.states
system_ports(s::PetriSystem) = s.states
system_ports(s::Union{FunctionSystem,ComposedSystem}) = s.ports

# the parts of a system, on its own states: compiled nets and function boxes, with maps
_parts(s::PetriSystem) = ([(s.net, collect(eachindex(s.states)))], Tuple{FunctionSystem,Vector{Int}}[])
_parts(s::FunctionSystem) = (Tuple{CompiledNet,Vector{Int}}[], [(s, collect(eachindex(s.states)))])
_parts(s::ComposedSystem) = ([(s.net, collect(eachindex(s.states)))], s.boxes)

# a compiled net re-indexed by `m` (its state i becomes state m[i] of a net on `species`)
_reindex(cn::CompiledNet, m) = (map(v -> m[v], cn.inputs), map(v -> m[v], cn.outputs), map(v -> m[v], cn.reads))

"""
    compose_systems(boxes; outer = nothing) -> ComposedSystem

Compose open systems `boxes` (`name => system`) along the wiring diagram that joins ports
of the same name. The composite's states are the pushout of the boxes' states over the
junctions (Catlab); its ports are `outer` (by default every junction, so composites
compose again). A composite can fill a box of another composition.
"""
function compose_systems(boxes::AbstractVector{<:Pair}; outer = nothing)
    C = SkelFinSet()
    names = [Symbol(first(bx)) for bx in boxes]
    syss = [last(bx) for bx in boxes]
    junctions = unique(reduce(vcat, [system_ports(s) for s in syss]))
    jidx = Dict(x => i for (i, x) in enumerate(junctions))
    S = coproduct[C]([FinSet(length(system_states(s))) for s in syss]...)
    P = coproduct[C]([FinSet(length(system_ports(s))) for s in syss]...)
    portmaps = [FinFunction([findfirst(==(x), system_states(s)) for x in system_ports(s)], length(system_states(s))) for s in syss]
    toports = copair[C](P, [Catlab.compose[C](portmaps[b], legs(S)[b]) for b in eachindex(syss)])
    tojunction = FinFunction([jidx[x] for s in syss for x in system_ports(s)], length(junctions))
    po = pushout[C](toports, tojunction)
    n = length(apex(po))
    # each box's map into the composite, computed once
    maps = [[legs(po)[1](legs(S)[b](i)) for i in eachindex(system_states(s))] for (b, s) in enumerate(syss)]
    # names: a junction's, or the box's for an internal state
    sname = Vector{Symbol}(undef, n)
    assigned = falses(n)
    for (j, x) in enumerate(junctions)
        c = legs(po)[2](j)
        sname[c], assigned[c] = x, true
    end
    for (b, s) in enumerate(syss), (i, x) in enumerate(system_states(s))
        c = maps[b][i]
        assigned[c] || (sname[c] = Symbol(names[b], ".", x); assigned[c] = true)
    end
    allunique(sname) || error("compose_systems: two states of the composite have one name")
    # the Petri parts as one compiled net on the composite's states; the function boxes
    nets, funs = Tuple{CompiledNet,Vector{Int}}[], Tuple{FunctionSystem,Vector{Int}}[]
    for (b, s) in enumerate(syss)
        ns_, fs_ = _parts(s)
        append!(nets, [(cn, maps[b][m]) for (cn, m) in ns_])
        append!(funs, [(f, maps[b][m]) for (f, m) in fs_])
    end
    re = [_reindex(cn, m) for (cn, m) in nets]
    net = CompiledNet(ChytridNet(), Block[], sname,
                      Symbol[t for (cn, _) in nets for t in cn.transitions],
                      Float64[k for (cn, _) in nets for k in cn.k], Int[k for (cn, _) in nets for k in cn.kind],
                      Vector{Int}[x for r in re for x in r[1]], Vector{Int}[x for r in re for x in r[2]],
                      Vector{Int}[x for r in re for x in r[3]],
                      Vector{Float64}[c for (cn, _) in nets for c in cn.consts],
                      Symbol[p for (cn, _) in nets for p in cn.phase],
                      ParamExpr[e for (cn, _) in nets for e in cn.kexpr],
                      Vector{Pair{Int,ParamExpr}}[e for (cn, _) in nets for e in cn.cexprs])
    outer = outer === nothing ? junctions : collect(Symbol, outer)
    all(in(junctions), outer) || error("compose_systems: an outer port is not a junction")
    return ComposedSystem(sname, outer, net, funs)
end

_as_composed(s::ComposedSystem) = s
_as_composed(s::OpenSystem) = compose_systems([:system => s])

"""
    system_vectorfield(sys) -> rhs!(du, u, p, t)

The ODE reading of an open system, in its state order: the Petri part's laws at their
rate constants, plus each function box's vector field (given `p`), given or derived from
its jumps.
"""
function system_vectorfield(s::OpenSystem)
    sys = _as_composed(s)
    g!, k = petri_vectorfield(sys.net), sys.net.k
    boxes = [(_vectorfield(f), m, zeros(length(m)), zeros(length(m)))
             for (f, m) in sys.boxes if f.vectorfield! !== nothing || !isempty(f.jumps)]
    function rhs!(du, u, p, t)
        g!(du, u, k, t)
        for (vf!, m, ub, db) in boxes
            @inbounds for i in eachindex(m)
                ub[i] = u[m[i]]
            end
            vf!(db, ub, p, t)
            @inbounds for i in eachindex(m)
                du[m[i]] += db[i]
            end
        end
        return nothing
    end
    return rhs!
end

"""
    system_problem(sys, u0; tspan = (0, 365), p = nothing, rng = Xoshiro(1)) -> JumpProblem

The stochastic reading of an open system, for JumpProcesses' τ-leaping: every transition
of its Petri part at its rate constant times its law, and every jump of its function
boxes, each changing the composite's states through its box's map. A box given only a
vector field has no stochastic reading, so it is an error here.
"""
function system_problem(s::OpenSystem, u0::AbstractVector; tspan = (0.0, 365.0), p = nothing,
                        rng = Xoshiro(1))
    sys = _as_composed(s)
    any(f.vectorfield! !== nothing for (f, _) in sys.boxes) &&
        error("system_problem: a box given only a vector field has no jumps; write it as jumps")
    sm, cn = StochasticModel(sys.net), sys.net
    nnet = length(cn.transitions)
    fj = [(b, j) for (b, (f, _)) in enumerate(sys.boxes) for j in f.jumps]
    njump = nnet + length(fj)
    bufs = [zeros(length(m)) for (_, m) in sys.boxes]
    mapped(b, v) = [sys.boxes[b][2][i] => c for (i, c) in v]
    fchange = [mapped(b, j.change) for (b, j) in fj]
    function rate!(out, u, q, t)
        @inbounds for i in 1:nnet
            out[i] = cn.k[i] * _kinetics(cn, i, u)
        end
        for (b, (_, m)) in enumerate(sys.boxes)
            ub = bufs[b]
            @inbounds for i in eachindex(m)
                ub[i] = u[m[i]]
            end
        end
        for (x, (b, j)) in enumerate(fj)
            out[nnet+x] = max(j.rate(bufs[b], q, t), 0.0)
        end
        return nothing
    end
    function change!(du, u, q, t, counts, mark)
        fill!(du, 0)
        for i in 1:njump
            counts[i] == 0 && continue
            for (x, d) in (i <= nnet ? sm.change[i] : fchange[i-nnet])
                du[x] += d * counts[i]
            end
        end
        return nothing
    end
    reactants = vcat(sm.reactants, [mapped(b, j.reactants) for (b, j) in fj])
    change = vcat(sm.change, fchange)
    prob = DiscreteProblem(float.(collect(u0)), float.(tspan), p)
    rj = RegularJump(rate!, change!, njump)
    maj = MassActionJump(ones(njump), reactants, change; scale_rates = false)
    return JumpProblem(prob, PureLeaping(), JumpSet((), (), rj, maj); rng)
end

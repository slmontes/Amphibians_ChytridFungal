# The composite as a stochastic process (JumpProcesses.jl).
#
# Every transition of a composite fires as a Poisson process at its rate constant times its
# kinetics (`_kinetics`, in petri.jl). `stochastic_problem` hands the composite to
# JumpProcesses.jl for adaptive τ-leaping (Cao, Gillespie & Petzold 2006).

using Random
using JumpProcesses: MassActionJump, RegularJump, JumpSet, JumpProblem, DiscreteProblem,
                     PureLeaping, SimpleExplicitTauLeaping, SimpleTauLeaping, Direct, DirectCR, SSAStepper

# --- simulation with JumpProcesses.jl ------------------------------------------------------

"""
    StochasticModel(blocks; tree = false, batch = 16)
    StochasticModel(cn::CompiledNet)

The composite of `blocks` (by [`compose`](@ref), or with `tree` by
[`compose_tree`](@ref)), compiled, with each transition's input arcs and net change, ready
for [`stochastic_problem`](@ref).
"""
struct StochasticModel
    cn::CompiledNet
    reactants::Vector{Vector{Pair{Int,Int}}}    # input arcs, with multiplicity
    change::Vector{Vector{Pair{Int,Int}}}       # net change of each transition
end

function StochasticModel(blocks::AbstractVector{Block}; tree::Bool = false, batch::Integer = 16)
    net, maps = tree ? compose_tree(blocks; batch, maps = true) : compose(blocks; maps = true)
    return StochasticModel(CompiledNet(net, blocks, maps))
end

function StochasticModel(cn::CompiledNet)
    tally(v) = (d = Dict{Int,Int}(); foreach(i -> d[i] = get(d, i, 0) + 1, v); d)
    reactants = [sort([i => n for (i, n) in tally(cn.inputs[t])]) for t in eachindex(cn.transitions)]
    change = map(eachindex(cn.transitions)) do t
        d = Dict{Int,Int}()
        for i in cn.inputs[t]; d[i] = get(d, i, 0) - 1; end
        for o in cn.outputs[t]; d[o] = get(d, o, 0) + 1; end
        sort([i => n for (i, n) in d if n != 0])
    end
    return StochasticModel(cn, reactants, change)
end

"""The state vector of `sm` with the given token counts (species name => count), zero
elsewhere."""
function stochastic_state(sm::StochasticModel, counts)
    idx = Dict(s => i for (i, s) in enumerate(sm.cn.species))
    u = zeros(length(sm.cn.species))
    for (s, n) in counts
        u[idx[s]] = n
    end
    return u
end

"""
    stochastic_problem(sm, u0; tspan = (0, 365), rng = Xoshiro(1)) -> JumpProblem

A JumpProcesses.jl τ-leaping problem for the composed net. Rates come from the net's rate
laws (`RegularJump`); the arcs are also given as a `MassActionJump`, from which
`SimpleExplicitTauLeaping` takes the stoichiometry it uses to choose its steps. The
parameters are the rate constants `k`, in transition order (by default the net's own; a
transition whose constant is 0 is switched off).
"""
function stochastic_problem(sm::StochasticModel, u0::AbstractVector; tspan = (0.0, 365.0),
                            rng = Xoshiro(1), adaptive::Bool = true, k = sm.cn.k)
    cn, nt_ = sm.cn, length(sm.cn.transitions)
    function rate!(out, u, p, t)
        for k in 1:nt_
            out[k] = p[k] * _kinetics(cn, k, u)
        end
        return nothing
    end
    function change!(du, u, p, t, counts, mark)
        fill!(du, 0)
        for k in 1:nt_
            counts[k] == 0 && continue
            for (i, d) in sm.change[k]
                du[i] += d * counts[k]
            end
        end
        return nothing
    end
    prob = DiscreteProblem(float.(collect(u0)), float.(tspan), collect(Float64, k))
    rj = RegularJump(rate!, change!, nt_)
    adaptive || return JumpProblem(prob, PureLeaping(), rj; rng)
    maj = MassActionJump(copy(cn.k), sm.reactants, sm.change; scale_rates = false)
    return JumpProblem(prob, PureLeaping(), JumpSet((), (), rj, maj); rng)
end

"""
    simulate_stochastic(sm, u0; tspan = (0, 365), saveat = 1.0, seed = 1, epsilon = 0.05)

One run: `solve` of [`stochastic_problem`](@ref) with `SimpleExplicitTauLeaping`.
"""
function simulate_stochastic(sm::StochasticModel, u0::AbstractVector; tspan = (0.0, 365.0),
                             saveat = 1.0, seed::Integer = 1, epsilon = 0.05)
    jp = stochastic_problem(sm, u0; tspan, rng = Xoshiro(seed))
    return solve(jp, SimpleExplicitTauLeaping(; epsilon); saveat)
end

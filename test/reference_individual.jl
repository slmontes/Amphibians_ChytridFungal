# Briggs et al. (2010)'s individual-based Bd model, written directly as one reaction
# system, as a test reference for the summer of the composed per-frog net
# (src/model.jl). Each of N
# frogs carries its own whole-number load Sᵢ; the pool Z counts zoospores. Per frog, per day:
#   establishment  Z → Sᵢ + 1        at νγ/V · Z
#   uptake         Z → ∅             at (1 − ν)γ/V · Z
#   reinfection    Sᵢ → Sᵢ + 1       at ηνf · Sᵢ
#   loss           Sᵢ → Sᵢ − 1       at σ · Sᵢ
#   shedding       Z → Z + 1         at η(1 − f) · Sᵢ
# and zoospores die at μ · Z. A frog dies when its load reaches Smax: from then on all its
# rates are zero. Solved with the same JumpProcesses τ-leaping as the composed net.

using JumpProcesses, Random

"""
    briggs_individual(N, chem, g; S0 = 10, Z0 = 0, tspan = (0, 365), seed = 1)

`chem` has fields V, μ, η, f and `g` has γ, ν, σ, Smax. State: loads S₁…S_N, then Z. A frog is dead once Sᵢ ≥ Smax. Returns the `JumpProblem` and
its rate function `rate!(out, u, p, t)` (five events per frog, then zoospore death).
"""
function briggs_individual(N::Integer, chem, g; S0 = 10, Z0 = 0, tspan = (0.0, 365.0), seed = 1)
    V, μ, η, f, γ, ν, σ, Smax = chem.V, chem.μ, chem.η, chem.f, g.γ, g.ν, g.σ, g.Smax
    Zi = N + 1
    nj = 5N + 1
    function rate!(out, u, p, t)
        Z = u[Zi]
        for i in 1:N
            S = u[i]
            alive = S < Smax
            j = 5(i - 1)
            out[j+1] = alive ? ν * γ / V * Z : 0.0
            out[j+2] = alive ? (1 - ν) * γ / V * Z : 0.0
            out[j+3] = alive ? η * ν * f * S : 0.0
            out[j+4] = alive ? σ * S : 0.0
            out[j+5] = alive ? η * (1 - f) * S : 0.0
        end
        out[nj] = μ * Z
        return nothing
    end
    change = Vector{Vector{Pair{Int,Int}}}(undef, nj)
    reactants = Vector{Vector{Pair{Int,Int}}}(undef, nj)
    for i in 1:N
        j = 5(i - 1)
        change[j+1] = [i => 1, Zi => -1];  reactants[j+1] = [Zi => 1]
        change[j+2] = [Zi => -1];          reactants[j+2] = [Zi => 1]
        change[j+3] = [i => 1];            reactants[j+3] = [i => 1]
        change[j+4] = [i => -1];           reactants[j+4] = [i => 1]
        change[j+5] = [Zi => 1];           reactants[j+5] = [i => 1]
    end
    change[nj] = [Zi => -1]; reactants[nj] = [Zi => 1]
    function change!(du, u, p, t, counts, mark)
        fill!(du, 0)
        for j in 1:nj
            counts[j] == 0 && continue
            for (i, d) in change[j]
                du[i] += d * counts[j]
            end
        end
        return nothing
    end
    maj = MassActionJump(ones(nj), reactants, change; scale_rates = false)
    prob = DiscreteProblem(vcat(fill(float(S0), N), float(Z0)), float.(tspan), nothing)
    return JumpProblem(prob, PureLeaping(), JumpSet((), (), RegularJump(rate!, change!, nj), maj);
                       rng = Xoshiro(seed)), rate!
end

briggs_individual_problem(args...; kw...) = first(briggs_individual(args...; kw...))

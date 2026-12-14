# The next-generation matrix of a composite.
#
# At a disease-free state the infected species (here, the sporangia on each host and the
# zoospores of the pool) evolve linearly, dx/dt = J x. The next-generation matrix splits
# J = F − V into new infections and the rest: F is the rate at which infected units of
# each kind appear, V the rate at which they move or are lost, and K = F V⁻¹ counts, for
# one infected unit of each kind, the new ones it causes over its lifetime (Diekmann,
# Heesterbeek & Metz 1990; van den Driessche & Watmough 2002). R₀ is the spectral radius of
# K, and R₀ = 1 exactly where the growth rate of J changes sign.
#
# The split is read from the composite, transition by transition: every increase of an
# infected species is a new infected unit (a sporangium, by establishment or
# self-reinfection; a zoospore, by shedding), and F collects those increases; everything
# else, including the zoospore that establishment consumes, is −V. A carrier such as the
# zoospore pool is then a generation of its own, which ContACT's `eliminate_groups` folds
# into host-to-host chains. Hosts of one kind are interchangeable (slots holding frogs of
# one stage), so K is computed for groups of species, exactly, from one representative of
# each group: the groups form an equitable partition, and the quotient of F V⁻¹ is the
# quotient of F times the inverse of the quotient of V.

"""
    next_generation(cn, u0, groups; phases = (:summer,)) -> (K, labels)

The next-generation matrix of the compiled net `cn` at the disease-free state `u0`, over
the transitions of `phases`. `groups` (`label => species indices`) are the infected
species, in groups whose members are interchangeable. `K[g, h]` is the expected number of
new infected units in group `g` produced by one in group `h` over its lifetime, directly:
chains through carriers (a zoospore pool) are folded with ContACT's `eliminate_groups`.
"""
function next_generation(cn::CompiledNet, u0::AbstractVector, groups::AbstractVector{<:Pair};
                         phases = (:summer,))
    x0 = float.(collect(u0))
    infected = Set{Int}(i for (_, mg) in groups for i in mg)
    season = [t for t in eachindex(cn.transitions) if cn.phase[t] in phases]
    # each transition's net change on the infected species
    change = Dict(t => [i => count(==(i), cn.outputs[t]) - count(==(i), cn.inputs[t])
                        for i in unique(vcat(cn.inputs[t], cn.outputs[t])) if i in infected] for t in season)
    rate(t, u) = cn.k[t] * _kinetics(cn, t, u)
    gid = Dict(i => g for (g, (_, mg)) in enumerate(groups) for i in mg)
    m = length(groups)
    Fq, Jq = zeros(m, m), zeros(m, m)
    for (h, (_, members)) in enumerate(groups)
        # one more infected unit in a representative: the rates are linear in the infected
        # species at a disease-free state, so the difference is exact
        u = copy(x0)
        u[first(members)] += 1
        for t in season
            isempty(change[t]) && continue
            dr = rate(t, u) - rate(t, x0)
            dr == 0 && continue
            for (i, d) in change[t]
                g = gid[i]
                Jq[g, h] += d * dr
                d > 0 && (Fq[g, h] += d * dr)          # an increase: new infected units
            end
        end
    end
    K = Fq / (Fq - Jq)                       # F V⁻¹, with V = F − J
    K[abs.(K) .< 1e-14 * max(1.0, maximum(abs, K))] .= 0.0   # rounding, not infections
    return K, Symbol[first(g) for g in groups]
end

"""
    briggs_next_generation(bn, u0) -> (K, labels)

The next-generation matrix of a Briggs net at the disease-free state `u0` (frogs, no
sporangia, no zoospores), over the summer's transitions: one group per stage present (the
sporangia on the slots holding a frog of that stage) and the zoospore pool, last.
"""
function briggs_next_generation(bn::BriggsNet, u0::AbstractVector)
    groups = Pair{Symbol,Vector{Int}}[]
    lines = _briggs_lines(bn.setting)
    for line in sort(collect(keys(lines))), st in lines[line]
        X, S = briggs_stage_indices(bn, st)
        members = [S[j] for j in eachindex(X) if u0[X[j]] > 0]
        isempty(members) || push!(groups, st => members)
    end
    push!(groups, :pool => [bn.idx[:Z]])
    return next_generation(bn.sm.cn, u0, groups)
end

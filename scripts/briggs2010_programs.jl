# Management programmes for the full stage structure of Briggs et al. (2010) Fig. 4, written
# with CategoricalInterventions.jl, and their translation into the simulator's schedule.
# Shared by scripts/briggs2010_interventions.jl (which runs them) and part 2 of the
# management vignette (which shows them). Needs the vignettes' environment, where
# CategoricalInterventions is: julia --project=vignettes ...
#
# Interventions edit the composite's named parameters (src/parameters.jl), such as
# `ν_tad1`, the fraction of zoospores met by first-year tadpoles that establish, and its
# states, such as the zoospore pool `Z`. Years are counted from the start of a run, so Bd
# arrives at the start of year 20, as in Fig. 4.
import CategoricalInterventions
const CI = CategoricalInterventions   # qualified: ContACT also exports ⊕, and other packages scale/set

const POST, TADPOLES = (:adult, :sub1, :sub2), (:tad1, :tad2, :tad3)

"""The composite as a CategoricalInterventions `Model`: its named parameters, and the
zoospore pool as a state. Rates combine as "set once, then scale"."""
briggs_model(bn) = CI.Model(bn; parameters = sort(collect(keys(parameter_values(bn.sm.cn)))), states = [:Z])

# a treatment: establishment (ν) of the given stages scaled by `factor` in years [from, to)
treat(model, stages, factor; from = 20, to = 40, name = :treat) =
    CI.Program([CI.scale(Symbol(:ν_, st), factor; during = CI.Span(from, to), id = Symbol(name, :_, st))
                for st in stages]; space = model.space)

# disinfecting the pond: no zoospores left at the start of each year in [from, to)
disinfect(model; from = 20, to = 40) =
    CI.Program([CI.set(:Z, 0.0; at = y, id = Symbol(:disinfect_, y)) for y in from:to-1]; space = model.space)

"""
    briggs_programs(model) -> Vector

The scenarios, as `(id, panel, description, program)`. In panel A the tadpoles carry Bd
(part 1: 84% of their infections must be prevented); in panels B and C each group sustains
Bd alone, and R₀ is 8.6 and 7.6, so a treatment of every stage must prevent 88% and 87%.
Treatments last 20 years from Bd's arrival.
"""
function briggs_programs(model)
    return [
        ("A_tadpoles", "A", "treat tadpoles: 84% of establishments prevented (part 1's threshold)",
         treat(model, TADPOLES, 0.16; name = :treat_tadpoles)),
        ("A_post", "A", "treat adults and subadults at the same strength",
         treat(model, POST, 0.16; name = :treat_post)),
        ("B_tadpoles", "B", "treat tadpoles: 80% of establishments prevented",
         treat(model, TADPOLES, 0.2; name = :treat_tadpoles)),
        ("B_post", "B", "treat adults and subadults: 80% prevented",
         treat(model, POST, 0.2; name = :treat_post)),
        ("B_both", "B", "treat both, the two plans composed (⊕)",
         CI.compose_interventions(treat(model, TADPOLES, 0.2; name = :treat_tadpoles),
                                  treat(model, POST, 0.2; name = :treat_post))),
        ("B_disinfect", "B", "disinfect the pond at the start of each year",
         disinfect(model)),
        ("B_all90", "B", "treat every stage: 90% of establishments prevented (part 1's R₀ of 8.6 needs 88%)",
         treat(model, (POST..., TADPOLES...), 0.1; name = :treat_all)),
        ("C_tadpoles", "C", "treat tadpoles: 80% of establishments prevented",
         treat(model, TADPOLES, 0.2; name = :treat_tadpoles)),
        ("C_post", "C", "treat adults and subadults: 80% prevented",
         treat(model, POST, 0.2; name = :treat_post)),
        ("C_both", "C", "treat both, the two plans composed (⊕)",
         CI.compose_interventions(treat(model, TADPOLES, 0.2; name = :treat_tadpoles),
                                  treat(model, POST, 0.2; name = :treat_post))),
        ("C_all90", "C", "treat every stage: 90% of establishments prevented (part 1's R₀ of 7.6 needs 87%)",
         treat(model, (POST..., TADPOLES...), 0.1; name = :treat_all)),
    ]
end

"""
    briggs_schedule(program, bn; offset = 0) -> (; parameters, pulse)

The programme as `simulate_briggs`'s schedule: the parameters it changes in a year (its
active effects applied to the net's values), and its state pulses at the start of a year.
`offset` is added to the simulator's year to give the programme's year.
"""
function briggs_schedule(program, bn; offset = 0)
    base = parameter_values(bn.sm.cn)
    key(t) = t isa Symbol ? t : t.name
    parameters(y) = Dict{Symbol,Float64}(key(t) => CI.apply_effect(e, base[key(t)])
                                         for (t, e) in CI.active_parameter_effects(program, y + offset))
    function pulse(y, u, rng)
        for (t, e) in CI.state_pulses_at(program, y + offset)
            i = bn.idx[key(t)]
            u[i] = CI.apply_effect(e, u[i])
        end
        return nothing
    end
    return (; parameters, pulse)
end

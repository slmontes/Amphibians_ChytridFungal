"""
    Briggs2010

Briggs, Knapp & Vredenburg (2010)'s model of amphibian chytrid (*Batrachochytrium
dendrobatidis*, Bd), built from one open Petri net per frog slot:

- `src/parameters.jl`: rate constants and law constants as expressions in named
  parameters (`ParamExpr`), shared by name across blocks.
- `src/petri.jl`: building blocks as open Petri nets whose transitions carry their rate
  laws (`RateLaw`), their composition with AlgebraicPetri's `oapply`, the compiled net and
  its vector field, and the net at other parameter values (`with_parameters`).
- `src/tree.jl`: composition in a tree, as a nested wiring diagram (`composition_tree`,
  `flat_diagram` by Catlab's `ocompose`), for nets of thousands of blocks.
- `src/stochastic.jl`: the composite as a JumpProcesses.jl problem.
- `src/model.jl`: the paper's model variants (Figs. 2–4): the frog-slot blocks, the
  seasonal phases of a year, and their simulation.
- `src/data.jl`: the paper's parameters and Fig. 2 curves, bundled in `data/briggs2010/`.
- `src/typed.jl`: blocks typed over a type net (checked by Catlab as Petri net morphisms),
  their product over it (`stratify`, a Catlab pullback) and exact lumping (`lump`).
- `src/systems.jl`: open dynamical systems (a block read as one, or one written as
  functions) and their composition along a wiring diagram (`compose_systems`), read as an
  ODE (`system_vectorfield`) or a jump process (`system_problem`).
- `src/ngm.jl`: the next-generation matrix of a composite at a disease-free state, read from
  its transitions (`next_generation`, `briggs_next_generation`).
- `src/factors.jl`: rate laws composed from generic factors (`RateExpr`). The factor
  constructors are not exported: `using Briggs2010: tokens, atleast, below, saturating,
  hill, logistic`.
"""
module Briggs2010

using SciMLBase

include("data.jl")
using .Briggs2010Data

export DATA_DIR, briggs2010, briggs2010_fig2b, briggs2010_fig2c
export Block, TransitionSpec, RateLaw, CompiledNet, LAW_KINDS, composition_diagram, compose,
       petri_vectorfield
export RateExpr, FACTOR_KINDS, rate_expr, rename
export ParamExpr, param, pconst, pvalue, one_minus, neglog, pmax, relative, parameter_values, with_parameters
export CompositionTree, composition_tree, flat_diagram, leaves, tree_depth
export type_net, typing, stratify, lump
export OpenSystem, PetriSystem, FunctionSystem, FunctionJump, ComposedSystem, open_system,
       compose_systems, system_vectorfield, system_problem
export StochasticModel, stochastic_state, stochastic_problem, simulate_stochastic, compose_tree
export BriggsStage, BriggsSetting, BriggsNet, briggs_unstructured, briggs_tadpole, briggs_fullstage,
       briggs_blocks, briggs_slot_block, briggs_pool_block, briggs_parameters, briggs_at, briggs_state,
       briggs_status, briggs_stage_indices, simulate_briggs, Phase, briggs_year, briggs_compiled,
       BRIGGS_TYPES, briggs_mechanism, briggs_line_structure, briggs_slot_template
export next_generation, briggs_next_generation

include("parameters.jl")
include("petri.jl")
include("tree.jl")
include("factors.jl")
include("typed.jl")
include("systems.jl")
include("stochastic.jl")
include("model.jl")
include("ngm.jl")

end # module

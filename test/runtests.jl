# Checks of the Briggs et al. (2010) reproduction:
#   1. Fig. 2 from the composite of per-frog nets read as an ODE, against the paper's
#      equations and its Fig. 2B and 2C (test/fig2.jl)
#   2. the composite's summer against the paper's individual-based model written directly
#      (test/individual.jl, test/reference_individual.jl)
#   3. the model variants of Figs. 3 and 4: tree composition, and a year's events against
#      the distributions of the SI Methods (test/briggs2010.jl)
#   4. rate laws composed from factors: the algebra, the model's laws in that form, and
#      laws outside its vocabulary (test/factors.jl)
#   5. typed blocks, the slots as products of mechanism and structure, exact lumping, and
#      laws carried by the gluing maps (test/typed.jl)
#   6. phases as data and the year as a vector of phases; blocks read as open systems and
#      composed give the composite's ODE and jumps, also with boxes written as functions
#      (test/systems.jl)
#   7. parameters on the interface (a net evaluated at another setting is the net built
#      there) and the composition tree as a nested wiring diagram (test/composition.jl)
#   8. thresholds: the next-generation matrix of the composite, against the closed form,
#      exactly lumped by stage, and the control threshold of a reservoir (test/thresholds.jl)

using Test
using Briggs2010

include("fig2.jl")
include("individual.jl")
include("briggs2010.jl")
include("factors.jl")
include("typed.jl")
include("systems.jl")
include("composition.jl")
include("thresholds.jl")

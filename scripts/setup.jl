# One-time setup and test run. From the recipe folder:  julia scripts/setup.jl
# Needs Julia 1.11 or later. Catlab and JumpProcesses are patched copies in patches/, wired in
# through [sources] in Project.toml.
using Pkg
Pkg.activate(joinpath(@__DIR__, ".."))
Pkg.instantiate()
Pkg.test()

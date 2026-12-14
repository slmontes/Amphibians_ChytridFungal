# Reproducing Briggs et al. (2010) with composed open Petri nets

[Briggs, Knapp & Vredenburg (2010, *PNAS* 107:9695)](https://pmc.ncbi.nlm.nih.gov/articles/PMC2906864/) explained why
chytrid (*Batrachochytrium dendrobatidis*, Bd) wipes out mountain yellow-legged frogs in some
lakes and persists with them in others. This repository rebuilds every model figure of the
paper (Figs. 2–4) from **one open Petri net per frog**, composed with AlgebraicPetri.jl's
`oapply` and simulated with JumpProcesses.jl. Read the vignette on GitHub as
[`vignettes/briggs2010/briggs2010.md`](vignettes/briggs2010/briggs2010.md), or as
self-contained HTML (`briggs2010.html`, beside it); its source is `briggs2010.qmd`. It starts
with a graphical abstract and ends with the advantages and disadvantages of building the
model this way.

![Graphical abstract](vignettes/briggs2010/graphical_abstract.svg)

**Status:** run and tested on Julia 1.11.6 (2026-12-14) with AlgebraicPetri v0.10.0 (Catlab
0.17.7 and JumpProcesses 9.23.1, both patched, see below). All 302 tests, in seven tiers,
pass. The vignette renders with Quarto.

The package, `Briggs2010`, holds only what the reproduction uses. It was split out of a
larger, multi-host pond-community model, which is kept separately.

## Running

Needs Julia 1.11 or later and Quarto. Every dependency is registered, or is a patched copy in
`patches/`.

```sh
cd Amphibians_ChytridFungal
julia scripts/setup.jl                                         # instantiate and run all tests (~2 min)
julia -t 5 --project scripts/briggs2010_fig3.jl unstructured   # Fig. 3A–B (~2 min)
julia -t 5 --project scripts/briggs2010_fig3.jl external       # Fig. 3C–D (~5 min)
julia -t 5 --project scripts/briggs2010_fig3.jl tadpole-check  # Fig. 3E–F at 10 points (~1 h)
julia -t 5 --project scripts/briggs2010_fig4.jl                # Fig. 4 (~20 min)
python3 scripts/briggs2010_graphical_abstract.py               # the graphical abstract (stdlib only)
cd vignettes && julia --project -e 'using Pkg; Pkg.instantiate()'
quarto render briggs2010/briggs2010.qmd
```

The simulation results the vignette reads are already in `vignettes/briggs2010/`, so it
renders without rerunning the scripts.

## Layout

| File | Contents |
|---|---|
| `vignettes/briggs2010/` | The vignette (source `.qmd`; rendered as GitHub-flavoured Markdown, `.md` with its figures in `briggs2010_files/`, and as self-contained HTML), its graphical abstract (`graphical_abstract.svg`) and the simulation results it reads |
| `vignettes/_quarto.yml`, `vignettes/_gfm_figures.py` | Rendering both formats; the script, run after every render, puts back the Markdown's figures, which the HTML's resource embedding deletes |
| `src/model.jl` | Briggs et al. (2010)'s stochastic model variants (their Figs. 3 and 4): the type net, the mechanism and each line's structure; one slot per frog as their product, holding that frog's events through the year (Bd in summer; winter survival; breeding, metamorphosis and ageing in spring), composed with `compose_tree`. Each transition carries its phase; a year is a vector of `Phase`s (`briggs_year`), each run on the one composite, τ-leaping the summer and the clearing of dead frogs' loads and simulating the yearly events of single frogs exactly |
| `src/petri.jl` | Open Petri nets with rate laws (`RateLaw`: mass action or a factor law) over their own species, renamed with `rename`; their composition with `oapply`, which also returns each block's map into the composite; and the compiled net (`CompiledNet`), whose laws are carried by those maps, and its vector field |
| `src/typed.jl` | Typed blocks: each block's typing is checked by Catlab as a Petri net morphism into a type net (`BRIGGS_TYPES` for the model), and composition glues only species of one type. `stratify` multiplies two typed blocks over the type net (a Catlab pullback): each slot is the mechanism (how each kind of event fires, written once) times its line's structure (stages, rates, caps). `lump` merges transitions that differ only in catalysts into one at their summed rate, exactly |
| `src/systems.jl` | Open dynamical systems and their composition: a block read as one (`open_system`), or one written as functions (`FunctionSystem`: a vector field, jumps, or both); composed along the wiring diagram that joins ports of the same name, the states glued by a Catlab pushout and every map computed once (`compose_systems`); read as an ODE (`system_vectorfield`) or a jump process for τ-leaping (`system_problem`). The operad algebra of AlgebraicDynamics' resource sharers, reimplemented: that package's release needs Catlab 0.16 and composes only ODEs |
| `src/factors.jl` | Rate laws composed from six generic factors (`tokens`, `atleast`, `below`, `saturating`, `hill`, `logistic`) with `*` and `+`: every law that is not mass action, including the model's Bd death, capped tadpole loads and staged events, is one of these expressions, stored as plain data on its transition and evaluated by one function for the ODE and the simulation |
| `src/tree.jl` | Composition in a tree as a nested wiring diagram: `composition_tree` groups the blocks (each group a diagram whose outer ports are the species it shares), `flat_diagram` substitutes the diagrams into one another with Catlab's `ocompose`, and `compose(tree)`/`compose_tree` glue along it, much faster than one `oapply` of thousands of blocks |
| `src/parameters.jl` | Parameters on the interface: every rate constant and law constant is an expression in named parameters (`ParamExpr`: `param`, ×, /, `one_minus`, `neglog`, `pmax`, `relative`), shared by name across blocks; `with_parameters` evaluates a composite at other values without rebuilding it, and `briggs_at` gives the net of another setting of the same structure |
| `src/stochastic.jl` | The composite as a JumpProcesses problem (adaptive τ-leaping) |
| `src/data.jl`, `data/briggs2010/` | The paper's parameters (figure legends) and Fig. 2B–C curves extracted from the PDF |
| `scripts/briggs2010_fig3.jl`, `scripts/briggs2010_fig4.jl`, `scripts/briggs2010_common.jl`, `scripts/briggs2010_compose.jl` | The simulations for the vignette. Each composite (`unstructured`, `external`, `tadpole`, and `fig4`, which serves all three panels of Fig. 4) is composed once in its own Julia process and cached in `scripts/cache/` (composing the largest leaves gigabytes behind in the process that does it); each figure's settings are reached from it with `briggs_at` |
| `scripts/briggs2010_graphical_abstract.py` | Draws the graphical abstract: the model composed at every level, its composition with a reservoir host that is not a Petri net (thresholds in closed form from `data/briggs2010/parameters.toml`), and Figs. 3A and 4 from the vignette's CSV files (Python standard library only) |
| `test/fig2.jl` | Tier 1: Fig. 2 from the composite read as an ODE: the density threshold against the paper's linearisation (23.15 frogs), λ(N) and days to Smax against the extracted Fig. 2C curves, the one-frog growth rate against the digitised Fig. 2B contours, and clearance below the threshold and die-off above it |
| `test/individual.jl`, `test/reference_individual.jl` | Tier 2: the composite's summer against the paper's individual-based model written directly as one reaction system, rate by rate and in the die-off share over a year |
| `test/briggs2010.jl` | Tier 3: the variants compose in a tree to the flat composite; a simulated year gives the distributions of the SI Methods (binomial survival, Poisson offspring, the ceiling); tadpole loads are held at their cap |
| `test/factors.jl` | Tier 4: the factor-law algebra; the model's laws in factor form; and laws the model does not need (a Hill hazard, saturating and logistic births) composed with no change to the package |
| `test/typed.jl` | Tier 5: every block is typed; mis-typed transitions and gluings are refused; the product has one transition per event and stage with that stage's rate, cap and threshold; lumping gives the product's vector field; a renamed block keeps its laws, and the tree and flat composites carry every law to the same species |
| `test/systems.jl` | Tier 6: every transition's phase is carried into the composite and fits its year; the year is an argument of the simulator; blocks composed as open systems give the compiled net's vector field and jumps for every variant; composites compose again; boxes written as functions compose with blocks in both readings |
| `test/composition.jl` | Tier 7: parameters are shared by name and a conflicting value is refused; a net evaluated at another setting is the net built there, array for array (including Fig. 4A to 4C); the composition tree's substituted diagrams are isomorphic to the flat diagram, each group exposes exactly what it shares, and gluing along it gives the flat composite |
| `patches/` | Local copies of two packages, with their changes marked as local patches and no version change, wired in through `[sources]` in `Project.toml`. `JumpProcesses.jl` 9.23.1: `compute_tau` in `src/simple_regular_solve.jl` loops over each jump's net stoichiometry instead of a dense matrix (about 800× faster, the same steps); and after a rejected leap the halved step is kept until a leap succeeds (upstream recomputes the same step and retries, which stalls when many species are one event from zero, as when thousands of dead frogs' last sporangia are cleared). `Catlab.jl` 0.17.7: `pointwise_colimit_apex` in `src/categorical_algebra/pointwise/limits_colimits/Colimits.jl` inverts each inclusion once instead of searching it for every part, so composition grows linearly with the net (the same composite). Newer releases are blocked by AlgebraicPetri's compat bounds. |

# Reproducing Briggs et al. (2010) with composed open Petri nets


- [1. One frog as an open Petri net](#1-one-frog-as-an-open-petri-net)
- [2. Rate laws composed from
  factors](#2-rate-laws-composed-from-factors)
- [3. Types, and slots as products](#3-types-and-slots-as-products)
- [4. Fig. 2: Bd growth from the composed
  dynamics](#4-fig-2-bd-growth-from-the-composed-dynamics)
  - [Composing with a model that is not a Petri
    net](#composing-with-a-model-that-is-not-a-petri-net)
- [5. The year: summer, winter and spring as phases of one
  net](#5-the-year-summer-winter-and-spring-as-phases-of-one-net)
- [6. Fig. 3: persistence in three model
  variants](#6-fig-3-persistence-in-three-model-variants)
  - [A and B: unstructured host
    population](#a-and-b-unstructured-host-population)
  - [C and D: an external source of
    zoospores](#c-and-d-an-external-source-of-zoospores)
  - [E and F: a long-lived tadpole
    stage](#e-and-f-a-long-lived-tadpole-stage)
- [7. Fig. 4: the full stage
  structure](#7-fig-4-the-full-stage-structure)
- [8. How the reproduction compares](#8-how-the-reproduction-compares)
- [9. Building the model with composable packages: advantages and
  disadvantages](#9-building-the-model-with-composable-packages-advantages-and-disadvantages)
- [10. Where this differs from the
  paper](#10-where-this-differs-from-the-paper)
- [References](#references)

<div id="fig-abstract">

<img src="graphical_abstract.svg"
data-fig-alt="Seven-panel graphical abstract. Top row, how the model is built: six generic rate-law factors drawn as small curves; a slot as the product of a one-event mechanism net and a chain of three life stages; nine frog slots glued to a shared zoospore pool; a year as summer, winter and spring phases in a loop. Bottom row: frog slots and a reservoir box joined at the zoospore pool, with a number line of the frogs needed for Bd to grow (23.1 alone, 17.7 with a reservoir that holds Bd, 24.6 with one that clears it); the Fig. 3A persistence map; adult numbers over 50 years under three exposure regimes in Fig. 4."
alt="Seven-panel graphical abstract. Top row, how the model is built: six generic rate-law factors drawn as small curves; a slot as the product of a one-event mechanism net and a chain of three life stages; nine frog slots glued to a shared zoospore pool; a year as summer, winter and spring phases in a loop. Bottom row: frog slots and a reservoir box joined at the zoospore pool, with a number line of the frogs needed for Bd to grow (23.1 alone, 17.7 with a reservoir that holds Bd, 24.6 with one that clears it); the Fig. 3A persistence map; adult numbers over 50 years under three exposure regimes in Fig. 4." />

Figure 1: Graphical abstract. Panels 1–4: the model composed at every
level, from rate laws built from factors (section 2), a frog slot as the
product of a mechanism and a line’s stages (section 3), a pond of slots
glued by `oapply` along a nested wiring diagram (section 1), to a year
as a sequence of phases (section 5). Panel 5: the frog slots composed
with a reservoir host that is not a Petri net, and the density
thresholds that result (section 4; computed in closed form from the
paper’s parameters). Panels 6–7: results of this reproduction (Fig. 3A
from 40 runs per cell; Fig. 4 from 3 runs per regime, the first drawn in
full). Drawn by `scripts/briggs2010_graphical_abstract.py` from the
files in this folder and `data/briggs2010/`.

</div>

> [!NOTE]
>
> ### What this vignette does
>
> Briggs, Knapp & Vredenburg (2010) explained why the same frog, *Rana
> muscosa*/*R. sierrae*, is wiped out by *Batrachochytrium
> dendrobatidis* (Bd) in some lakes and persists with it in others.
> Their model follows the number of sporangia on every frog and a shared
> pool of zoospores. This vignette rebuilds every model figure of the
> paper (Figs. 2–4) from **one open Petri net per frog**, composed with
> AlgebraicPetri’s `oapply`. Nothing is written as a hand-made
> simulator: the blocks, composed as open dynamical systems, give Fig.
> 2, and the composite’s own transitions, simulated by JumpProcesses.jl,
> give Figs. 3 and 4. Fig. 1 (field data) is not a model output; the end
> of the vignette compares the model’s patterns with it.
>
> | Paper | What it shows | Here |
> |----|----|----|
> | Fig. 2A | the load and zoospore-pool model | one frog’s open Petri net; the composite of N of them |
> | Fig. 2B, 2C | growth rate of Bd and time to lethal load | the Jacobian and ODE solution of the composed system |
> | Fig. 3A–F | probability of 10-year persistence; within-season loads | stochastic runs of the composite through seasons, three model variants (E as a spot check at 10 points) |
> | Fig. 4A–C | 50 years with the full stage structure | the same, with six stages |
>
> The model code is `src/model.jl`; the long simulations are
> `scripts/briggs2010_fig3.jl` and `scripts/briggs2010_fig4.jl`, whose
> results are read from this folder. The tests check the construction:
> Fig. 2 from the composite (`test/fig2.jl`), the summer against the
> paper’s individual-based model written directly
> (`test/individual.jl`), and the variants of Figs. 3 and 4
> (`test/briggs2010.jl`).

``` julia
using Briggs2010, Plots, Printf, LinearAlgebra, OrdinaryDiffEqTsit5
using AlgebraicPetri, Catlab
using AlgebraicPetri: snames, tnames, tprop, inputs, outputs, ns, nt

const C1, C2, C3, C4 = colorant"#257de0", colorant"#f47230", colorant"#00b894", colorant"#f2a600"
const REF = colorant"#8c8c8c"
default(linewidth = 2, size = (720, 380), legendfontsize = 8, guidefontsize = 9,
    tickfontsize = 8, titlefontsize = 10, gridalpha = 0.15, framestyle = :axes,
    foreground_color_legend = nothing, left_margin = 4Plots.mm, bottom_margin = 4Plots.mm)
# a light-to-dark ramp of one hue, for probabilities
const RAMP = cgrad([colorant"#eef4fc", colorant"#9cc3f0", C1, colorant"#0b3d7a"])
readcsv(file) = (lines = filter(l -> !startswith(l, "#"), readlines(joinpath(@__DIR__, file)));
                 hdr = split(lines[1], ",");
                 rows = [split(l, ",") for l in lines[2:end]];
                 Dict(String(h) => [tryparse(Float64, r[i]) === nothing ? r[i] : parse(Float64, r[i]) for r in rows]
                      for (i, h) in enumerate(hdr)))
nothing
```

## 1. One frog as an open Petri net

In Briggs et al.’s model (their Fig. 2A and SI Methods) a frog carries S
sporangia, and a pond holds Z zoospores in volume V. Zoospores meet a
frog at rate γ/V each; a fraction ν of those encounters establishes a
sporangium, the rest are lost. Each sporangium releases η zoospores a
day, of which a fraction f reinfects the same frog at once (establishing
with probability ν) and the rest enter the pool; sporangia are lost at
rate σ, zoospores die at rate μ. A frog dies when its load reaches Smax.

Each of these is one transition. A frog is a **slot**: an alive token
`frog_j` (a catalyst of its own events, so a dead frog does nothing),
its sporangia `S_frog_j`, and an empty token `E_frog_j` held when no
frog is there. Its open Petri net has legs on its own species and on the
shared ones: the zoospores `Z` and, for the seasons below, a count of
`eggs`. Here is slot 1 of the unstructured model with the parameters of
the paper’s Fig. 2:

``` julia
br = briggs2010()
fig2 = BriggsSetting(; variant = :unstructured, η = br["eta"], σ = br["sigma"], μ = br["mu"], V = br["V"],
    stages = [BriggsStage(; name = :frog, γ = br["gamma"], ν = br["nu"], f = br["f"], Smax = br["Smax"], θ = 0.9)],
    θZ = 0.1, R = 4.0, K = 100, slots = Dict(:frog => 100))
slot1 = briggs_slot_block(fig2, :frog, 1)
AlgebraicPetri.to_graphviz(apex(Briggs2010.open_net(slot1)))
```

![](briggs2010_files/figure-commonmark/cell-3-output-1.svg)

``` julia
println("| Phase | Transition | Inputs → outputs | Rate constant k | Rate = k × |")
println("|---|---|---|---:|---|")
for t in slot1.transitions
    ph, ev = split(string(t.name), "__")
    k = Briggs2010.isconst(t.law.kexpr) ? @sprintf("%.4g", t.law.k) : @sprintf("%s = %.4g", t.law.kexpr, t.law.k)
    @printf("| %s | `%s` | %s → %s | %s | %s |\n", ph, ev, join(t.inputs, " + "),
        isempty(t.outputs) ? "∅" : join(t.outputs, " + "), k, rate_expr(t.law, t.inputs))
end
```

| Phase | Transition | Inputs → outputs | Rate constant k | Rate = k × |
|----|----|----|---:|----|
| decay | `decay_frog_1` | S_frog_1 + E_frog_1 → E_frog_1 | 50 | S_frog_1 × E_frog_1 |
| summer | `establish_frog_1` | Z + frog_1 → frog_1 + S_frog_1 | ν_frog·γ_frog/V = 0.0005 | Z × frog_1 |
| summer | `uptake_frog_1` | Z + frog_1 → frog_1 | (1 − ν_frog)·γ_frog/V = 0.0095 | Z × frog_1 |
| summer | `reinfect_frog_1` | S_frog_1 + frog_1 → S_frog_1 + S_frog_1 + frog_1 | η·ν_frog·f_frog = 0.04375 | S_frog_1 × frog_1 |
| summer | `clear_frog_1` | S_frog_1 + frog_1 → frog_1 | σ = 0.2 | S_frog_1 × frog_1 |
| summer | `shed_frog_1` | S_frog_1 + frog_1 → S_frog_1 + frog_1 + Z | η·(1 − f_frog) = 16.62 | S_frog_1 × frog_1 |
| summer | `bd_die_frog_1` | frog_1 + S_frog_1 → E_frog_1 + S_frog_1 | 10 | frog_1 × atleast(S_frog_1, Smax_frog) |
| winter | `die_frog_1` | frog_1 → E_frog_1 | −log θ_frog = 0.1054 | frog_1 |
| lay | `lay_frog_1` | frog_1 → frog_1 + eggs | R = 4 | frog_1 |
| place | `place_frog_1` | eggs + E_frog_1 → frog_1 | 50 | eggs × E_frog_1 |

The summer transitions are Briggs et al.’s equations: `establish` (rate
νγ/V), `uptake` ((1 − ν)γ/V), `reinfect` (ηνf, the arc of weight 2
returning two sporangia), `clear` (σ), `shed` (η(1 − f)), and `bd_die`,
which empties the slot once S ≥ Smax. All but `bd_die` fire by mass
action; its rate law is written from factors (section 2). A dead frog’s
sporangia stay in its slot, inert (only a live frog sheds), until the
`decay` phase of the spring clears them before the slot is reused; the
paper removes them at once. The other phases are the year outside the
summer, in section 5.

Each rate constant is an expression in named parameters
(`ν_frog·γ_frog/V`), shared by name with every other block that uses
them (section 3).

A pond is N slots and the pool’s own block (zoospore death μ), glued
along a wiring diagram whose only shared junctions are `Z` and `eggs`.
Gluing thousands of blocks in one `oapply` is slow, so they are glued in
groups of 16, then groups of groups. The grouping is itself a wiring
diagram, nested (`composition_tree`): each group is a diagram whose
outer ports are the species its blocks share with the rest of the model,
filling a box of the diagram above. Substituting each group’s diagram
into its box (Catlab’s `ocompose`) gives back the flat diagram of all
the blocks (`flat_diagram`), and gluing along the tree gives exactly the
flat composite. On a small pond, in groups of 4:

``` julia
small = briggs_blocks(BriggsSetting(; variant = :unstructured, stages = fig2.stages, θZ = 0.1, R = 4.0,
                                     K = 20, slots = Dict(:frog => 20)))
sig(n) = Set((tnames(n)[t], tprop(n, t), sort(Symbol.(snames(n)[inputs(n, t)])),
              sort(Symbol.(snames(n)[outputs(n, t)]))) for t in 1:nt(n))
ctree = composition_tree(small; batch = 4)
@printf("21 blocks in a tree of depth %d: %d groups of up to 4, in %d groups of groups; each group shares only %s\n",
    tree_depth(ctree), sum(length(g.children) for g in ctree.children), length(ctree.children),
    join(unique(reduce(vcat, [h.ports for g in ctree.children for h in g.children])), " and "))
@printf("substituted, the tree's diagrams are the flat diagram: %s\n",
    is_isomorphic(flat_diagram(ctree), composition_diagram(small)))
tree, flat = Briggs2010.compose(ctree), Briggs2010.compose(small)
@printf("glued along the tree: %d species, %d transitions; the flat composite: %s\n",
    ns(tree), nt(tree), Set(snames(tree)) == Set(snames(flat)) && sig(tree) == sig(flat))
```

    21 blocks in a tree of depth 3: 6 groups of up to 4, in 2 groups of groups; each group shares only Z and eggs
    substituted, the tree's diagrams are the flat diagram: true
    glued along the tree: 62 species, 203 transitions; the flat composite: true

## 2. Rate laws composed from factors

Read by AlgebraicPetri, every transition fires by mass action: its rate
constant times the product of its inputs. Briggs et al.’s model needs
three rates that are not of that form: a frog dies when its load reaches
Smax, a tadpole’s load grows only up to its cap, and in the full stage
structure (section 7) one transition stands for an event of whichever
stage the frog in a slot is at. Rather than writing each as a special
case, a rate law here is an expression of six generic factors of species
counts, combined with × and + the way blocks are combined with `oapply`:

| Factor             | Value                  |
|--------------------|------------------------|
| `tokens(s)`        | the count of species s |
| `atleast(s, c)`    | 1 if s ≥ c, else 0     |
| `below(s, c)`      | 1 if s \< c, else 0    |
| `saturating(s, h)` | s / (s + h)            |
| `hill(s, c, n)`    | (s/c)ⁿ / (1 + (s/c)ⁿ)  |
| `logistic(s, K)`   | max(0, 1 − s/K)        |

A transition fires at k times its expression. The model’s three laws are
written in `src/model.jl` as:

``` julia
using Briggs2010: tokens, atleast, below, saturating, hill, logistic
law(block, event) = (t = only(t for t in block.transitions if occursin(event, string(t.name)));
                     rate_expr(t.law, t.inputs))
tad = briggs_tadpole(; f = 0.05, γ_adult = 1e-6, K = 2, tadpole_slots = 2)
full = briggs_fullstage(; γ_adult = 1e-6, tad_slots = 2, adult_slots = 2)
println("Bd death of a frog:        ", law(slot1, "bd_die"))
println("tadpole load growth:       ", law(briggs_slot_block(tad, :tad, 1), "establish"))
println("event of a staged slot:    ", law(briggs_slot_block(full, :adult, 1), "establish"))
```

    Bd death of a frog:        frog_1 × atleast(S_frog_1, Smax_frog)
    tadpole load growth:       Z × tadpole_1 × below(S_tad_1, Smax_tadpole)
    event of a staged slot:    ν_adult·γ_adult/V/max(ν_adult·γ_adult/V, ν_sub1·γ_sub1/V, ν_sub2·γ_sub2/V) × Z × adult_1 + ν_sub1·γ_sub1/V/max(ν_adult·γ_adult/V, ν_sub1·γ_sub1/V, ν_sub2·γ_sub2/V) × Z × sub1_1 + ν_sub2·γ_sub2/V/max(ν_adult·γ_adult/V, ν_sub1·γ_sub1/V, ν_sub2·γ_sub2/V) × Z × sub2_1

The last is one transition for the adult, first-year and second-year
subadult a slot may hold: its rate is that of the stage present, through
weights relative to the fastest stage (subadults meet ten times as many
zoospores as adults). Products of sums are expanded, so every law is a
weighted sum of products of factors. A law is stored as plain numbers in
the transition’s `RateLaw` (the species it reads, and the expression
flattened), so it travels through `oapply`, `compose_tree` and the
cached composites as data, and one function evaluates it, for the vector
field (section 4) and for the stochastic simulation alike. A law that is
only the product of its transition’s inputs is stored as mass action,
which the exactly simulated phases of the year require.

The factors belong to no model, so a model with other rates needs no
change to the package. Two blocks of a different, made-up model share a
host species `A`: a host dies at a rate that rises with its load S (a
Hill function), and hosts breed while food Q lasts (saturating) and the
young T are not crowded (logistic). Composed with `oapply`, their vector
field is the sum of the laws:

``` julia
host = Briggs2010.Block(:host, [:A, :S, :D], [
    TransitionSpec(:die, [:A], [:D], 0.3, tokens(:A) * hill(:S, 100.0, 2.0))])
births = Briggs2010.Block(:births, [:A, :Q, :T], [
    TransitionSpec(:breed, [:A], [:A, :T], 4.0, tokens(:A) * saturating(:Q, 5.0) * logistic(:T, 50.0))])
cn = CompiledNet([host, births])
for (i, t) in enumerate(cn.transitions)
    l = tprop(cn.net, i)
    println(rpad(t, 6), " rate = ", l.k, " × ", rate_expr(l))
end
u = Dict(:A => 10.0, :S => 50.0, :D => 0.0, :Q => 8.0, :T => 20.0)
du = zeros(length(cn.species))
petri_vectorfield(cn)(du, [u[s] for s in cn.species], cn.k, 0.0)
println("at A = 10, S = 50, Q = 8, T = 20:  ",
        join(["d$s/dt = $(round(du[i]; digits = 3))" for (i, s) in enumerate(cn.species)], ",  "))
```

    die    rate = 0.3 × A × hill(S, 100.0, 2.0)
    breed  rate = 4.0 × A × saturating(Q, 5.0) × logistic(T, 50.0)
    at A = 10, S = 50, Q = 8, T = 20:  dA/dt = -0.6,  dS/dt = 0.0,  dD/dt = 0.6,  dQ/dt = 0.0,  dT/dt = 14.769

What remains fixed is the list of factors. A model whose rate is, say,
divided by a count would need a seventh, though one that serves any
model rather than one model’s events.

## 3. Types, and slots as products

Two further pieces of structure make the composition checkable and the
model written once. Both come from Catlab.

**Types.** A *type net* is a small Petri net whose species are kinds of
species and whose transitions are kinds of events. Briggs et al.’s has
seven species types (the zoospore pool, counts of eggs, metamorphs and
open adult places, a slot’s empty token, its load, and a frog token) and
twenty event types:

``` julia
T = BRIGGS_TYPES
println("| Event type | Inputs → outputs |")
println("|---|---|")
for t in 1:nt(T)
    @printf("| `%s` | %s → %s |\n", tnames(T)[t], join(snames(T)[inputs(T, t)], " + "),
            isempty(outputs(T, t)) ? "∅" : join(snames(T)[outputs(T, t)], " + "))
end
```

| Event type    | Inputs → outputs                    |
|---------------|-------------------------------------|
| `decay`       | Load + Empty → Empty                |
| `establish`   | Pool + Frog → Frog + Load           |
| `uptake`      | Pool + Frog → Frog                  |
| `reinfect`    | Load + Frog → Load + Load + Frog    |
| `clear`       | Load + Frog → Frog                  |
| `shed`        | Load + Frog → Load + Frog + Pool    |
| `bd_die`      | Frog + Load → Empty + Load          |
| `bd_die_open` | Frog + Load → Empty + Load + Places |
| `die`         | Frog → Empty                        |
| `die_open`    | Frog → Empty + Places               |
| `lay`         | Frog → Frog + Eggs                  |
| `hatch`       | Eggs + Empty → Frog                 |
| `settle`      | Meta + Empty → Frog                 |
| `metamorph`   | Frog → Empty + Meta                 |
| `change`      | Frog → Frog                         |
| `promote`     | Frog + Places → Frog                |
| `pool_die`    | Pool → ∅                            |
| `pool_source` | → Pool                              |
| `eggs_lose`   | Eggs → ∅                            |
| `meta_lose`   | Meta → ∅                            |

Every block gives each of its species a type and each of its transitions
an event type, and the typing must be a morphism of Petri nets into the
type net: every arc must go to a species of the type its event expects.
`typing` builds the map and Catlab checks it (`is_natural`), so a
transition wired to the wrong kind of species is an error. Composition
then glues only species of one type. Two blocks that both call a species
`Z`, one meaning the zoospore pool and the other a count of eggs, are
refused:

``` julia
pool_a = Briggs2010.Block(:a, [:Z], [TransitionSpec(:a_die, [:Z], [], 1.0; type = :pool_die)]; types = Dict(:Z => :Pool))
eggs_b = Briggs2010.Block(:b, [:Z], [TransitionSpec(:b_lose, [:Z], [], 1.0; type = :eggs_lose)]; types = Dict(:Z => :Eggs))
try
    Briggs2010.compose([pool_a, eggs_b])
catch e
    println(sprint(showerror, e))
end
```

    species Z is typed Pool in block a but Eggs in block b: composition must not glue them

**Slots as products.** A slot is not written out event by event. It is
the product (`stratify`) of two typed blocks over the type net, computed
by Catlab as a pullback of Petri nets: a species for each pair of
species of one type, a transition for each pair of transitions of one
type. The *mechanism* (`briggs_mechanism`) has one transition per event
type and says once how it fires: mass action, except Bd death, whose
rate is the frog’s token alone. A line’s *structure*
(`briggs_line_structure`) says which stages its frog passes through,
which events each stage has, and their rate constants and extra factors
(a stage’s cap on its load, its Bd death threshold). A product
transition fires at the product of the two constants, times the
mechanism’s law times the structure’s factors, each carried along its
arcs. For the adult line of Fig. 4, whose frog is an adult, a first-year
or a second-year subadult:

``` julia
mech = briggs_mechanism()
str = briggs_line_structure(full, :adult)
product = stratify(mech, str, BRIGGS_TYPES)
@printf("mechanism: %d event types; structure: %d species, %d transitions; product: %d transitions\n",
        length(mech.transitions), length(str.species), length(str.transitions), length(product.transitions))
for t in product.transitions
    startswith(string(t.name), "summer__establish") && println(rpad(t.name, 32), t.law.k, " × ", rate_expr(t))
end
```

    mechanism: 16 event types; structure: 10 species, 29 transitions; product: 29 transitions
    summer__establish_adult_#@adult 1.0e-7 × Z × adult_#
    summer__establish_adult_#@sub1  1.0e-6 × Z × sub1_#
    summer__establish_adult_#@sub2  1.0e-6 × Z × sub2_#

The product’s three establishment transitions, one per stage, change the
state alike (a zoospore becomes a sporangium) and differ only in the
stage token they read and give back. `lump` merges such transitions into
one whose rate is the sum of theirs, with weights relative to the
fastest stage. This is exact, for the ODE and for the stochastic process
alike, since the sum of independent Poisson counts is Poisson. It keeps
a slot whose frog may be at three stages as small as a one-stage slot,
so Fig. 4’s composite has 138,505 transitions rather than about 228,000:

``` julia
slot = briggs_slot_template(full, :adult)
e = only(t for t in slot.transitions if t.name == Symbol("summer__establish_adult_#"))
println(rpad(e.name, 32), e.law.k, " × ", rate_expr(e))
```

    summer__establish_adult_#       1.0e-6 × ν_adult·γ_adult/V/max(ν_adult·γ_adult/V, ν_sub1·γ_sub1/V, ν_sub2·γ_sub2/V) × Z × adult_# + ν_sub1·γ_sub1/V/max(ν_adult·γ_adult/V, ν_sub1·γ_sub1/V, ν_sub2·γ_sub2/V) × Z × sub1_# + ν_sub2·γ_sub2/V/max(ν_adult·γ_adult/V, ν_sub1·γ_sub1/V, ν_sub2·γ_sub2/V) × Z × sub2_#

Each line’s slot is built once, with `#` for the slot’s number, and
renamed for every slot (`rename`, which renames a block’s laws with its
species). In the composite, each law is carried to the species it reads
by its block’s map into the composite, which `oapply` returns, rather
than looked up by name. Built this way, every composite of sections 4 to
7 is identical, array for array, to the one built before these pieces
were added.

**Parameters.** Every rate constant, and every constant inside a law (a
stage’s cap on its load, its Bd death threshold, the weight of a stage
in a lumped event), is an expression in named parameters: `γ_adult` is
the encounter rate of adults, written once, and every transition that
uses it refers to it by name. A block’s parameters are the names in its
expressions, and composition identifies parameters of one name across
blocks, as it identifies species, refusing one name with two values. A
composite is evaluated at other parameter values (`with_parameters`)
without rebuilding a block, so one composite serves every setting of the
same structure (`briggs_at`). The three panels of Fig. 4 differ only in
parameters, every γ and the subadults’ and tadpoles’ Smax, so they share
one composite:

``` julia
small4 = briggs_fullstage(; γ_adult = 1e-6, tad_slots = 6, adult_slots = 4)
small4c = briggs_fullstage(; γ_adult = 1e-3, γ_sub = 1e-3, γ_tad = 1e-3, Smax_sub = 10_000.0, Smax_tad = 10_000.0,
                           tad_slots = 6, adult_slots = 4)
net4 = BriggsNet(small4)
@printf("the Fig. 4 net has %d parameters: %s\n", length(parameter_values(net4.sm.cn)),
        join(sort(collect(keys(parameter_values(net4.sm.cn)))), ", "))
arrays(cn) = (cn.k, cn.consts, cn.inputs, cn.outputs, cn.reads, cn.kind)
@printf("the Fig. 4A net at Fig. 4C's parameters is the Fig. 4C net, array for array: %s\n",
        arrays(briggs_at(net4, small4c).sm.cn) == arrays(BriggsNet(small4c).sm.cn))
```

    the Fig. 4 net has 39 parameters: R, Smax_adult, Smax_sub1, Smax_sub2, Smax_tad1, Smax_tad2, Smax_tad3, V, f_adult, f_sub1, f_sub2, f_tad1, f_tad2, f_tad3, m, pF, γ_adult, γ_sub1, γ_sub2, γ_tad1, γ_tad2, γ_tad3, η, θZ, θ_adult, θ_sub1, θ_sub2, θ_tad1, θ_tad2, θ_tad3, μ, ν_adult, ν_sub1, ν_sub2, ν_tad1, ν_tad2, ν_tad3, σ, ω
    the Fig. 4A net at Fig. 4C's parameters is the Fig. 4C net, array for array: true

What the product contributes here is the mechanism written once, not new
structure. A frog slot holds one frog token and a load count, not
disease compartments, so the mechanism has one species of each type, and
the product has the shape of the structure. In a model whose disease has
compartments, such as susceptible and infected frogs, the same product
would also multiply them by the stages.

## 4. Fig. 2: Bd growth from the composed dynamics

Read deterministically (each transition at its rate constant times its
law), the composite is an ODE: for N frogs, exactly Briggs et al.’s
equations dSᵢ/dt = (νγ/V)Z + (ηνf − σ)Sᵢ and dZ/dt = Σ η(1 − f)Sᵢ −
(γN/V)Z − μZ. Their Fig. 2C plots, against N, the growth rate λ of Bd
(the largest eigenvalue of this linear system) and the days a frog’s
load takes to reach Smax. Both are computed here from the composite of
100 slots with N of them occupied: λ from the Jacobian of its vector
field at S = Z = 0, and the days by solving the ODE from one sporangium
per frog.

The ODE is composed, not only read off the composite net. Each block,
read deterministically, is an open dynamical system (`open_system`): its
states are the counts of its species, each a port, and its dynamics are
its own transitions’. Open systems compose along a wiring diagram that
joins ports of the same name (`compose_systems`): the composite’s states
are the pushout of the boxes’ states over the junctions, computed by
Catlab, and its vector field is the sum of the boxes’. This is the
composition of “resource sharers” in AlgebraicDynamics.jl, written here
(`src/systems.jl`) because that package’s release needs an older Catlab
and composes only ODEs, and because its composite recomputes the pushout
at every evaluation, which made it 70 times slower than the compiled net
here. Every map is computed once, when the systems are composed, and the
blocks’ laws are re-indexed into one compiled net on the composite’s
states, so the composed system evaluates as fast as the compiled net.
The same composite is also a jump process (`system_problem`), used in
the next subsection. The curves below are computed from the composed
system; the compiled net’s vector field gives the same growth rates, as
a check.

``` julia
# the summer's ODE, composed: each block an open system, glued along the wiring diagram
sys2 = compose_systems([b.name => open_system(b; phases = (:summer,)) for b in briggs_blocks(fig2)])
rhs! = system_vectorfield(sys2)
idx2 = Dict(x => i for (i, x) in enumerate(sys2.states))
X2, S2 = [idx2[Symbol(:frog_, j)] for j in 1:100], [idx2[Symbol(:S_frog_, j)] for j in 1:100]
# the check: the compiled composite net's vector field, on the same states
bn2 = BriggsNet(fig2)
cn2 = bn2.sm.cn
ksummer = [p == :summer ? cn2.k[i] : 0.0 for (i, p) in enumerate(cn2.phase)]
pos2 = [bn2.idx[x] for x in sys2.states]
compiled! = Briggs2010.petri_vectorfield(cn2)
function compiled_rhs!(du, u, p, t)
    U = zeros(length(cn2.species)); U[pos2] = u
    D = similar(U); compiled!(D, U, ksummer, t)
    du .= D[pos2]
end
function pond(N)                       # N live frogs, the other slots empty
    u = zeros(length(sys2.states))
    for j in 1:100
        u[idx2[Symbol(j <= N ? :frog_ : :E_frog_, j)]] = 1
    end
    return u
end
function growth_rate(N, field! = rhs!)  # largest eigenvalue of the Jacobian in (S₁…S_N, Z)
    p = nothing
    u0, vars = pond(N), vcat(S2[1:N], idx2[:Z])
    f0 = similar(u0); field!(f0, u0, p, 0.0)
    J = zeros(length(vars), length(vars))
    for (c, v) in enumerate(vars)      # the field is affine in S and Z here: exact differences
        u = copy(u0); u[v] += 1
        fu = similar(u); field!(fu, u, p, 0.0)
        J[:, c] = (fu .- f0)[vars]
    end
    return maximum(real, eigvals(J))
end
function days_to_lethal(N)             # from one sporangium per frog
    u0 = pond(N); u0[S2[1:N]] .= 1
    sol = solve(ODEProblem(rhs!, u0, (0.0, 600.0), nothing), Tsit5(); abstol = 1e-8, reltol = 1e-8)
    i = findfirst(u -> u[S2[1]] >= br["Smax"], sol.u)
    i === nothing && return NaN
    a, b = sol.t[i-1], sol.t[i]
    for _ in 1:40
        m = (a + b) / 2; sol(m)[S2[1]] >= br["Smax"] ? (b = m) : (a = m)
    end
    return b
end
fig2c = briggs2010_fig2c()
dλ = [abs(growth_rate(round(Int, n)) - v) for (n, v) in zip(fig2c.λ.N, fig2c.λ.value) if abs(n - round(n)) < 1e-6]
Nλ = 1:100
λs = growth_rate.(Nλ)
Nstar = Nλ[findfirst(>(0), λs)] - 1 + -λs[findfirst(>(0), λs) - 1] / (λs[findfirst(>(0), λs)] - λs[findfirst(>(0), λs) - 1])
@printf("λ crosses 0 at N = %.2f frogs (legend: \"~%g frogs\")\n", Nstar, br["published"]["density_threshold"])
λc = growth_rate.(Nλ, compiled_rhs!)
@printf("the compiled net's field gives the same λ at every N: largest difference %.1e per day\n",
        maximum(abs.(λc .- λs)))
Nd = 30:5:100
dd = days_to_lethal.(Nd)
nothing
```

    λ crosses 0 at N = 23.15 frogs (legend: "~20 frogs")
    the compiled net's field gives the same λ at every N: largest difference 0.0e+00 per day

``` julia
pa = plot(fig2c.λ.N, fig2c.λ.value; color = REF, linewidth = 6, alpha = 0.45,
    label = "Briggs et al. Fig. 2C", xlabel = "number of frogs, N", ylabel = "Bd growth rate λ (per day)",
    ylim = (-0.2, 0.3), xlim = (0, 100), legend = :bottomright, title = "growth rate")
plot!(pa, Nλ, λs; color = C1, label = "composed system: Jacobian")
hline!(pa, [0.0]; color = :black, linewidth = 0.5, label = "")
pb = plot(fig2c.days.N, fig2c.days.value; color = REF, linewidth = 6, alpha = 0.45,
    label = "Briggs et al. Fig. 2C", xlabel = "number of frogs, N", ylabel = "days to reach Smax",
    ylim = (0, 400), xlim = (0, 100), legend = :topright, title = "time to lethal load")
scatter!(pb, Nd, dd; color = C1, markersize = 4, markerstrokewidth = 0, label = "composed system: ODE solution")
plot(pa, pb; layout = (1, 2), size = (860, 340))
```

![](briggs2010_files/figure-commonmark/cell-14-output-1.svg)

The composite’s curves lie on the paper’s: the growth rate changes sign
at the density threshold, about 23 frogs (the legend rounds it to
“~20”). Below it a frog loses its infection; above it loads grow until
frogs die, and sooner the more frogs there are. The curves come from the
same per-frog net that the stochastic figures below use.

Fig. 2B shows the growth rate on a single frog with no feedback from the
pool, ηνf − σ, over f and ν. In the composite it is the diagonal entry
of the Jacobian for a frog’s sporangia:

``` julia
fig2b = briggs2010_fig2b()
onefrog = BriggsSetting(; variant = :unstructured, stages = fig2.stages, η = br["eta"], σ = br["sigma"],
                    μ = br["mu"], V = br["V"], θZ = 0.1, R = 4.0, K = 1, slots = Dict(:frog => 1))
bn1 = BriggsNet(onefrog)
X1, S1 = briggs_stage_indices(bn1, :frog)
function self_growth(f, ν)             # ∂(dS/dt)/∂S of one frog: the one-frog net at f and ν
    cn = with_parameters(bn1.sm.cn, Dict(:f_frog => f, :ν_frog => ν))
    k = [p == :summer ? cn.k[i] : 0.0 for (i, p) in enumerate(cn.phase)]
    r! = Briggs2010.petri_vectorfield(cn)
    u0 = zeros(length(cn.species)); u0[X1[1]] = 1
    f0, f1 = similar(u0), similar(u0)
    r!(f0, u0, k, 0.0); u1 = copy(u0); u1[S1[1]] = 1; r!(f1, u1, k, 0.0)
    return f1[S1[1]] - f0[S1[1]]
end
levels = [-0.15, 0.0, 0.15, 0.3, 0.45]
dev = sort([minimum(abs.(self_growth(f, ν) .- levels)) for (f, ν) in zip(fig2b.f, fig2b.ν)])
@printf("%d digitised points of Fig. 2B: median distance to the nearest contour level %.4f per day\n",
    length(dev), dev[end ÷ 2])
fs, νs = range(0.001, 0.25; length = 60), range(0.001, 0.2; length = 60)
pc = scatter(fig2b.f, fig2b.ν; color = REF, markersize = 2.5, markerstrokewidth = 0, alpha = 0.6,
    label = "Briggs et al. Fig. 2B (digitised)", xlabel = "reinfection fraction, f",
    ylabel = "fraction encysting, ν", xlim = (0, 0.25), ylim = (0, 0.2), legend = :outerbottom,
    legend_columns = 2, size = (600, 500))
contour!(pc, fs, νs, [self_growth(f, ν) for ν in νs, f in fs]; levels, color = C1,
    linewidth = 1.5, colorbar = false, contour_labels = true)
plot!(pc, [NaN], [NaN]; color = C1, label = "composite: growth on one frog")
```

    1157 digitised points of Fig. 2B: median distance to the nearest contour level 0.0018 per day

![](briggs2010_files/figure-commonmark/cell-15-output-2.svg)

### Composing with a model that is not a Petri net

A box of the wiring diagram need not be a Petri net. Any open system
with the right ports can fill it, written however suits it
(`FunctionSystem`), and composes with the frog slots at the states they
share. Here a made-up reservoir population of R hosts that tolerate Bd
is written directly, as the four jumps of its events on the zoospores Z
and its own sporangia L: the hosts take up zoospores (a fraction ν
becomes sporangia), lose sporangia at rate σᵣ, and each sporangium
releases η zoospores a day. Its ODE is derived from the jumps, as a
net’s is from its transitions: each state changes at the sum, over the
jumps, of rate times change. So, like a frog slot, it has both readings
from one description, and they cannot disagree. Glued to a pond of 40
frog slots at Z, it moves the density threshold. A reservoir that holds
its infection (R = 20, σᵣ = 0.4) adds zoospores and lowers the
threshold. One that clears it fast (R = 50, σᵣ = 1) mostly removes
zoospores and raises it:

``` julia
η, σ, V, γ, ν = br["eta"], br["sigma"], br["V"], br["gamma"], br["nu"]
K40 = 40
pond40 = briggs_blocks(BriggsSetting(; variant = :unstructured, η, σ, μ = br["mu"], V, stages = fig2.stages,
                                     θZ = 0.1, R = 4.0, K = K40, slots = Dict(:frog => K40)))
frogs = [b.name => open_system(b; phases = (:summer,)) for b in pond40]
# R tolerant hosts on (Z, L): four jumps, from which the ODE is derived
reservoir(R, σr) = FunctionSystem([:Z, :L];
    jumps = [FunctionJump((u, p, t) -> ν * γ * R * u[1] / V, [1 => -1, 2 => 1]; reactants = [1 => 1]),
             FunctionJump((u, p, t) -> (1 - ν) * γ * R * u[1] / V, [1 => -1]; reactants = [1 => 1]),
             FunctionJump((u, p, t) -> σr * u[2], [2 => -1]; reactants = [2 => 1]),
             FunctionJump((u, p, t) -> η * u[2], [1 => 1]; reactants = [2 => 1])])
occupied(sys, N) = (idx = Dict(x => i for (i, x) in enumerate(sys.states));
                    u = zeros(length(sys.states));
                    foreach(j -> u[idx[Symbol(j <= N ? :frog_ : :E_frog_, j)]] = 1, 1:K40); (u, idx))
function λ_curve(boxes)                 # Bd's growth rate with N of the 40 slots occupied
    sys = compose_systems(boxes)
    f! = system_vectorfield(sys)
    map(0:K40) do N
        u0, idx = occupied(sys, N)
        vars = vcat([idx[Symbol(:S_frog_, j)] for j in 1:N], idx[:Z], haskey(idx, :L) ? [idx[:L]] : Int[])
        f0 = similar(u0); f!(f0, u0, nothing, 0.0)
        J = zeros(length(vars), length(vars))
        for (c, v) in enumerate(vars)
            u = copy(u0); u[v] += 1; fu = similar(u); f!(fu, u, nothing, 0.0)
            J[:, c] = (fu .- f0)[vars]
        end
        maximum(real, eigvals(J))
    end
end
crossing(ls) = (i = findfirst(>(0), ls); (i - 2) - ls[i-1] / (ls[i] - ls[i-1]))
curves = [("frogs alone", frogs, REF),
          ("with a reservoir that holds its infection", vcat(frogs, [:reservoir => reservoir(20, 0.4)]), C2),
          ("with a reservoir that clears it", vcat(frogs, [:reservoir => reservoir(50, 1.0)]), C1)]
pr = plot(; xlabel = "number of frogs, N", ylabel = "Bd growth rate λ (per day)", xlim = (0, K40),
          ylim = (-0.3, 0.12), legend = :bottomright, size = (640, 320))
for (label, boxes, col) in curves
    ls = λ_curve(boxes)
    plot!(pr, 0:K40, ls; color = col, label = @sprintf("%s: threshold %.1f frogs", label, crossing(ls)))
end
hline!(pr, [0.0]; color = :black, linewidth = 0.5, label = "")
pr
```

![](briggs2010_files/figure-commonmark/cell-16-output-1.svg)

The same composites are jump processes. With 20 frogs, below the
threshold of frogs alone but above that with the reservoir that holds
its infection, one frog infected with 10 sporangia, and 40 stochastic
summers of each:

``` julia
using JumpProcesses: SimpleExplicitTauLeaping
using Random: Xoshiro
for (label, boxes) in (("frogs alone", frogs), ("with the reservoir", vcat(frogs, [:reservoir => reservoir(20, 0.4)])))
    sys = compose_systems(boxes)
    u0, idx = occupied(sys, 20)
    u0[idx[:S_frog_1]] = 10
    ends = [solve(system_problem(sys, u0; tspan = (0.0, 100.0), rng = Xoshiro(r)),
                  SimpleExplicitTauLeaping(; epsilon = 0.01); saveat = [50.0, 100.0]).u[end] for r in 1:40]
    bd = count(u -> sum(u[idx[Symbol(:S_frog_, j)]] for j in 1:K40) + u[idx[:Z]] + (haskey(idx, :L) ? u[idx[:L]] : 0.0) > 0, ends)
    @printf("%-20s Bd still present at day 100 in %d of 40 summers\n", label, bd)
end
```

    frogs alone          Bd still present at day 100 in 8 of 40 summers
    with the reservoir   Bd still present at day 100 in 27 of 40 summers

The frog slots are the same blocks as above; only the reservoir is new,
and nothing about it is a Petri net. A model at another level, such as a
population model of another species or one with a genetic layer, would
fill a box the same way. A model with only a deterministic reading, such
as a discretised partial differential equation, is given as a vector
field instead of jumps: it composes into the ODE, and the jump process
refuses it rather than leave it out.

## 5. The year: summer, winter and spring as phases of one net

Figs. 3 and 4 are stochastic and run for years. Following the SI
Methods, each year has a 100-day summer, in which the Bd events above
happen, then a winter and a spring:

- **Winter.** Each frog survives with probability θ (binomial), each
  zoospore with probability θZ. No Bd events.
- **Spring.** Each adult has Poisson(R) offspring. In the unstructured
  model they are new frogs, and any beyond the ceiling of K frogs are
  lost. In the stage-structured models they are tadpoles; tadpoles
  metamorphose with probability m and lose their infection doing so;
  adults are capped at K.

Each of these events is a transition of the frog’s slot, and each
transition carries, as data, the phase of the year in which it fires;
the composite carries each transition’s phase along the gluing maps, as
it does its law. A phase is an object (`Phase`: its name, its duration,
and whether it is τ-leaped or simulated exactly), and a year is a
sequence of them (`briggs_year`). Each phase is a step of the state: the
composite with only that phase’s transitions, run for its duration. A
year is the composition of its steps. `simulate_briggs` takes the year
as an argument, so a year with another phase (a drought, a treatment) or
in another order is another vector of `Phase`s, with no change to the
simulator:

``` julia
println("| Variant | Phases of a year, in order (τ-leaped in bold) |")
println("|---|---|")
for setting in (fig2, tad, full)
    names = [(ph.method == :tau ? "**$(ph.name)**" : string(ph.name)) *
             (ph.duration == 1 ? "" : " ($(round(Int, ph.duration)) days)") for ph in briggs_year(setting)]
    println("| ", setting.variant, " | ", join(names, " → "), " |")
end
```

| Variant | Phases of a year, in order (τ-leaped in bold) |
|----|----|
| unstructured | **summer** (100 days) → winter → **decay** → lay → place → clean |
| tadpole | **summer** (100 days) → winter → lay → metamorph → **decay** → recruit → place → clean |
| fullstage | **summer** (100 days) → winter → choose → lay → lay_end → recruit → lose → age_sub → metamorph → age_tad2 → meta_survive → **decay** → meta_place → age_tad1 → place → clean |

Phases run for one time unit, except the summer. A frog dies over the
winter at rate −ln θ, so it survives the phase with probability exactly
θ; a frog lays eggs (a count species) at rate R, so it lays a Poisson(R)
number; eggs fill empty slots (eggs + E → frog) fast until either runs
out, so the ceiling K is the number of slots, and the eggs left over are
lost. Phases in bold move millions of tokens (zoospores, sporangia) and
are simulated by adaptive τ-leaping (Cao et al. 2006); the others move
single frogs and counts, about 10⁴ events a year, and are simulated
exactly with JumpProcesses’ `Direct` method. `test/briggs2010.jl` checks
that a year gives the distributions the SI Methods state: for 100 frogs,
next year’s number has the mean and variance of N + Poisson(4N) with N ~
Binomial(100, 0.9).

The paper discretises time and draws Poisson numbers of sporangia and
zoospores at low numbers; here the summer is the continuous-time Markov
process of the same events, which the τ-leaping approximates. Both are
stochastic versions of the same equations; small differences in how
often a light infection is lost by chance are to be expected.

## 6. Fig. 3: persistence in three model variants

Fig. 3 runs each variant for 10 years from a population at its ceiling
with one infected frog and no zoospores, and maps the fraction of runs
in which both frogs and Bd are still present, over the reinfection
fraction f and the encounter rate γ. The three variants are

- **A, B: unstructured.** 100 frogs at most, R = 4, θF = 0.9, θZ = 0.1,
  ν = 0.1.
- **C, D: with an external source of zoospores.** As A, plus Poisson(εZ
  = 1,000) zoospores a day.
- **E, F: with a long-lived tadpole stage.** Up to 100 adults, R = 40
  tadpoles each, tadpoles 100 times as exposed (γ_tadpole = 100
  γ_adult), not killed by Bd but with loads capped at Smax, θ_tadpole =
  0.2, m = 0.5.

The runs were made by `scripts/briggs2010_fig3.jl`, on a coarser grid
and with fewer runs per point than the paper’s 100 (the counts are in
the plots’ notes).

``` julia
function persistence_map(file, title; ylabel = "encounter rate γ", star = nothing)
    d = readcsv(file)
    fs, γs = sort(unique(d["f"])), sort(unique(d["gamma"]))
    P = fill(NaN, length(γs), length(fs))
    for i in eachindex(d["f"])
        P[findfirst(==(d["gamma"][i]), γs), findfirst(==(d["f"][i]), fs)] = d["both"][i] / d["runs"][i]
    end
    plt = heatmap(fs, log10.(γs), P; color = RAMP, clims = (0, 1), xlabel = "reinfection fraction, f",
        ylabel = "log₁₀ " * ylabel, title, colorbar_title = "P(frogs and Bd persist)", size = (520, 400))
    star === nothing || scatter!(plt, [star[1]], [log10(star[2])]; marker = :star5, markersize = 9,
        color = C2, markerstrokewidth = 0, label = "")
    return plt, d
end
nothing
```

### A and B: unstructured host population

``` julia
pA, dA = persistence_map("fig3a.csv", "A: unstructured"; star = (0.15, 1e-6))
pA
```

![](briggs2010_files/figure-commonmark/cell-20-output-1.svg)

The paper’s map has two narrow regions where frogs and Bd persist
together: an arm at low reinfection (f around 0.05–0.15) reaching up to
γ ≈ 10⁻³, and a band at γ ≈ 10⁻⁶ that runs from f ≈ 0.15 to about 0.4,
where the starred parameters sit. Above both, Bd drives the frogs (and
itself) extinct; below them, Bd dies out and the frogs persist. The
composite’s map has the same two regions in the same places: 28 of 40
runs persist at f = 0.1, γ = 3.2 × 10⁻⁴ (2 at γ = 10⁻³), and 36, 25 and
14 of 40 at f = 0.2, 0.3 and 0.4 with γ = 10⁻⁶. Everywhere else almost
no run keeps both. On this coarser grid the arm shows only at f = 0.1;
the paper’s finer grid places it between f ≈ 0.05 and 0.15.

``` julia
function within_season(file, title; ylim = (1, 1e4))
    d = readcsv(file)
    frogs = sort(unique(d["frog"]))
    plt = plot(; xlabel = "day of the summer", ylabel = "sporangia per frog", yscale = :log10, ylim,
        title, legend = false, size = (520, 360))
    for j in frogs
        i = findall(==(j), d["frog"])
        plot!(plt, d["day"][i], max.(d["S"][i], 1); color = REF, linewidth = 0.6, alpha = 0.5)
    end
    # three highlighted frogs, as in the paper: the one whose load climbs highest, the one
    # that starts lowest, and the one that most often loses and regains its infection
    load(j) = d["S"][findall(==(j), d["frog"])]
    long = [j for j in frogs if length(load(j)) >= 90]     # alive most of the summer
    hi = argmax(j -> last(load(j)), isempty(long) ? frogs : long)
    lo = argmin(j -> first(load(j)) + (j == hi) * 1e9, frogs)
    switches(j) = count(diff(load(j) .> 0) .!= 0)
    sw = argmax(j -> switches(j) - (j in (hi, lo)) * 1e9, frogs)
    for (j, col) in zip((hi, lo, sw), (C1, C2, C3))
        i = findall(==(j), d["frog"])
        plot!(plt, d["day"][i], max.(d["S"][i], 1); color = col, linewidth = 1.8)
    end
    return plt
end
within_season("fig3b.csv", "B: loads through one summer (f = 0.15, γ = 10⁻⁶)")
```

![](briggs2010_files/figure-commonmark/cell-21-output-1.svg)

As in the paper’s panel B, the frogs fall into two groups within one
summer: loads that grow steadily towards Smax, so that those frogs die
(39 of the 100 alive at the start of this summer), and loads that stay
low, repeatedly lost and regained (13 frogs never carry more than 30
sporangia).

### C and D: an external source of zoospores

``` julia
pC, dC = persistence_map("fig3c.csv", "C: external source"; star = (0.1, 1e-4))
pC
```

![](briggs2010_files/figure-commonmark/cell-22-output-1.svg)

With a steady supply of zoospores Bd can never die out, so the map shows
where the frogs survive it. In the paper they do below a U-shaped
boundary: γ ≈ 10⁻³ at f = 0, falling to about 2 × 10⁻⁶ at f ≈ 0.25, and
rising again to about 4 × 10⁻⁵ at f = 1 (read from the figure). The
composite’s boundary has the same shape and nearly the same values: all
40 runs persist up to γ = 10⁻³ at f = 0 and 3.2 × 10⁻⁴ at f = 0.1, only
up to 10⁻⁶ for f = 0.2–0.4, then up to 3.2 × 10⁻⁶ at f = 0.5–0.6, 10⁻⁵
at f = 0.8 and 10⁻⁴ at f = 1. The change is sharp: within one or two
steps of the grid (half a decade each), from all 40 runs persisting to
none.

``` julia
within_season("fig3d.csv", "D: loads through one summer (f = 0.1, γ = 10⁻⁴)"; ylim = (1, 1e3))
```

![](briggs2010_files/figure-commonmark/cell-23-output-1.svg)

This is the pattern the paper links to the persistent populations it
studied in the field: frogs that repeatedly gain and lose infection and
never carry heavy loads. In this summer, 96 of the 100 frogs are
infected at some point, but the typical frog carries no sporangia on 78%
of the days, and none carries more than 37.

### E and F: a long-lived tadpole stage

A full map of this variant is out of reach on a laptop: each run follows
about 4,000 tadpoles, and where Bd persists their loads sit at the cap
all summer, so a 10-year run takes from a few minutes to an hour, and a
64-point map with 10 runs per point would take most of a day. Instead,
`scripts/briggs2010_fig3.jl tadpole-check` runs 3 replicates at 10
points chosen inside, above and below the region where the paper’s Fig.
3E shows frogs and Bd persisting (the regions are read by eye from that
figure). The question is whether the composite puts the same outcome in
the same place.

``` julia
dE = readcsv("fig3e_check.csv")
pE = plot(xlabel = "reinfection fraction, f", ylabel = "log₁₀ encounter rate γ_adult", xlim = (-0.05, 1.05),
    ylim = (-11, -1), title = "E: long-lived tadpoles, spot check", size = (520, 400), legend = :topright)
for (region, marker) in (("persist", :circle), ("extinct", :utriangle), ("Bd lost", :dtriangle))
    i = findall(==(region), dE["paper"])
    scatter!(pE, dE["f"][i], log10.(dE["gamma"][i]); zcolor = dE["both"][i] ./ dE["runs"][i], color = RAMP,
        clims = (0, 1), marker, markersize = 9, markerstrokecolor = :black, markerstrokewidth = 0.5,
        label = "", colorbar_title = "P(frogs and Bd persist)")
    scatter!(pE, [NaN], [NaN]; marker, color = REF, markersize = 7, markerstrokewidth = 0,
        label = "paper: " * (region == "persist" ? "frogs and Bd persist" : region == "extinct" ? "frogs and Bd extinct" : "Bd extinct, frogs persist"))
end
pE
```

![](briggs2010_files/figure-commonmark/cell-24-output-1.svg)

``` julia
println("| f | γ_adult | paper's Fig. 3E | runs | frogs and Bd persist | frogs only | Bd only | neither |")
println("|---:|---:|---|---:|---:|---:|---:|---:|")
for i in eachindex(dE["f"])
    @printf("| %g | %.0e | %s | %d | %d | %d | %d | %d |\n", dE["f"][i], dE["gamma"][i], dE["paper"][i],
        dE["runs"][i], dE["both"][i], dE["frogs_only"][i], dE["bd_only"][i], dE["neither"][i])
end
```

| f | γ_adult | paper’s Fig. 3E | runs | frogs and Bd persist | frogs only | Bd only | neither |
|---:|---:|----|---:|---:|---:|---:|---:|
| 0.05 | 1e-06 | persist | 3 | 3 | 0 | 0 | 0 |
| 0 | 1e-04 | persist | 3 | 3 | 0 | 0 | 0 |
| 0.05 | 1e-03 | persist | 3 | 3 | 0 | 0 | 0 |
| 0.3 | 1e-07 | persist | 3 | 3 | 0 | 0 | 0 |
| 0.5 | 1e-08 | persist | 3 | 3 | 0 | 0 | 0 |
| 0.8 | 1e-09 | persist | 3 | 2 | 1 | 0 | 0 |
| 0.05 | 1e-02 | extinct | 3 | 3 | 0 | 0 | 0 |
| 0.5 | 1e-05 | extinct | 3 | 0 | 1 | 0 | 2 |
| 0.8 | 1e-05 | extinct | 3 | 0 | 0 | 0 | 3 |
| 0 | 1e-08 | Bd lost | 3 | 0 | 3 | 0 | 0 |

At 9 of the 10 points the composite gives the paper’s outcome in all or
most runs. Inside the region where the paper shows persistence, frogs
and Bd persist in 17 of 18 runs; at two points above it, frogs and Bd
die out in 5 of 6 runs; below it, Bd dies out and the frogs remain in
all 3. (The two runs that differ lose Bd early: one infected frog does
not always start an epidemic.)

The exception is the highest encounter rate, f = 0.05 and γ_adult =
10⁻², where the paper shows extinction and the composite shows
persistence in all three runs. There tadpoles, 100 times as exposed,
meet zoospores at rate 1 per day each; about 4,000 of them take up
nearly every zoospore within minutes of its release, so the pool stays
small. Adults’ loads then settle where infection from that pool balances
loss, about 1,400 sporangia by the model’s equations, well below their
Smax of 10,000, and they survive to breed. The paper does not give
enough detail to tell why its model differs here: its legend for this
panel lists an unexplained “γ = 0.01”, and it may treat the zoospores
taken up by tadpoles differently.

``` julia
within_season("fig3f.csv", "F: adult loads through one summer (f = 0.05, γ_adult = 10⁻⁶)"; ylim = (10, 1e3))
```

![](briggs2010_files/figure-commonmark/cell-26-output-1.svg)

As in the paper’s panel F, adults carry steady loads that never come
near their Smax: the loads drop over the first ten days of the summer
(median 280 at day 10), then settle at about 400–500 sporangia for the
rest of it. The paper’s adults dip at the same time and settle near 400.
With f = 0.05 a sporangium does not replace itself on its own frog, so
these loads are held up by zoospores from the tadpoles, the reservoir
the paper describes; no adult dies of Bd.

## 7. Fig. 4: the full stage structure

The last variant has the life cycle of *R. muscosa*/*R. sierrae*: three
tadpole year classes (each tadpole spends 2 or 3 years as a tadpole),
two subadult year classes and adults, each with its own Bd parameters.
Adults are capped at K = 100, filled each spring from second-year
subadults; tadpoles’ loads are capped at their Smax; a quarter of the
adults breed each year, with Poisson(100) tadpoles. The three panels
differ only in how much each stage meets zoospores and in the lethal
loads: in A adults meet few zoospores (γ_adult = 10⁻⁶, subadults 10×,
tadpoles 100×; subadults and tadpoles have Smax = 1,000), in B 100 times
as many, and in C all stages meet zoospores at γ = 10⁻³ with Smax =
10,000.

Each run starts with 100 uninfected adults; after 19 Bd-free years, in
which the stage structure fills, one adult with 10 sporangia enters at
the start of year 20 (the dashed line). The paper does not say how Bd is
introduced. `scripts/briggs2010_fig4.jl` made three runs per panel. The
figure shows the first in full and the other two faintly; numbers are
counted at the end of each summer, after the summer’s Bd deaths, and the
first nine years, while the stage structure fills from the initial
adults, are left out. Mean loads (per frog of the stage, infected or
not) are read at both ends of each summer: at the start of year *y* and
at its end, drawn at *y* + ½, so each summer’s rise is one segment.

``` julia
function fig4_panel(p, title)
    d = readcsv("fig4$(p)_years.csv")
    seeds = sort(unique(d["seed"]))
    took = [s for s in seeds if any(d["Z"][i] > 0 for i in findall(==(s), d["seed"]) if d["year"][i] >= 21)]
    main = isempty(took) ? first(seeds) : first(took)
    rows = [plot(; ylabel = "adults", title), plot(; ylabel = "subadults"), plot(; ylabel = "tadpoles"),
            plot(; ylabel = "zoospores (10⁶)"),
            plot(; ylabel = "mean load", xlabel = "year", yscale = :log10, ylim = (0.05, 2e4))]
    for s in sort(seeds; by = ==(main))           # the first-shown run last, on top
        i = [k for k in findall(==(s), d["seed"]) if d["year"][k] >= 10]
        y = d["year"][i]
        a, lw, lab = s == main ? (1.0, 2, true) : (0.25, 1, false)
        plot!(rows[1], y, d["adult_end"][i]; color = :black, alpha = a, linewidth = lw, label = "")
        plot!(rows[2], y, [d["sub1_end"][i] d["sub2_end"][i]]; color = C2, alpha = a, linewidth = lw,
              linestyle = [:solid :dash], label = lab ? ["sub1" "sub2"] : "")
        plot!(rows[3], y, [d["tad1_end"][i] d["tad2_end"][i] d["tad3_end"][i]]; color = [C3 C3 C4], alpha = a,
              linewidth = lw, linestyle = [:solid :dash :solid], label = lab ? ["tad1" "tad2" "tad3"] : "")
        plot!(rows[4], y, d["Z"][i] ./ 1e6; color = C1, alpha = a, linewidth = lw, label = "")
        # mean load at the start of each summer (at year y) and at its end (at y + 0.5), so each
        # summer's rise is one segment; 0 (no Bd) and NaN (no frogs) are gaps, and markers keep
        # runs of one or two points visible
        load(x) = [isfinite(v) && v > 0 ? v : NaN for v in x]
        interleave(a, b) = vec(permutedims([a b]))
        season(st) = load(interleave(d["S0_$st"][i], d["S_$st"][i]))
        s == main && plot!(rows[5], interleave(y, y .+ 0.5), [season("adult") season("sub1") season("tad2")];
                           color = [:black C2 C3], linestyle = [:solid :dash :dot], markershape = :circle,
                           markersize = 2.5, markerstrokewidth = 0, label = ["adults" "sub1" "tad2"])
    end
    vline!.(rows, Ref([20]); color = :black, linestyle = :dash, linewidth = 1, label = "")   # Bd arrives
    annotate!(rows[1], 18.5, ylims(rows[1])[2] / 2, text("Bd arrives", 7, :black; rotation = 90))   # left of the year-19-to-20 segments
    plot(rows...; layout = (5, 1), size = (600, 760), legend = :outerright), d, seeds, took
end
pA4, dA4, seedsA, tookA = fig4_panel("a", "A: γ_adult = 10⁻⁶")
pA4
```

![](briggs2010_files/figure-commonmark/cell-27-output-1.svg)

The paper’s run A persists: after Bd arrives in year 20, adults fall to
30–40 within about 15 years and then fluctuate, tadpoles carry loads at
their cap of 1,000, and the pool holds 2–5 × 10⁷ zoospores. All three
runs of the composite do the same: adults fall to 31–38 by year 30 and
then fluctuate between about 30 and 90; the pool holds 2–6 × 10⁷
zoospores. Bd took hold in every run. As in the paper, subadults now
rarely survive a summer: each spring several hundred first-year
subadults metamorphose, and by the end of most summers none are left,
though in some years a few hundred survive (the bumps in the subadult
panel). Adults are recruited only in the years when second-year
subadults survive.

``` julia
function year51(seed, title)
    d = readcsv("fig4a_year51_seed$seed.csv")
    ps = map((("adult", "adults", :black), ("sub1", "first-year subadults", C2))) do (st, label, col)
        i = findall(==(st), d["stage"])
        plt = plot(; yscale = :log10, ylim = (10, 3e3), xlim = (0, 100), ylabel = "sporangia, $label",
                   legend = false, title = st == "adult" ? title : "")
        frogs = unique(d["frog"][i])
        # a frog's line, dropping to the bottom on the day it is gone (as in the paper)
        line(j) = (k = i[d["frog"][i] .== j]; x = d["day"][k]; y = max.(d["S"][k], 1);
                   last(x) < 100 ? (vcat(x, last(x) + 1), vcat(y, 10)) : (x, y))
        for j in frogs
            plot!(plt, line(j)...; color = REF, linewidth = 0.5, alpha = 0.4)
        end
        for j in frogs[1:min(2, end)]          # two highlighted frogs, as in the paper
            plot!(plt, line(j)...; color = col, linewidth = 2)
        end
        hline!(plt, [st == "adult" ? 10_000 : 1_000]; color = REF, linestyle = :dash, linewidth = 1)
        plt
    end
    iz = findall(==("Z"), d["stage"])
    pz = plot(d["day"][iz], d["S"][iz] ./ 1e6; color = C1, ylabel = "zoospores (10⁶)", ylim = (0, 60),
              xlabel = "day within year 51", legend = false)
    hline!(pz, [25]; color = REF, linestyle = :dot, linewidth = 1)
    return [ps..., pz]
end
a, b = year51(2, "run 2"), year51(3, "run 3")
plot(a[1], b[1], a[2], b[2], a[3], b[3]; layout = (3, 2), size = (860, 620))
```

![](briggs2010_files/figure-commonmark/cell-28-output-1.svg)

In the summer of year 51 the paper shows adult loads in a band around
100 sporangia, and first-year subadults starting clean, climbing to
their Smax of 1,000 within about a month and dying between days 30 and
80, while the pool rises from about 2 × 10⁷ to 4.7 × 10⁷ zoospores. Run
2 (left) does the same: adult loads stay around 100–200, the pool rises
from 2.0 × 10⁷ to 3.6 × 10⁷, and all 568 first-year subadults die within
the summer, half of them by day 41.

Whether they do depends on that year’s zoospores. A subadult’s load
settles where infection from the pool balances its loss, at S\* = νγ_sub
Z / (σ − ηνf) = 4 × 10⁻⁵ Z, so it reaches Smax = 1,000 only if Z exceeds
about 2.5 × 10⁷ (the dotted line). In run 3 (right) year 51 falls at a
low point of the pool, 2.3 × 10⁷, and only 16 of 321 subadults die. Over
all years and runs of panel A the threshold holds: in the 77 summers
with more than 2.5 × 10⁷ zoospores, on average 7% of first-year
subadults survive; in the 16 with fewer, 79% do. The paper’s year 51 is
a high one, after its adults recovered to about 90.

``` julia
pB4, dB4, seedsB, tookB = fig4_panel("b", "B: γ_adult = 10⁻⁴")
pC4, dC4, seedsC, tookC = fig4_panel("c", "C: γ = 10⁻³ for all stages")
plot(pB4, pC4; layout = (1, 2), size = (1100, 700))
```

![](briggs2010_files/figure-commonmark/cell-29-output-1.svg)

In B, with adults meeting 100 times as many zoospores, the paper shows a
slow decline: adults, subadults and tadpoles fall steadily after year 20
towards extinction by year 50, with about 1.5 × 10⁶ zoospores. The
composite does the same in all three runs: adults fall from 100 to about
60 by year 25, 32–40 by year 30, 11–12 by year 40 and 2–5 by year 50,
with about 1.7 × 10⁶ zoospores falling to 0.8–1.3 × 10⁶. In C, where
every stage meets zoospores at 10⁻³ and only adults and subadults die of
Bd, the paper’s population is gone within 2–3 years of Bd’s arrival,
with a zoospore peak near 10⁸. In all three runs of the composite the
adults all die in the summer Bd arrives, year 20, every stage is gone by
year 23, and the zoospores peak at 1.4–1.5 × 10⁸ before vanishing with
their hosts. C’s mean-load row is nearly empty for the same reason: the
adults’ only point is the start of year 20, a mean of 0.1 (one adult
with 10 sporangia among 100), since none survives that summer;
first-year subadults start each summer clean and none survives one; and
only second-year tadpoles, at their cap of 10⁴, are seen in years 20 and
21.

## 8. How the reproduction compares

| Paper | Result in the paper | Composite of per-frog nets | Agreement |
|----|----|----|----|
| Fig. 2C | Bd’s growth rate changes sign at about 20 frogs; time to lethal load falls with density | the composite’s Jacobian gives the same curve, crossing 0 at about 23 frogs (the paper’s own curve crosses at 23.1); its ODE gives the same times to Smax | reproduced |
| Fig. 2B | growth on one frog by reinfection alone, over f and ν | the same contours, from the composite’s laws | reproduced |
| Fig. 3A | frogs and Bd persist only in two narrow regions (low f up to γ ≈ 10⁻³; γ ≈ 10⁻⁶ for f ≈ 0.15–0.4) | the same two regions, on a coarser grid with 40 runs per point | reproduced |
| Fig. 3B | some frogs’ loads grow to Smax, others stay low and are lost and regained | the same two groups | reproduced |
| Fig. 3C | with an external source, frogs persist below a U-shaped boundary in (f, γ) | the same boundary, at nearly the same values | reproduced |
| Fig. 3D | frogs repeatedly gain and lose light infections | the same; loads never above 40 | reproduced |
| Fig. 3E | with long-lived tadpoles, persistence over a wide region | 9 of 10 spot-check points give the paper’s outcome; at the highest exposure (γ_adult = 10⁻²) frogs and Bd persist instead of dying out | reproduced except at the highest exposure (unresolved) |
| Fig. 3F | adult loads held near 400 by zoospores from tadpoles | the same dip over the first ten days, then loads held at 400–500; no adult dies of Bd | reproduced |
| Fig. 4A | full stage structure, low exposure: adults fall to 30–40 and persist | the same in all three runs (31–38 adults at year 30, then 30–90) | reproduced |
| Fig. 4A, year 51 | adult loads near 100; first-year subadults reach Smax = 1,000 and die within the summer | the same in a year with as many zoospores (run 2: all 568 die); in years with fewer than 2.5 × 10⁷, most survive, as the model’s equations predict | reproduced |
| Fig. 4B | 100× the exposure: slow decline to extinction by year 50 | the same in all three runs (2–5 adults left at year 50) | reproduced |
| Fig. 4C | high exposure in all stages: extinction within 2–3 years | the same in all three runs (all stages gone by year 23) | reproduced |

The model, the composite and the simulation are separate pieces here:
the open Petri net of one frog is the only place Briggs et al.’s
equations are written; `oapply` builds every population from it, up to
47,504 species and 138,505 transitions for Fig. 4; JumpProcesses runs
whatever composite it is given. Nothing in the reproduction is fitted.

## 9. Building the model with composable packages: advantages and disadvantages

The model is built with AlgebraicPetri.jl (open Petri nets glued with
`oapply`, on top of Catlab.jl) and simulated with JumpProcesses.jl and
OrdinaryDiffEqTsit5. The alternative is a hand-written individual-based
simulator, as in the paper. Both lists are about this reproduction, not
about composable modelling in general.

**Advantages**

- **The model is written once.** How each kind of event fires is written
  once, in the mechanism; each line’s stages and rates are written once,
  in its structure; a slot is their product, and every population, from
  one frog (Fig. 2B) to 47,504 species (Fig. 4), is built from slots by
  `oapply` (section 3). A change to the biology is a change to one of
  these blocks.
- **One object, several readings.** The same composite gives the ODE and
  its Jacobian for Fig. 2 and the stochastic process for Figs. 3 and 4.
  The deterministic and stochastic results cannot drift apart through
  two separate implementations.
- **Variants are blocks.** The external zoospore source, the tadpole
  stage and the six-stage life cycle are added or swapped as blocks and
  phases; the simulation code does not change between Figs. 3A, 3C, 3E
  and 4.
- **Parameters are part of the interface.** Rates and law constants are
  expressions in named parameters, shared by name across blocks; a
  composite is evaluated at other values without rebuilding it, so one
  composite serves a whole parameter grid of Fig. 3 and all three panels
  of Fig. 4 (section 3).
- **The structure can be inspected and checked.** Every block can be
  drawn (section 1), and its transitions and rate laws listed. Every
  block is typed, and Catlab checks each typing as a morphism into the
  type net; composition refuses to glue species of different types
  (section 3). The grouping of thousands of blocks is a nested wiring
  diagram, whose substitution gives back the flat one (section 1). The
  tests check that composing in a tree gives the flat composite, and
  that a simulated year gives the distributions stated in the SI
  Methods. These checks are about the construction, so they catch wiring
  errors that a plot might hide.
- **The rate laws travel with the transitions, and are composed too.**
  Each transition carries its law as a property, so non-mass-action
  events (death at Smax, capped tadpole loads) survive composition and
  need no separate bookkeeping. The laws are themselves built from six
  generic factors with × and + (section 2), so a model with a new form
  of rate, such as a Hill hazard or food-limited births, needs no change
  to the package.
- **The dynamics are composed too, in both readings.** Each block is an
  open dynamical system, and systems compose along a wiring diagram, as
  an ODE and as a jump process (section 4). A box can be written as
  functions instead of a net, such as the reservoir: written as jumps,
  it has its ODE derived from them, and composes with blocks in both
  readings. The composition is written here, on Catlab’s pushout, with
  every map computed once, so it evaluates as fast as the compiled net.
- **The year is data.** Each transition carries its phase; a phase is an
  object with its duration and method, and a year a sequence of them,
  composed as steps of the state (section 5). A new season is a new
  phase and its transitions, not a change to the simulator.
- **Off-the-shelf solvers.** Exact (`Direct`) and τ-leaping (Cao et
  al. 2006) simulation and the ODE solver come from SciML; none of them
  is written here.

**Disadvantages**

- **Size and memory.** One open net per frog means the composite grows
  with the population: 47,504 species and 138,505 transitions for Fig.
  4, where a hand-written simulator needs a few arrays. Composing the
  largest nets leaves gigabytes of memory behind, so the scripts compose
  each net once in its own process and cache the compiled arrays
  (`scripts/cache/`).
- **The packages had to be patched.** At this size, Catlab’s colimit and
  JumpProcesses’ τ-leap step selection were too slow, and the τ-leap
  could stall. Both are patched locally (`patches/`), and
  AlgebraicPetri’s compat bounds hold Catlab and the SciML stack at
  older releases.
- **The encoding is indirect.** Discrete-time events in the paper
  (binomial winter survival, Poisson breeding, a population ceiling)
  become continuous-time transitions run in phases: death at rate −ln θ
  over one time unit, eggs filling empty slots fast. These match the
  paper in distribution (and are tested), but they are less direct than
  a line of code drawing a binomial. The ceiling K is the number of
  slots, and dead frogs’ sporangia stay in their slot until spring.
- **Rate laws step outside the standard semantics.** AlgebraicPetri’s
  default is mass action. The threshold death, the capped loads and the
  staged events are factor laws of this package’s own (section 2), and
  so need its own vector field (`petri_vectorfield`) in place of
  AlgebraicPetri’s. The factors are a fixed list, though of generic
  functions, and evaluating laws through them is slower than hand-coding
  each law: about 1.5 times per evaluation of the vector field, though
  the Fig. 4 runs, where the τ-leap’s own work dominates, take as long
  as before.
- **Composition checks structure, not biology.** Species are joined by
  name, so the wiring holds no information the names do not already fix;
  types catch a species glued to one of another kind, but not two of one
  kind confused. Composing makes the structure explicit and checkable;
  it does not make the model more correct.
- **The product is thin here, and lumping leaves the typed setting.** A
  frog slot has no disease compartments, so the product of mechanism and
  structure has the structure’s shape: it attaches the mechanism to
  every stage, but adds no structure of its own (section 3). The lumped
  transitions read stage tokens they do not have arcs to, so they fit no
  event type, and are not typed.
- **The composition of open systems is this package’s own.**
  AlgebraicDynamics.jl implements the same operad algebra, but its
  release needs Catlab 0.16, it composes only ODEs, and its composite
  recomputes the pushout’s fibres at every evaluation (70 times slower
  than the compiled net here). `src/systems.jl` is a small
  reimplementation, tested against the compiled net, which stays the
  faster path for Figs. 3 and 4: a function box’s jumps go through a
  closure per jump.
- **The year is still a sequence outside the net.** Phases are data, but
  switching between them happens in the simulator, at fixed times; the
  net has no state that says which season it is.
- **Cost and learning curve.** Runs are slower than with a specialised
  simulator, which is part of why the Fig. 3 maps use a coarser grid and
  40 runs per point instead of the paper’s 100. Reading the code needs
  open Petri nets, wiring diagrams and colimits.

## 10. Where this differs from the paper

- **Time.** The paper steps time in short intervals with a deterministic
  solution of the load equations and Poisson draws at low numbers; here
  the summer is the continuous-time stochastic process of the same
  events, τ-leaped (tolerance 0.01). Chance loss of light infections can
  differ between the two.
- **Unstated choices.** The paper does not give the initial infected
  frog’s load (10 sporangia here), the order of the spring events (here:
  survival, breeding by the adults that survived, metamorphosis, then
  the new tadpoles), how Bd is introduced in Fig. 4, or the adult
  ceiling in Fig. 3E (100, as in A). Its Fig. 3E–F legend also lists “γ
  = 0.01”, which no parameter of that variant uses.
- **Dead frogs.** The paper removes a dead frog with its sporangia at
  once; here they stay, inert, in the empty slot until the spring, when
  they are cleared before the slot is reused. A dead frog sheds nothing,
  so this changes nothing in the model.
- **Sampling.** The maps use a coarser grid and fewer runs per point
  than the paper’s 100.

## References

- Briggs CJ, Knapp RA, Vredenburg VT (2010) Enzootic and epizootic
  dynamics of the chytrid fungal pathogen of amphibians. *PNAS*
  107:9695–9700.
  [doi:10.1073/pnas.0912886107](https://doi.org/10.1073/pnas.0912886107)
- Briggs CJ, Vredenburg VT, Knapp RA, Rachowicz LJ (2005) Investigating
  the population-level effects of chytridiomycosis: an emerging
  infectious disease of amphibians. *Ecology* 86:3149–3159.
- Cao Y, Gillespie DT, Petzold LR (2006) Efficient step size selection
  for the tau-leaping simulation method. *Journal of Chemical Physics*
  124:044109. [doi:10.1063/1.2159468](https://doi.org/10.1063/1.2159468)

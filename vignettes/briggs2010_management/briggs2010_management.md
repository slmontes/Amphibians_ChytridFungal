# Managing chytrid with the composed Briggs model


- [1. The next-generation matrix of the
  composite](#1-the-next-generation-matrix-of-the-composite)
- [2. R₀ and the density threshold](#2-r₀-and-the-density-threshold)
- [3. A reservoir host, and how to control
  it](#3-a-reservoir-host-and-how-to-control-it)
- [4. The full stage structure (Fig.
  4)](#4-the-full-stage-structure-fig-4)
- [5. What these thresholds do and do not
  say](#5-what-these-thresholds-do-and-do-not-say)
- [6. Management programmes,
  composed](#6-management-programmes-composed)
- [7. What the programmes do](#7-what-the-programmes-do)
- [8. Thresholds and outcomes](#8-thresholds-and-outcomes)
- [References](#references)

<div id="fig-abstract">

<img src="graphical_abstract.svg"
data-fig-alt="Six-panel graphical abstract in two rows. Top row, thresholds: a diagram of sporangia and the zoospore pool, with 83 zoospores shed per sporangium, 0.014 sporangia established per zoospore and 0.22 by self-reinfection, giving R₀ = 1.41 for 40 frogs; a curve of R₀ rising with the number of frogs, crossing 1 at 23.1 frogs; bars of the R₀ of adults and subadults alone and of tadpoles alone in the three exposure scenarios of Fig. 4: low exposure, where Bd persists (A); 100 times the exposure, a slow decline (B); and all stages exposed alike, a fast collapse (C). In A only the tadpoles sustain Bd on their own; in B and C each group does. R₀ is higher in B than in C although C collapses, because the matrix, taken at invasion, does not see how fast heavy loads kill the frogs. Bottom row, programmes: a timeline of treatments of tadpoles and of adults and subadults from year 20 to 40, composed into one programme, with a disinfection each spring; three small plots of adult frogs over years 10 to 50 in scenarios A, B and C, with a dashed line where Bd arrives, at year 20, and the programmes&#39; years shaded: in A, treating tadpoles at 84% keeps Bd out and the adults at 100, while treating adults and subadults protects them only while it lasts; in B, treating both groups at 80% protects the adults only while it lasts, and treating every stage at 90% keeps Bd out; in C, without management every frog dies within three years, treating both groups at 80% lets the adults crash before Bd dies out and they recover, and treating every stage at 90% keeps Bd out. Last, the R₀ under each of eleven programmes on a log scale, one dot per run coloured by its outcome: the three programmes with R₀ at or below 1 kept Bd out in every run; above 1, Bd persisted in scenarios A and B, and in C it either died out after the frogs crashed or killed every frog."
alt="Six-panel graphical abstract in two rows. Top row, thresholds: a diagram of sporangia and the zoospore pool, with 83 zoospores shed per sporangium, 0.014 sporangia established per zoospore and 0.22 by self-reinfection, giving R₀ = 1.41 for 40 frogs; a curve of R₀ rising with the number of frogs, crossing 1 at 23.1 frogs; bars of the R₀ of adults and subadults alone and of tadpoles alone in the three exposure scenarios of Fig. 4: low exposure, where Bd persists (A); 100 times the exposure, a slow decline (B); and all stages exposed alike, a fast collapse (C). In A only the tadpoles sustain Bd on their own; in B and C each group does. R₀ is higher in B than in C although C collapses, because the matrix, taken at invasion, does not see how fast heavy loads kill the frogs. Bottom row, programmes: a timeline of treatments of tadpoles and of adults and subadults from year 20 to 40, composed into one programme, with a disinfection each spring; three small plots of adult frogs over years 10 to 50 in scenarios A, B and C, with a dashed line where Bd arrives, at year 20, and the programmes&#39; years shaded: in A, treating tadpoles at 84% keeps Bd out and the adults at 100, while treating adults and subadults protects them only while it lasts; in B, treating both groups at 80% protects the adults only while it lasts, and treating every stage at 90% keeps Bd out; in C, without management every frog dies within three years, treating both groups at 80% lets the adults crash before Bd dies out and they recover, and treating every stage at 90% keeps Bd out. Last, the R₀ under each of eleven programmes on a log scale, one dot per run coloured by its outcome: the three programmes with R₀ at or below 1 kept Bd out in every run; above 1, Bd persisted in scenarios A and B, and in C it either died out after the frogs crashed or killed every frog." />

Figure 1: Graphical abstract. Part 1, thresholds: the next-generation
matrix read from the composite, sporangia and the zoospore pool, folded
by ContACT into one R₀ (panel 1; section 1); R₀ against the number of
frogs, which crosses 1 at the first vignette’s density threshold (panel
2; section 2); and in the stage structure of Fig. 4, the R₀ of each
group of stages on its own and of all together, under the paper’s three
exposure scenarios, which says which stages can sustain Bd but not how
fast the frogs decline (panel 3; section 4). Part 2, programmes:
management actions as atoms (a target, a span of years, an effect)
composed into a programme (panel 4; section 6); adult frogs in each
scenario of Fig. 4 with no management and under two programmes, coloured
by outcome (panel 5; section 7); and R₀ under each programme against the
outcome of each run (panel 6; section 8). R₀ values are computed in
closed form from the paper’s equations and equal the vignette’s; the
simulations are 3 runs per programme with the seeds of Fig. 4. Drawn by
`scripts/briggs2010_management_abstract.py` from the files in this
folder, the first vignette’s Fig. 4 results and `data/briggs2010/`.

</div>

> [!NOTE]
>
> ### What this vignette does
>
> The first vignette ([`briggs2010`](../briggs2010/briggs2010.md))
> rebuilt Briggs, Knapp & Vredenburg (2010)’s model of chytrid (Bd) in
> mountain yellow-legged frogs from composed open Petri nets, and
> reproduced the paper’s figures. This vignette asks a management
> question of the same composite: how strongly must Bd’s spread be cut,
> and where, for Bd to die out? Part 1 (sections 1–5) answers from the
> composite’s next-generation matrix: R₀, the number of new sporangia
> one sporangium leads to, and the type-reproduction numbers of
> particular hosts, which say how much of their infection must be
> prevented. ContACT.jl provides the operations on next-generation
> matrices. Part 2 (sections 6–8) writes management actions as
> programmes over the years, composes them with
> CategoricalInterventions.jl, and simulates them on the composite, to
> see what the thresholds of part 1 mean once Bd has arrived.
>
> The thresholds describe whether Bd can invade a Bd-free population, at
> the start of a summer. They do not say what happens once it has: that
> is what the simulations of the first vignette, and of part 2, show.

``` julia
using Briggs2010, ContACT, Plots, Printf, LinearAlgebra

const C1, C2, C3, C4 = colorant"#257de0", colorant"#f47230", colorant"#00b894", colorant"#f2a600"
const REF = colorant"#8c8c8c"
default(linewidth = 2, size = (720, 380), legendfontsize = 8, guidefontsize = 9,
    tickfontsize = 8, titlefontsize = 10, gridalpha = 0.15, framestyle = :axes,
    foreground_color_legend = nothing, left_margin = 4Plots.mm, bottom_margin = 4Plots.mm)
ρ(K) = maximum(abs, eigvals(K))                    # spectral radius
br = briggs2010()                                  # the paper's parameters (its Fig. 2)
η, σ, μ, V, γ, ν, f = (br[k] for k in ("eta", "sigma", "mu", "V", "gamma", "nu", "f"))
pond(K) = BriggsSetting(; variant = :unstructured, η, σ, μ, V,
    stages = [BriggsStage(; name = :frog, γ, ν, f, Smax = br["Smax"], θ = 0.9)],
    θZ = 0.1, R = 4.0, K, slots = Dict(:frog => K))
nothing
```

## 1. The next-generation matrix of the composite

At a Bd-free state (frogs, but no sporangia and no zoospores), the
infected species of the composite, the sporangia on each frog and the
zoospores in the pool, change linearly: a few sporangia and zoospores do
not change the frogs. The next-generation matrix splits that linear
dynamics into new infections and the rest (Diekmann, Heesterbeek & Metz
1990; van den Driessche & Watmough 2002). `next_generation` reads the
split from the composite, transition by transition: every increase of an
infected species is a new infected unit (a sporangium, by establishment
or self-reinfection; a zoospore, by shedding), and everything else
(sporangia lost, zoospores taken up or dying) moves or removes them. The
result `K[g, h]` is the number of new infected units in group `g` that
one unit in group `h` produces over its lifetime.

Slots holding frogs of one stage are interchangeable, so the matrix is
computed per stage, exactly, rather than per slot. For a pond of 40
frogs:

``` julia
bn = BriggsNet(pond(100))
K, groups = briggs_next_generation(bn, briggs_state(bn; counts = Dict(:frog => 40)))
println("groups: ", groups)
@printf("one sporangium: %.3f new sporangia on its own frog (self-reinfection), %.1f zoospores into the pool\n",
        K[1, 1], K[2, 1])
@printf("one zoospore: %.4f new sporangia, on any of the 40 frogs\n", K[1, 2])
```

    groups: [:frog, :pool]
    one sporangium: 0.219 new sporangia on its own frog (self-reinfection), 83.1 zoospores into the pool
    one zoospore: 0.0143 new sporangia, on any of the 40 frogs

The pool is a carrier, not a host: a zoospore is one step in a chain
from sporangium to sporangium. ContACT’s `eliminate_groups` folds such
steps away, counting every chain that passes through the eliminated
groups, `H = K_kk + K_ke (I − K_ee)⁻¹ K_ek`. What is left is the
host-to-host matrix, and its spectral radius is R₀:

``` julia
H = eliminate_groups(K, [2])                       # fold the zoospore pool
@printf("R₀ with 40 frogs = %.3f: %.3f by self-reinfection, %.3f through the pool\n",
        ρ(H), K[1, 1], ρ(H) - K[1, 1])
```

    R₀ with 40 frogs = 1.406: 0.219 by self-reinfection, 1.188 through the pool

## 2. R₀ and the density threshold

The first vignette found the density threshold from the growth rate of
Bd, the largest eigenvalue of the composite’s Jacobian: below about 23
frogs Bd dies out, above it grows. R₀ crosses 1 at the same number of
frogs, as it must, since R₀ \> 1 exactly when that eigenvalue is
positive:

``` julia
Ns = 1:100
R0s = [ρ(eliminate_groups(first(briggs_next_generation(bn, briggs_state(bn; counts = Dict(:frog => N)))), [2])) for N in Ns]
i = findfirst(>(1), R0s)
Nstar = (i - 1) + (1 - R0s[i-1]) / (R0s[i] - R0s[i-1])
@printf("R₀ = 1 at N = %.2f frogs (the growth rate's threshold in the first vignette: 23.15)\n", Nstar)
p2 = plot(Ns, R0s; color = C1, label = "R₀ of the composite", xlabel = "number of frogs, N",
          ylabel = "R₀ (new sporangia per sporangium)", legend = :bottomright, size = (640, 320))
hline!(p2, [K[1, 1]]; color = REF, linestyle = :dash, label = "self-reinfection alone (ηνf/σ)")
hline!(p2, [1.0]; color = :black, linewidth = 0.5, label = "")
vline!(p2, [Nstar]; color = C2, linestyle = :dot, label = @sprintf("threshold, %.1f frogs", Nstar))
```

    R₀ = 1 at N = 23.15 frogs (the growth rate's threshold in the first vignette: 23.15)

![](briggs2010_management_files/figure-commonmark/cell-5-output-2.svg)

Self-reinfection alone gives each sporangium fewer than one successor,
whatever the number of frogs; the rest must come through the pool, and
the pool’s contribution grows with the number of frogs, which take up a
larger share of the zoospores before they die.

## 3. A reservoir host, and how to control it

The first vignette composed the frogs with a reservoir population of
tolerant hosts. Here the reservoir is written as a block of its own,
with its sporangia `L` and a count `Xr` of its hosts, so that it enters
the next-generation matrix like the frogs: its hosts take up zoospores,
a fraction ν of which establish, lose sporangia at rate σᵣ = 0.4, and
each sporangium sheds η zoospores a day.

``` julia
reservoir = Briggs2010.Block(:reservoir, [:Z, :Xr, :L], [
    TransitionSpec(:establish_res, [:Z, :Xr], [:Xr, :L], param(:ν_res, ν) * param(:γ, γ) / param(:V, V); phase = :summer),
    TransitionSpec(:uptake_res, [:Z, :Xr], [:Xr], one_minus(param(:ν_res, ν)) * param(:γ, γ) / param(:V, V); phase = :summer),
    TransitionSpec(:clear_res, [:L], [], param(:σ_res, 0.4); phase = :summer),
    TransitionSpec(:shed_res, [:L], [:L, :Z], param(:η, η); phase = :summer)])
K40 = 40
cnr = CompiledNet(vcat(briggs_blocks(pond(K40)), [reservoir]))
ridx = Dict(x => i for (i, x) in enumerate(cnr.species))
function host_matrix(cn, N, R)                   # N frogs and R reservoir hosts, the pool folded
    u = zeros(length(cn.species))
    foreach(j -> u[ridx[Symbol(j <= N ? :frog_ : :E_frog_, j)]] = 1, 1:K40)
    u[ridx[:Xr]] = R
    groups = [:frog => [ridx[Symbol(:S_frog_, j)] for j in 1:N], :reservoir => [ridx[:L]], :pool => [ridx[:Z]]]
    eliminate_groups(first(next_generation(cn, u, groups)), [3])
end
H20 = host_matrix(cnr, 20, 20)
@printf("20 frogs and 20 reservoir hosts: R₀ = %.3f; the frogs alone, with the reservoir only as a sink: %.3f\n",
        ρ(H20), H20[1, 1])
```

    20 frogs and 20 reservoir hosts: R₀ = 1.061; the frogs alone, with the reservoir only as a sink: 0.813

Twenty frogs cannot sustain Bd alone, but with the reservoir they can.
How much must the reservoir be controlled? Its type-reproduction number
T answers that (Roberts & Heesterbeek 2003): the number of new reservoir
infections that one reservoir infection leads to, counting every chain
through the frogs, which is the spectral radius left after eliminating
the frogs. Bd dies out exactly when at least a share 1 − 1/T of the
reservoir’s infections is prevented (ContACT’s `control_threshold`):

``` julia
T = ρ(eliminate_groups(H20, [1]))
p = control_threshold(T)
treated = with_parameters(cnr, Dict(:ν_res => ν * (1 - p)))
@printf("T = %.3f: prevent %.1f%% of the reservoir's infections\n", T, 100p)
@printf("cutting establishment on the reservoir by %.1f%%: R₀ = %.6f\n", 100p, ρ(host_matrix(treated, 20, 20)))
@printf("culling %.1f%% of the reservoir's hosts instead: R₀ = %.3f\n", 100p, ρ(host_matrix(cnr, 20, 20 * (1 - p))))
```

    T = 1.302: prevent 23.2% of the reservoir's infections
    cutting establishment on the reservoir by 23.2%: R₀ = 1.000000
    culling 23.2% of the reservoir's hosts instead: R₀ = 1.028

Preventing infections and removing hosts are not the same control here.
Cutting establishment on the reservoir by the control threshold, as a
treatment that blocks infection but leaves the hosts in the pond would,
puts R₀ exactly at 1. Culling the same share of hosts does not: the
reservoir’s hosts also take up zoospores, and once they are gone,
zoospores live longer and reach the frogs. Culling must go further, and
how much further depends on the number of frogs:

``` julia
function cull_needed(N)                          # the share of reservoir hosts to remove for R₀ = 1
    ρ(host_matrix(cnr, N, 0.0)) > 1 && return NaN   # even no reservoir at all leaves R₀ above 1
    lo, hi = 0.0, 1.0
    for _ in 1:50
        q = (lo + hi) / 2
        ρ(host_matrix(cnr, N, 20 * (1 - q))) > 1 ? (lo = q) : (hi = q)
    end
    (lo + hi) / 2
end
rows = map(1:K40) do N
    h = host_matrix(cnr, N, 20)
    (ρ(h) <= 1 || h[1, 1] >= 1) && return (N, NaN, NaN)   # no control needed, or frogs sustain Bd alone
    (N, control_threshold(ρ(eliminate_groups(h, [1]))), cull_needed(N))
end
Nr = [r[1] for r in rows]
pc = plot(Nr, 100 .* [r[2] for r in rows]; color = C1, marker = :circle, markersize = 3.5, markerstrokewidth = 0,
          label = "prevent this share of the reservoir's infections", xlabel = "number of frogs, N",
          ylabel = "% of the reservoir", xlim = (15, 30), ylim = (0, 105), legend = :bottomright, size = (640, 320))
plot!(pc, Nr, 100 .* [r[3] for r in rows]; color = C2, marker = :circle, markersize = 3.5, markerstrokewidth = 0,
      label = "or cull this share of its hosts")
defined = filter(r -> !isnan(r[2]), rows)
culled = filter(r -> !isnan(r[3]), rows)
@printf("control of the reservoir is needed from %d frogs; treating it suffices up to %d frogs, culling only up to %d\n",
        first(defined)[1], last(defined)[1], last(culled)[1])
pc
```

    control of the reservoir is needed from 18 frogs; treating it suffices up to 27 frogs, culling only up to 23

![](briggs2010_management_files/figure-commonmark/cell-8-output-2.svg)

Below the lower bound Bd cannot spread at all. Culling stops working
first: above 23 frogs, removing the whole reservoir leaves the frogs
above their own threshold. Treating the reservoir keeps working for a
few frogs more, because treated hosts go on taking up zoospores. Above
the upper bound the frogs sustain Bd on their own even with the
reservoir’s hosts taking up zoospores, and no control of the reservoir
alone can stop it: the type-reproduction number is then undefined, since
the chains through the frogs no longer converge, and ContACT refuses to
eliminate them.

## 4. The full stage structure (Fig. 4)

In Fig. 4 of the paper, three exposure regimes on the same life cycle
lead to three fates: Bd persists with the frogs (A), the population
declines slowly to extinction (B), or it collapses within a few years
(C). The next-generation matrix is taken at the Bd-free stage
distribution, the mean numbers of each stage at the start of the summer
over the ten years before Bd arrives in the first vignette’s runs, on
the one composite that serves all three panels:

``` julia
include(joinpath(@__DIR__, "..", "..", "scripts", "briggs2010_common.jl"))   # load_net: the cached composites
net = load_net("fig4")
lines = filter(l -> !startswith(l, "#"), readlines(joinpath(@__DIR__, "..", "briggs2010", "fig4a_years.csv")))
hdr = split(lines[1], ",")
pre = [split(l, ",") for l in lines[2:end] if 10 <= parse(Int, split(l, ",")[2]) <= 19]
stages = (:adult, :sub1, :sub2, :tad1, :tad2, :tad3)
counts = Dict(st => round(Int, sum(parse(Float64, r[findfirst(==(string(st)), hdr)]) for r in pre) / length(pre))
              for st in stages)
println("Bd-free stage numbers at the start of a summer: ",
        join(["$st $(counts[st])" for st in stages], ", "))
panels = [("A", briggs_fullstage(; γ_adult = 1e-6)), ("B", briggs_fullstage(; γ_adult = 1e-4)),
          ("C", briggs_fullstage(; γ_adult = 1e-3, γ_sub = 1e-3, γ_tad = 1e-3, Smax_sub = 10_000.0, Smax_tad = 10_000.0))]
Hs = map(panels) do (name, s)
    b = briggs_at(net, s)
    K, labels = briggs_next_generation(b, briggs_state(b; counts))
    eliminate_groups(K, [length(labels)])         # fold the pool: stage to stage
end
nothing
```

    Bd-free stage numbers at the start of a summer: adult 100, sub1 777, sub2 538, tad1 2208, tad2 1496, tad3 506

In each panel, a sporangium’s successors arrive on every stage, mostly
through the pool, in proportion to how many frogs of each stage there
are and how many zoospores each meets; its own frog adds the
self-reinfection on the diagonal. In panel A, where tadpoles meet a
hundred times as many zoospores as adults:

``` julia
println("| new sporangia on ↓, from one on → | ", join(stages, " | "), " |")
println("|---|", repeat("---:|", length(stages)))
for (i, st) in enumerate(stages)
    println("| ", st, " | ", join([@sprintf("%.3g", Hs[1][i, j]) for j in eachindex(stages)], " | "), " |")
end
```

| new sporangia on ↓, from one on → | adult | sub1 | sub2 | tad1 | tad2 | tad3 |
|----|---:|---:|---:|---:|---:|---:|
| adult | 0.876 | 0.000549 | 0.000549 | 0.000549 | 0.000549 | 0.000549 |
| sub1 | 0.0427 | 0.918 | 0.0427 | 0.0427 | 0.0427 | 0.0427 |
| sub2 | 0.0295 | 0.0295 | 0.905 | 0.0295 | 0.0295 | 0.0295 |
| tad1 | 1.21 | 1.21 | 1.21 | 2.09 | 1.21 | 1.21 |
| tad2 | 0.821 | 0.821 | 0.821 | 0.821 | 1.7 | 0.821 |
| tad3 | 0.278 | 0.278 | 0.278 | 0.278 | 0.278 | 1.15 |

Which stages must be targeted? Group the stages into the tadpoles and
the frogs after metamorphosis (adults and subadults). The
type-reproduction number of a group is defined when the other group
cannot sustain Bd on its own, and its control threshold is then the
share of the group’s infections that must be prevented:

``` julia
post, tads = [1, 2, 3], [4, 5, 6]
target(H, keep, other) = ρ(H[other, other]) < 1 ? @sprintf("%.0f%%", 100 * control_threshold(ρ(eliminate_groups(H, other)))) :
                                                  "not enough alone"
println("| Panel (Fig. 4) | R₀ | adults and subadults alone | tadpoles alone | prevent among tadpoles | prevent among adults and subadults |")
println("|---|---:|---:|---:|---:|---:|")
for ((name, _), H) in zip(panels, Hs)
    @printf("| %s | %.2f | %.2f | %.2f | %s | %s |\n", name, ρ(H), ρ(H[post, post]), ρ(H[tads, tads]),
            target(H, tads, post), target(H, post, tads))
end
```

| Panel (Fig. 4) | R₀ | adults and subadults alone | tadpoles alone | prevent among tadpoles | prevent among adults and subadults |
|----|---:|---:|---:|---:|---:|
| A | 3.26 | 0.95 | 3.19 | 84% | not enough alone |
| B | 8.57 | 1.11 | 8.34 | not enough alone | not enough alone |
| C | 7.56 | 2.56 | 5.88 | not enough alone | not enough alone |

R₀ is above 1 in all three panels: Bd invades in each, as in the paper.
In panel A the frogs after metamorphosis could not sustain Bd by
themselves, and the tadpoles carry it: preventing the share of tadpole
infections in the table would stop Bd, while no control of adults and
subadults alone could. In panels B and C each group sustains Bd on its
own, so both must be targeted; no single stage group is enough.

R₀ does not tell the three panels apart. It is larger in B than in C,
yet C is the epizootic: what separates the fates is how quickly heavy
loads kill the frogs (Smax, and which stages die), which the
next-generation matrix, taken at the start of an outbreak, does not see.
The simulations of the first vignette, and the interventions of part 2,
follow the outbreak past that point.

## 5. What these thresholds do and do not say

- **They are about invasion.** The matrix is taken at a Bd-free state;
  R₀ \> 1 means that Bd can establish, not that it persists, nor how the
  frogs fare once it has.
- **They hold within a summer.** The year’s winter and spring are not in
  the matrix: the summer’s chains of infection are. Over many years, a
  seasonal threshold would compose the year’s phases, as the simulations
  do.
- **They are deterministic.** A few sporangia can be lost by chance even
  when R₀ \> 1, as the first vignette’s stochastic runs showed for the
  reservoir.
- **The controls are idealised.** “Prevent a share of infections” is a
  target, not an action; part 2 writes actions, such as treating and
  disinfecting over years, and simulates their effect.

## 6. Management programmes, composed

A management action is an edit of the model over a span of time: scaling
a parameter during some years, setting a state at an instant.
CategoricalInterventions.jl writes each edit as an atom, a target, a
half-open span of years and an effect, and composes atoms into
programmes. Because the composite’s parameters are named and shared by
name (`ν_tad1` is the fraction of the zoospores met by first-year
tadpoles that establish), an atom targets them directly; the zoospore
pool `Z` is a state. Treating a stage cuts its ν: a fungicide or a
protective skin microbiome that stops zoospores from establishing,
applied to every frog of the stage. The programmes run on the panels of
Fig. 4 from the arrival of Bd, at the start of year 20, for twenty
years:

``` julia
include(joinpath(@__DIR__, "..", "..", "scripts", "briggs2010_programs.jl"))   # the programmes
model = briggs_model(net)
programs = briggs_programs(model)
println("| Programme | Panel (Fig. 4) | What it does, years 20–39 |")
println("|---|---|---|")
foreach(((id, panel, what, _),) -> println("| `", id, "` | ", panel, " | ", what, " |"), programs)
```

| Programme | Panel (Fig. 4) | What it does, years 20–39 |
|----|----|----|
| `A_tadpoles` | A | treat tadpoles: 84% of establishments prevented (part 1’s threshold) |
| `A_post` | A | treat adults and subadults at the same strength |
| `B_tadpoles` | B | treat tadpoles: 80% of establishments prevented |
| `B_post` | B | treat adults and subadults: 80% prevented |
| `B_both` | B | treat both, the two plans composed (⊕) |
| `B_disinfect` | B | disinfect the pond at the start of each year |
| `B_all90` | B | treat every stage: 90% of establishments prevented (part 1’s R₀ of 8.6 needs 88%) |
| `C_tadpoles` | C | treat tadpoles: 80% of establishments prevented |
| `C_post` | C | treat adults and subadults: 80% prevented |
| `C_both` | C | treat both, the two plans composed (⊕) |
| `C_all90` | C | treat every stage: 90% of establishments prevented (part 1’s R₀ of 7.6 needs 87%) |

Treating tadpoles in panel A cuts their establishment by 84%, part 1’s
control threshold for tadpoles. In panel B, where R₀ is 8.6 and no group
can be targeted alone, a treatment of every stage must prevent more than
1 − 1/8.6, 88% of establishments; the last programme prevents 90%. Panel
C has panel B’s treatments: there R₀ is 7.6, and a treatment of every
stage must prevent more than 87%. Programmes compose: treating both
groups in panel B is the two treatments composed, one programme whose
epochs are read off its atoms:

``` julia
CI.explain(programs[5][4])
```

    Epochs:
      [20, 40)  treat_tadpoles_tad1, treat_tadpoles_tad2, treat_tadpoles_tad3, treat_post_adult, treat_post_sub1, treat_post_sub2
          ν_adult: scale(0.2)
          ν_sub1: scale(0.2)
          ν_sub2: scale(0.2)
          ν_tad1: scale(0.2)
          ν_tad2: scale(0.2)
          ν_tad3: scale(0.2)

Two atoms on different targets always compose, and so do two on one
target over disjoint spans. Two that overlap on one target combine only
under the target’s algebra; for rates it is “set once, then scale”, so a
treatment that scales ν composes with another plan that sets it, but two
plans that both set ν over the same years are refused, with a report
naming them:

``` julia
probiotic = CI.Program([CI.set(:ν_adult, 0.05; during = CI.Span(30, 45), id = :probiotic)]; space = model.space)
vaccine = CI.Program([CI.set(:ν_adult, 0.01; during = CI.Span(35, 50), id = :vaccine)]; space = model.space)
CI.explain(CI.compose_interventions(treat(model, POST, 0.2; name = :treat_post), probiotic))
println()
CI.explain(CI.compose_interventions(probiotic, vaccine; check = false))
```

    Epochs:
      [20, 30)  treat_post_adult, treat_post_sub1, treat_post_sub2
          ν_adult: scale(0.2)
          ν_sub1: scale(0.2)
          ν_sub2: scale(0.2)
      [30, 40)  treat_post_adult, treat_post_sub1, treat_post_sub2, probiotic
          ν_adult: set(0.05) then scale(0.2)
          ν_sub1: scale(0.2)
          ν_sub2: scale(0.2)
      [40, 45)  probiotic
          ν_adult: set(0.05)

    Program has 1 conflict(s):
      - Conflict(Parameter:ν_adult on [35, 45): probiotic vs vaccine; effects set(0.05) and set(0.01) do not combine under Affine(CategoricalInterventions.Multiplicative()); declare CategoricalInterventions.LatestWins())

A programme runs on the composite through its named parameters: in each
year, the parameters it changes are applied to the net with
`with_parameters`, built once for each distinct set, and its state edits
are applied at the start of the year (`briggs_schedule`, then
`simulate_briggs`‘s `parameters` and `pulse`). Without a programme, a
run is the run of Fig. 4, draw for draw.
`scripts/briggs2010_interventions.jl` made three runs of each programme,
with the seeds of Fig. 4, so each is paired with a run of the first
vignette without management. The runs of panel C go on to year 50, ten
years past Fig. 4’s, to follow the programmes’ end.

## 7. What the programmes do

``` julia
function readruns(path)
    lines = filter(l -> !startswith(l, "#"), readlines(path))
    hdr = split(lines[1], ",")
    rows = [parse.(Float64, split(l, ",")) for l in lines[2:end]]
    Dict(String(h) => [r[i] for r in rows] for (i, h) in enumerate(hdr))
end
here(f) = joinpath(@__DIR__, f)
runs = Dict("$(p)_none" => readruns(joinpath(@__DIR__, "..", "briggs2010", "fig4$(lowercase(p))_years.csv"))
            for p in ("A", "B", "C"))
for (id, _, _, _) in programs
    runs[id] = readruns(here("interventions_$(id).csv"))
end
labels, colours = Dict{String,String}(), Dict{String,Any}()
for p in ("A", "B", "C")
    for (what, label, colour) in (("none", "no management", REF), ("tadpoles", "treat tadpoles", C3),
                                  ("post", "treat adults and subadults", C1), ("both", "treat both", C2),
                                  ("disinfect", "disinfect the pond", C4), ("all90", "treat every stage, 90%", colorant"#6c3fb5"))
        labels["$(p)_$what"], colours["$(p)_$what"] = label, colour
    end
end
function trajectories!(plt, id, column; f = identity)
    d = runs[id]
    seeds = sort(unique(d["seed"]))
    ys = sort(unique(d["year"]))
    ys = ys[ys .>= 10]
    for s in seeds                                 # each run, faint
        i = [k for k in eachindex(d["seed"]) if d["seed"][k] == s && d["year"][k] >= 10]
        plot!(plt, d["year"][i], f.(d[column][i]); color = colours[id], alpha = 0.25, linewidth = 1, label = "")
    end
    m = [sum(f(d[column][k]) for k in eachindex(d["seed"]) if d["year"][k] == y) / length(seeds) for y in ys]
    plot!(plt, ys, m; color = colours[id], label = labels[id])
end
panelsets = [("A", ["A_none", "A_tadpoles", "A_post"]),
             ("B", ["B_none", "B_tadpoles", "B_post", "B_both", "B_disinfect", "B_all90"]),
             ("C", ["C_none", "C_tadpoles", "C_post", "C_both", "C_all90"])]
plots = []
for (panel, ids) in panelsets
    pa = plot(; title = "panel $panel: adults at the end of summer", ylabel = "adult frogs", ylim = (0, 105),
              legend = :outerbottom, legend_columns = 2)
    pz = plot(; title = "panel $panel: zoospores at the end of summer", ylabel = "zoospores (millions)", xlabel = "year", legend = false)
    for id in ids
        trajectories!(pa, id, "adult_end")
        trajectories!(pz, id, "Z"; f = z -> z / 1e6)
    end
    for p in (pa, pz)
        vspan!(p, [20, 40]; color = REF, alpha = 0.08, label = "")
        vline!(p, [20]; color = :black, linestyle = :dash, linewidth = 1, label = "")   # Bd arrives
        annotate!(p, 18.5, ylims(p)[2] / 2, text("Bd arrives", 7, :black; rotation = 90))   # left of the year-19-to-20 segments
    end
    push!(plots, pa, pz)
end
plot(plots...; layout = (3, 2), size = (980, 1100))
```

![](briggs2010_management_files/figure-commonmark/cell-15-output-1.svg)

Bd arrives at the start of year 20, after 19 Bd-free years (dashed
line), and the programmes start with it; the shaded years are those of
the programmes. Thick lines are the means of the three runs, thin lines
the runs. Panel C’s runs without management end at year 40, as in Fig.
4.

``` julia
alive(d, y) = [d["adult_end"][k] for k in eachindex(d["year"]) if d["year"][k] == y]
fewest(d) = [minimum(d["adult_end"][k] for k in eachindex(d["year"]) if d["seed"][k] == s && 20 <= d["year"][k] <= 39)
             for s in sort(unique(d["seed"]))]
bd(d, y) = [d["Z"][k] > 0 || any(c -> startswith(c, "S_") && !isnan(d[c][k]) && d[c][k] > 0, keys(d))
            for k in eachindex(d["year"]) if d["year"][k] == y]
# R₀ while a programme is in force: the next-generation matrix of section 4, at the
# programme's parameters (in year 20), the pool folded
byid = Dict(id => prog for (id, _, _, prog) in programs)
panel_nets = Dict(p => briggs_at(net, s) for (p, s) in panels)   # one net per panel, reused
function R0_under(id, panel; at = counts)          # `at`: the frogs of each stage
    bn = panel_nets[panel]
    P = haskey(byid, id) ? briggs_schedule(byid[id], bn).parameters(20) : Dict{Symbol,Float64}()
    b = BriggsNet(bn.setting, StochasticModel(with_parameters(bn.sm.cn, P), bn.sm.reactants, bn.sm.change), bn.phase, bn.idx)
    K, lab = briggs_next_generation(b, briggs_state(b; counts = at))
    ρ(eliminate_groups(K, [length(lab)]))
end
println("| Panel | Programme | R₀ while in force | fewest adults, years 20–39 (runs) | adults, year 39 | Bd present, year 39 | adults, last year | Bd present, last year |")
println("|---|---|---:|---|---|---|---|---|")
for (panel, ids) in panelsets, id in ids
    d = runs[id]
    last = Int(maximum(d["year"]))
    @printf("| %s | %s | %.2f | %s | %s | %d of 3 | %s | %d of 3 |\n", panel, labels[id], R0_under(id, panel),
            join(Int.(fewest(d)), ", "), join(Int.(alive(d, 39)), ", "), count(bd(d, 39)),
            join(Int.(alive(d, last)), ", "), count(bd(d, last)))
end
```

| Panel | Programme | R₀ while in force | fewest adults, years 20–39 (runs) | adults, year 39 | Bd present, year 39 | adults, last year | Bd present, last year |
|----|----|---:|----|----|----|----|----|
| A | no management | 3.26 | 28, 32, 21 | 84, 61, 77 | 3 of 3 | 44, 66, 41 | 3 of 3 |
| A | treat tadpoles | 1.00 | 100, 100, 100 | 100, 100, 100 | 0 of 3 | 100, 100, 100 | 0 of 3 |
| A | treat adults and subadults | 3.20 | 100, 100, 100 | 100, 100, 100 | 3 of 3 | 33, 29, 100 | 3 of 3 |
| B | no management | 8.57 | 16, 11, 12 | 16, 11, 12 | 3 of 3 | 2, 5, 5 | 3 of 3 |
| B | treat tadpoles | 2.04 | 12, 15, 13 | 12, 15, 13 | 3 of 3 | 3, 6, 0 | 3 of 3 |
| B | treat adults and subadults | 8.38 | 100, 100, 100 | 100, 100, 100 | 3 of 3 | 34, 43, 40 | 3 of 3 |
| B | treat both | 1.71 | 100, 100, 100 | 100, 100, 100 | 3 of 3 | 31, 32, 36 | 3 of 3 |
| B | disinfect the pond | 8.57 | 11, 20, 11 | 11, 20, 11 | 3 of 3 | 2, 3, 8 | 3 of 3 |
| B | treat every stage, 90% | 0.86 | 100, 100, 100 | 100, 100, 100 | 0 of 3 | 100, 100, 100 | 0 of 3 |
| C | no management | 7.56 | 0, 0, 0 | 0, 0, 0 | 0 of 3 | 0, 0, 0 | 0 of 3 |
| C | treat tadpoles | 3.34 | 0, 0, 0 | 0, 0, 0 | 0 of 3 | 0, 0, 0 | 0 of 3 |
| C | treat adults and subadults | 6.18 | 0, 0, 0 | 100, 100, 100 | 1 of 3 | 0, 100, 100 | 0 of 3 |
| C | treat both | 1.51 | 0, 0, 0 | 100, 100, 100 | 0 of 3 | 100, 100, 100 | 0 of 3 |
| C | treat every stage, 90% | 0.76 | 100, 100, 100 | 100, 100, 100 | 0 of 3 | 100, 100, 100 | 0 of 3 |

In panel A, treating the tadpoles at part 1’s control threshold cleared
Bd within two summers of its arrival in every run, and the adults never
declined. Treating the adults and subadults at the same strength kept
them alive while it lasted, but Bd went on in the tadpoles, with as many
zoospores in the pool as without management; once the treatment ended,
in year 40, the adults fell to about 30 within a decade in two runs of
three.

In panel B, no treatment of 80% cleared Bd, alone or composed. Treating
the tadpoles did nothing for the adults, which declined as without
management. Treating the adults and subadults, or both groups, protected
the treated frogs while it lasted, but Bd went on in every run, and once
the treatment ended the adults fell to between 31 and 43 by year 50,
against 2 to 5 without management. Treating every stage at 90% cleared
Bd within a summer of its arrival in every run, and the adults never
declined. Disinfecting the pond each spring made no difference: the
sporangia on the frogs refill the pool, so emptying it does not touch
the infection.

In panel C, where Bd kills frogs of every stage within a summer or two,
the programmes split three ways. Treating the tadpoles did nothing: as
without management, every frog had died by the end of year 23, and Bd
with them. Treating every stage at 90% kept Bd out, as in panel B: it
was gone by the end of the summer it arrived, and the adults never
declined. Treating the adults and subadults, or both groups at 80%, did
not stop the epizootic: the adults died in the first summers, and with
no adults to breed, the tadpoles metamorphosed and were not replaced,
until a few hundred treated subadults were left. That is too few frogs
for Bd. In a run of treating both groups, R₀ under the programme at the
frogs alive at the start of each summer, were Bd to arrive among them,
fell below 1, as below section 2’s density threshold:

``` julia
d, seed = runs["C_both"], 2
for y in 21:25
    k = findfirst(i -> d["seed"][i] == seed && d["year"][i] == y, eachindex(d["year"]))
    at = Dict(st => round(Int, d[string(st)][k]) for st in stages)
    @printf("year %d: %4d frogs, R₀ under the programme %.2f\n", y, sum(values(at)), R0_under("C_both", "C"; at))
end
```

    year 21: 7507 frogs, R₀ under the programme 1.56
    year 22: 3759 frogs, R₀ under the programme 1.42
    year 23: 1692 frogs, R₀ under the programme 1.16
    year 24:  541 frogs, R₀ under the programme 0.73
    year 25:  377 frogs, R₀ under the programme 0.61

Bd then died out, by year 25 in four of these six runs, and the
survivors grew into a population of 100 adults free of Bd. In a fifth,
treating both groups, a few zoospores outlasted the crash and infected
the next generation of tadpoles, and two more outbreaks crashed the
adults again before Bd died out, by year 39. In the sixth, treating the
adults and subadults, Bd came back in the same way every five years,
crashing the adults each time, and once the treatment ended it killed
every frog, by year 43.

## 8. Thresholds and outcomes

The programmes start when Bd arrives, so they ask the question that part
1’s thresholds answer: can Bd establish while the programme is in force?
The column “R₀ while in force” answers it from the next-generation
matrix, at each programme’s parameters. Where R₀ falls to 1 or below, Bd
died out in every run, in every panel, and the frogs never declined:
treating every stage at 90% in panels B and C (0.86 and 0.76), and
treating the tadpoles of panel A at their control threshold (1.00; the
programme rounds part 1’s 84.4% to 84%, so R₀ is 1.002, at the
threshold, where an outbreak that starts from one infected frog dies out
by chance). Where R₀ stays above 1, Bd established in every run. In
panels A and B it then persisted in every run: treating the adults and
subadults, whose infection the tadpoles sustain (R₀ 3.2 in panel A, 8.4
in B); treating the tadpoles in panel B, where the adults and subadults
sustain Bd on their own (2.0); and treating both groups at 80% in panel
B, which divides an R₀ of 8.6 by five (1.7). Disinfection targets the
pool, which in the next-generation matrix is a carrier with no chains of
its own: emptying it removes none of the infections that sustain Bd.

In panel C, R₀ above 1 did not always mean that Bd persisted, because Bd
kills the frogs faster than it can keep spreading among them. Where
treated frogs survived the crash, Bd died out after it (treating both
groups, R₀ 1.5, in every run; treating the adults and subadults, 6.2, in
two runs of three); where none survived, as when only the tadpoles were
treated (3.3), every frog died. Either way the frogs crashed first. R₀
\> 1 says that Bd can establish, not what follows, which depends on how
fast it kills (section 5): the simulations follow it there.

The thresholds also say how much is enough, which the simulations alone
would find only by trial. In panel B a treatment of every stage must
prevent more than 88% of establishments: 80% leaves R₀ at 1.7 and Bd in
the pond, 90% clears it. In panel C it must prevent more than 87%: 80%
leaves R₀ at 1.5, and Bd crashes the frogs before it dies out; 90% keeps
it out. Protecting the treated frogs is not the same as clearing Bd: in
panels A and B every treatment that left R₀ above 1 kept the treated
frogs alive while it lasted, and left the infection in the pond for when
it stopped; in panel C none spared the frogs a crash. Only the
programmes that brought R₀ to 1 or below kept Bd out.

Two limits. The programmes test keeping Bd from establishing; a
programme that starts after Bd has established faces higher loads and
fewer frogs, which a next-generation matrix taken at a Bd-free state
does not describe. The simulator runs such programmes in the same way,
with the atoms’ spans moved later. And the effects are assumptions: a
treatment that prevents 80–90% of establishments in every frog of a
stage, every year, is an idealisation of what a fungicide or a
protective skin microbiome could do.

## References

- Bumpus B, Fairbanks J, Karvonen M, Leal W, Simard F (2024) Towards a
  unified theory of time-varying data. arXiv:2402.00206.
- Briggs CJ, Knapp RA, Vredenburg VT (2010) Enzootic and epizootic
  dynamics of the chytrid fungal pathogen of amphibians. *PNAS*
  107:9695–9700.
  [PMC2906864](https://pmc.ncbi.nlm.nih.gov/articles/PMC2906864/)
- Diekmann O, Heesterbeek JAP, Metz JAJ (1990) On the definition and the
  computation of the basic reproduction ratio R₀ in models for
  infectious diseases in heterogeneous populations. *Journal of
  Mathematical Biology* 28:365–382.
- Roberts MG, Heesterbeek JAP (2003) A new method for estimating the
  effort required to control an infectious disease. *Proceedings of the
  Royal Society B* 270:1359–1364.
- van den Driessche P, Watmough J (2002) Reproduction numbers and
  sub-threshold endemic equilibria for compartmental models of disease
  transmission. *Mathematical Biosciences* 180:29–48.

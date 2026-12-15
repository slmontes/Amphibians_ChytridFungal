"""Graphical abstract for vignettes/briggs2010_management.

Part 1, thresholds: the next-generation matrix of the composite, R₀ against the number of
frogs, and which life stages carry Bd in the three exposure scenarios of Fig. 4. Part 2, programmes: management
actions composed over the years, adults under three programmes, and R₀ under each
programme against its outcome. Writes vignettes/briggs2010_management/graphical_abstract.svg.

The next-generation matrix of the Briggs et al. model has a closed form: through the
zoospore pool it is of rank one, plus each stage's self-reinfection on the diagonal. The
script computes it from the parameters (data/briggs2010/parameters.toml for the pond of
Fig. 2; the settings of src/model.jl's briggs_fullstage for Fig. 4) and the Bd-free stage
numbers of the Fig. 4 runs, and reproduces the vignette's values. The outcomes are read
from the vignette's simulation results. Standard library only.
Run:  python3 scripts/briggs2010_management_abstract.py
"""
import csv, math, os, tomllib

HERE = os.path.dirname(os.path.abspath(__file__))
VIG = os.path.join(HERE, "..", "vignettes", "briggs2010_management")
VIG1 = os.path.join(HERE, "..", "vignettes", "briggs2010")
OUT = os.path.join(VIG, "graphical_abstract.svg")

W, H = 1400, 800
BLUE, ORANGE, GREEN, GOLD, PURPLE = "#257de0", "#f47230", "#00b894", "#f2a600", "#6c3fb5"
DARK = "#3d4451"   # every frog died
INK, MUTED, RULE, PANEL, GREY = "#1d2733", "#5b6672", "#d9dee4", "#f7f9fb", "#8c8c8c"
FONT = "Helvetica Neue, Helvetica, Arial, sans-serif"
MONO = 'font-family="Menlo, Consolas, monospace"'


def rd(path):
    with open(path) as fh:
        return list(csv.DictReader(l for l in fh if not l.startswith("#")))


# ---- the next-generation matrix, in closed form ----------------------------------------
STAGES = ["adult", "sub1", "sub2", "tad1", "tad2", "tad3"]
POST, TADS = [0, 1, 2], [3, 4, 5]


def host_matrix(gamma, n, nu, f, eta, sig, mu, V):
    """Host-to-host next-generation matrix, the pool folded: a sporangium on stage h gives
    eta (1 - f_h) / sigma zoospores, of which a share nu_g gamma_g n_g / V / D establish on
    stage g (D: zoospores' total removal rate), plus eta nu_h f_h / sigma on its own frog."""
    D = sum(gamma[s] * n[s] for s in range(len(n))) / V + mu
    return [[(eta * nu[h] * f[h] / sig if g == h else 0.0) +
             nu[g] * gamma[g] * n[g] / V / D * eta * (1 - f[h]) / sig for h in range(len(n))]
            for g in range(len(n))]


def rho(M):
    """Spectral radius of a positive matrix (power iteration)."""
    v = [1.0] * len(M)
    lam = 0.0
    for _ in range(3000):
        w = [sum(M[i][j] * v[j] for j in range(len(M))) for i in range(len(M))]
        lam = max(w)
        v = [x / lam for x in w]
    return lam


# Fig. 4: the Bd-free stage numbers (start of the summer, years 10-19 of the runs)
pre = [r for r in rd(os.path.join(VIG1, "fig4a_years.csv")) if 10 <= int(float(r["year"])) <= 19]
NUM = [round(sum(float(r[s]) for r in pre) / len(pre)) for s in STAGES]
F4 = dict(eta=17.5, sig=0.2, mu=1.0, V=1.0)                 # briggs_fullstage's settings
def fig4_gamma(panel):
    if panel == "C":
        return [1e-3] * 6
    ga = {"A": 1e-6, "B": 1e-4}[panel]
    return [ga, 10 * ga, 10 * ga, 100 * ga, 100 * ga, 100 * ga]
def fig4_H(panel, scale=None):
    scale = scale or {}
    nu = [0.1 * scale.get(s, 1.0) for s in STAGES]
    return host_matrix(fig4_gamma(panel), NUM, nu, [0.1] * 6, **F4)

# the programmes of scripts/briggs2010_programs.jl: (id, panel, label, stages treated, factor)
PROGRAMMES = [
    ("A_tadpoles", "A", "A: treat tadpoles, 84%", TADS, 0.16),
    ("A_post", "A", "A: treat adults, subadults", POST, 0.16),
    ("B_tadpoles", "B", "B: treat tadpoles, 80%", TADS, 0.2),
    ("B_post", "B", "B: treat adults, subadults", POST, 0.2),
    ("B_both", "B", "B: treat both, 80%", POST + TADS, 0.2),
    ("B_disinfect", "B", "B: disinfect the pond", [], 1.0),
    ("B_all90", "B", "B: treat every stage, 90%", POST + TADS, 0.1),
    ("C_tadpoles", "C", "C: treat tadpoles, 80%", TADS, 0.2),
    ("C_post", "C", "C: treat adults, subadults", POST, 0.2),
    ("C_both", "C", "C: treat both, 80%", POST + TADS, 0.2),
    ("C_all90", "C", "C: treat every stage, 90%", POST + TADS, 0.1),
]

def bd_present(r):
    if float(r["Z"]) > 0:
        return True
    return any(k.startswith("S_") and r[k].lower() != "nan" and float(r[k]) > 0 for k in r)

def run_outcome(rows):
    """One run, at the end of the programmes (year 39): every frog dead; Bd still there; Bd
    gone after the adults crashed (fewer than 50 at the end of a summer); or Bd kept out."""
    r39 = next(r for r in rows if int(float(r["year"])) == 39)
    if all(float(r39[f"{st}_end"]) == 0 for st in STAGES):
        return "gone"
    if bd_present(r39):
        return "persisted"
    if min(float(r["adult_end"]) for r in rows if 20 <= int(float(r["year"])) <= 39) < 50:
        return "crash"
    return "kept"

OUTCOME = {"kept": (GREEN, "Bd kept out"), "crash": (GOLD, "Bd gone after the frogs crashed"),
           "persisted": (ORANGE, "Bd persisted"), "gone": (DARK, "every frog died")}
outcomes = {}
for pid, panel, label, stages, factor in PROGRAMMES:
    runs = rd(os.path.join(VIG, f"interventions_{pid}.csv"))
    seeds = sorted({r["seed"] for r in runs})
    per_run = [run_outcome([r for r in runs if r["seed"] == sd]) for sd in seeds]
    R0 = rho(fig4_H(panel, {STAGES[i]: factor for i in stages}))
    outcomes[pid] = (label, R0, per_run, max(set(per_run), key=per_run.count))

# the pond of Fig. 2 (the paper's parameters)
with open(os.path.join(HERE, "..", "data", "briggs2010", "parameters.toml"), "rb") as fh:
    par = tomllib.load(fh)
P2 = dict(eta=par["eta"], sig=par["sigma"], mu=par["mu"], V=par["V"])
pond_R0 = lambda N: host_matrix([par["gamma"]], [N], [par["nu"]], [par["f"]], **P2)[0][0]
self_r = par["eta"] * par["nu"] * par["f"] / par["sigma"]
shed = par["eta"] * (1 - par["f"]) / par["sigma"]
lo, hi = 1.0, 100.0
for _ in range(60):
    m = (lo + hi) / 2
    lo, hi = (m, hi) if pond_R0(m) < 1 else (lo, m)
NSTAR = (lo + hi) / 2


# ---- drawing --------------------------------------------------------------------------
out = []
def add(s): out.append(s)
def text(x, y, s, size=14, weight=400, fill=INK, anchor="start", extra=""):
    add(f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" font-weight="{weight}" fill="{fill}" '
        f'text-anchor="{anchor}" {extra}>{s}</text>')
def panel(x, y, w, h, num, title):
    add(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="14" fill="{PANEL}" stroke="{RULE}"/>')
    add(f'<circle cx="{x + 26}" cy="{y + 28}" r="13" fill="{INK}"/>')
    text(x + 26, y + 33, num, 14, 700, "#fff", "middle")
    text(x + 48, y + 33, title, 17, 700)
def species(x, y, label, r=20, stroke=BLUE, size=14):
    add(f'<circle cx="{x}" cy="{y}" r="{r}" fill="#fff" stroke="{stroke}" stroke-width="2.2"/>')
    text(x, y + size * 0.35, label, size, 700, stroke, "middle")
def arc(x1, y1, x2, y2, color=INK, curve=0.0, width=1.8, marker="arr"):
    mx, my = (x1 + x2) / 2, (y1 + y2) / 2
    dx, dy = x2 - x1, y2 - y1
    cx, cy = mx - dy * curve, my + dx * curve
    add(f'<path d="M{x1:.1f},{y1:.1f} Q{cx:.1f},{cy:.1f} {x2:.1f},{y2:.1f}" fill="none" '
        f'stroke="{color}" stroke-width="{width}" marker-end="url(#{marker})"/>')
def polyline(pts, color, width=2.2, dash=None, opacity=1.0):
    d = " ".join(f"{x:.1f},{y:.1f}" for x, y in pts)
    extra = f' stroke-dasharray="{dash}"' if dash else ""
    add(f'<polyline points="{d}" fill="none" stroke="{color}" stroke-width="{width}" '
        f'stroke-opacity="{opacity}" stroke-linejoin="round"{extra}/>')

add(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" font-family="{FONT}">')
add('<defs>' + "".join(
    f'<marker id="{i}" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" '
    f'orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="{c}"/></marker>'
    for i, c in (("arr", INK), ("arrb", BLUE), ("arro", ORANGE), ("arrm", MUTED))) + '</defs>')
add(f'<rect width="{W}" height="{H}" fill="#fff"/>')

text(40, 50, "Managing chytrid: what it takes to keep Bd out", 28, 700)
text(40, 80, "The composed Briggs, Knapp &amp; Vredenburg (2010) model: thresholds from its next-generation "
     "matrix (ContACT.jl), and management programmes over the years (CategoricalInterventions.jl)", 15, 400, MUTED)

# ---- row 1: thresholds ----------------------------------------------------------------
TOP, RH = 104, 318
text(40, TOP - 6, "PART 1 · THRESHOLDS", 11, 700, MUTED, extra='letter-spacing="1.5"')

# panel 1: the next-generation matrix
x0, w = 40, 420
panel(x0, TOP, w, RH, "1", "The next-generation matrix")
text(x0 + 24, TOP + 60, "Read from the composite's transitions", 13, 400, MUTED)
sx, sy, zx, zy = x0 + 110, TOP + 160, x0 + 310, TOP + 160
species(sx, sy, "S", 26, BLUE, 16)
text(sx, sy + 46, "sporangia", 11, 400, MUTED, "middle")
species(zx, zy, "Z", 26, ORANGE, 16)
text(zx, zy + 46, "zoospore pool", 11, 400, MUTED, "middle")
arc(sx + 22, sy - 16, zx - 22, zy - 16, ORANGE, -0.28, 2.0, "arro")
text((sx + zx) / 2, sy - 58, f"{shed:.0f} zoospores per sporangium", 12, 700, ORANGE, "middle")
arc(zx - 22, zy + 16, sx + 22, sy + 16, BLUE, -0.28, 2.0, "arrb")
N1 = 40
D1 = par["gamma"] * N1 / par["V"] + par["mu"]
estab = par["nu"] * par["gamma"] * N1 / par["V"] / D1
text((sx + zx) / 2, sy + 70, f"{estab:.3f} establish per zoospore (40 frogs)", 12, 700, BLUE, "middle")
add(f'<path d="M{sx - 24},{sy - 10} C{sx - 80},{sy - 60} {sx - 80},{sy + 60} {sx - 24},{sy + 12}" fill="none" '
    f'stroke="{BLUE}" stroke-width="2" marker-end="url(#arrb)"/>')
text(sx - 70, sy - 44, f"{self_r:.2f}", 12, 700, BLUE, "middle")
text(sx - 70, sy + 60, "self-", 11, 400, MUTED, "middle")
text(sx - 70, sy + 73, "reinfection", 11, 400, MUTED, "middle")
add(f'<line x1="{x0 + 20}" y1="{TOP + 262}" x2="{x0 + w - 20}" y2="{TOP + 262}" stroke="{RULE}"/>')
text(x0 + 24, TOP + 284, f"ContACT folds the pool: R₀ = {self_r:.2f} + {shed:.0f} × {estab:.4f} = "
     f"{pond_R0(N1):.2f}", 12, 400, INK)
text(x0 + 24, TOP + 301, "new sporangia per sporangium (40 frogs)", 12, 400, MUTED)

# panel 2: R0 against the number of frogs
x0, w = 480, 400
panel(x0, TOP, w, RH, "2", "R₀ and the density threshold")
px0, py0, pw, ph = x0 + 56, TOP + 60, w - 86, 196
r_hi = 2.5
sxN = lambda N: px0 + (N - 0) / 100 * pw
syR = lambda r: py0 + ph - r / r_hi * ph
add(f'<line x1="{px0}" y1="{py0 + ph}" x2="{px0 + pw}" y2="{py0 + ph}" stroke="{MUTED}"/>')
add(f'<line x1="{px0}" y1="{py0}" x2="{px0}" y2="{py0 + ph}" stroke="{MUTED}"/>')
for v in (0, 1, 2):
    text(px0 - 6, syR(v) + 4, str(v), 11, 400, MUTED, "end")
for v in (0, 25, 50, 75, 100):
    text(sxN(v), py0 + ph + 16, str(v), 11, 400, MUTED, "middle")
text(px0 + pw / 2, py0 + ph + 34, "number of frogs", 12, 400, INK, "middle")
text(x0 + 18, py0 + ph / 2, "R₀", 12, 400, INK, "middle", extra=f'transform="rotate(-90 {x0 + 18} {py0 + ph / 2})"')
add(f'<line x1="{px0}" y1="{syR(1):.1f}" x2="{px0 + pw}" y2="{syR(1):.1f}" stroke="{INK}" stroke-width="0.8"/>')
polyline([(sxN(N), syR(self_r)) for N in (0, 100)], GREY, 1.6, "5 4")
text(sxN(97), syR(self_r) - 6, "self-reinfection alone", 10, 400, MUTED, "end")
polyline([(sxN(N), syR(pond_R0(N))) for N in range(1, 101)], BLUE, 2.6)
add(f'<line x1="{sxN(NSTAR):.1f}" y1="{py0}" x2="{sxN(NSTAR):.1f}" y2="{py0 + ph}" stroke="{ORANGE}" '
    f'stroke-width="1.6" stroke-dasharray="4 3"/>')
text(sxN(NSTAR) + 6, py0 + 14, f"R₀ = 1 at {NSTAR:.1f} frogs", 12, 700, ORANGE)
text(sxN(NSTAR) + 6, py0 + 29, "(the first vignette's threshold)", 11, 400, MUTED)

# panel 3: which stages to target
x0, w = 900, 460
panel(x0, TOP, w, RH, "3", "Fig. 4: which stages carry Bd")
text(x0 + 24, TOP + 60, "R₀ of each group on its own, and overall", 13, 400, MUTED)
bx0, by0, bh = x0 + 54, TOP + 72, 128
rmax = 9.0
syb = lambda r: by0 + bh - r / rmax * bh
add(f'<line x1="{bx0}" y1="{by0 + bh}" x2="{x0 + w - 24}" y2="{by0 + bh}" stroke="{MUTED}"/>')
for v in (1, 4, 8):
    text(bx0 - 6, syb(v) + 4, str(v), 11, 400, MUTED, "end")
add(f'<line x1="{bx0}" y1="{syb(1):.1f}" x2="{x0 + w - 24}" y2="{syb(1):.1f}" stroke="{INK}" stroke-width="0.9" stroke-dasharray="4 3"/>')
# each panel: its exposure scenario, and the result in the paper
notes = {"A": ("low exposure", "Bd persists"),
         "B": ("100× exposure", "slow decline"),
         "C": ("all exposed alike", "fast collapse")}
for k, pnl in enumerate("ABC"):
    Hm = fig4_H(pnl)
    vals = [(rho([[Hm[i][j] for j in POST] for i in POST]), GREEN, "adults+sub"),
            (rho([[Hm[i][j] for j in TADS] for i in TADS]), BLUE, "tadpoles")]
    gx = bx0 + 20 + k * 128
    for j, (v, col, _) in enumerate(vals):
        add(f'<rect x="{gx + j * 34}" y="{syb(min(v, rmax)):.1f}" width="28" height="{by0 + bh - syb(min(v, rmax)):.1f}" rx="3" fill="{col}"/>')
        top = syb(min(v, rmax))
        inside = by0 + bh - top > 22                 # the value inside a tall bar, above a short one
        text(gx + j * 34 + 14, top + 14 if inside else top - 4, f"{v:.1f}", 10, 700, "#fff" if inside else col, "middle")
    R0 = rho(Hm)
    add(f'<line x1="{gx - 4}" y1="{syb(R0):.1f}" x2="{gx + 66}" y2="{syb(R0):.1f}" stroke="{INK}" stroke-width="2"/>')
    text(gx + 72, syb(R0) + 4, f"R₀ {R0:.1f}", 10, 700, INK)
    text(gx + 31, by0 + bh + 17, f"{pnl} · {notes[pnl][0]}", 12, 700, INK, "middle")
    text(gx + 31, by0 + bh + 32, "→ " + notes[pnl][1], 11, 400, MUTED, "middle")
lx = x0 + 24
for j, (col, lab) in enumerate(((GREEN, "adults and subadults alone"), (BLUE, "tadpoles alone"))):
    add(f'<rect x="{lx + j * 200}" y="{TOP + 246}" width="12" height="12" rx="2" fill="{col}"/>')
    text(lx + j * 200 + 18, TOP + 256, lab, 11, 400, INK)
text(lx, TOP + 278, "In A only the tadpoles sustain Bd on their own; in B and C each group does.", 11, 400, MUTED)
text(lx, TOP + 292, "R₀ is higher in B than in C, yet C collapses: taken at invasion, the matrix", 11, 400, MUTED)
text(lx, TOP + 306, "does not see how fast heavy loads kill the frogs.", 11, 400, MUTED)

# ---- row 2: programmes ----------------------------------------------------------------
TOP2, RH2 = 448, 318
text(40, TOP2 - 6, "PART 2 · PROGRAMMES", 11, 700, MUTED, extra='letter-spacing="1.5"')

# panel 4: programmes as composed atoms
x0, w = 40, 420
panel(x0, TOP2, w, RH2, "4", "Programmes, composed")
text(x0 + 24, TOP2 + 60, "Atoms: a named target, a span of years, an effect", 13, 400, MUTED)
tx0, tx1 = x0 + 150, x0 + w - 30
y_lo, y_hi = 15, 50
sxy = lambda y: tx0 + (y - y_lo) / (y_hi - y_lo) * (tx1 - tx0)
rows = [("ν_tad1…3 × 0.2", BLUE, "span"), ("ν_adult, ν_sub × 0.2", GREEN, "span"),
        ("⊕  treat both", ORANGE, "both"), ("Z ≔ 0 each spring", GOLD, "pulse")]
for k, (lab, col, kind) in enumerate(rows):
    yy = TOP2 + 96 + k * 36
    text(x0 + 24, yy + 5, lab, 12, 700 if kind == "both" else 400, col if kind == "both" else INK,
         extra=MONO if kind != "both" else "")
    add(f'<line x1="{tx0}" y1="{yy}" x2="{tx1}" y2="{yy}" stroke="{RULE}"/>')
    if kind == "span" or kind == "both":
        add(f'<rect x="{sxy(20):.1f}" y="{yy - 8}" width="{sxy(40) - sxy(20):.1f}" height="16" rx="4" fill="{col}" '
            f'fill-opacity="{0.9 if kind == "both" else 0.75}"/>')
    else:
        for y in range(20, 40):
            add(f'<line x1="{sxy(y):.1f}" y1="{yy - 9}" x2="{sxy(y):.1f}" y2="{yy + 9}" stroke="{col}" stroke-width="2"/>')
for y in (20, 30, 40, 50):
    text(sxy(y), TOP2 + 238, str(y), 11, 400, MUTED, "middle")
text((tx0 + tx1) / 2, TOP2 + 254, "year (Bd arrives in year 20)", 11, 400, MUTED, "middle")
add(f'<line x1="{x0 + 20}" y1="{TOP2 + 266}" x2="{x0 + w - 20}" y2="{TOP2 + 266}" stroke="{RULE}"/>')
text(x0 + 24, TOP2 + 288, "Overlapping edits of one parameter combine only", 12, 400, MUTED)
text(x0 + 24, TOP2 + 305, "under its algebra; otherwise they are refused", 12, 400, MUTED)

# panel 5: adult frogs in each scenario, without management and under two programmes
x0, w = 480, 460
panel(x0, TOP2, w, RH2, "5", "Adult frogs under the programmes")
text(x0 + 24, TOP2 + 60, "Each scenario of Fig. 4, years 10–50; shaded: programmes in force", 13, 400, MUTED)
mw, gap, py0, ph = 118, 16, TOP2 + 92, 124
mx0 = x0 + 52
sya = lambda v: py0 + ph - v / 105 * ph
minis = [("A", "low exposure", [("A_tadpoles", "tadpoles, 84%"), ("A_post", "adults+subadults, 84%")]),
         ("B", "100× exposure", [("B_both", "both groups, 80%"), ("B_all90", "every stage, 90%")]),
         ("C", "all exposed alike", [("C_both", "both groups, 80%"), ("C_all90", "every stage, 90%")])]
def trajectories(path, col, sx):
    d = rd(path)
    years = sorted({int(float(r["year"])) for r in d if int(float(r["year"])) >= 10})
    seeds = sorted({r["seed"] for r in d})
    for sd in seeds:
        polyline([(sx(int(float(r["year"]))), sya(float(r["adult_end"]))) for r in d
                  if r["seed"] == sd and int(float(r["year"])) >= 10], col, 0.8, opacity=0.3)
    polyline([(sx(y), sya(sum(float(r["adult_end"]) for r in d if int(float(r["year"])) == y) / len(seeds)))
              for y in years], col, 2.2)
for k, (pnl, scenario, progs) in enumerate(minis):
    gx = mx0 + k * (mw + gap)
    sx = lambda yr, gx=gx: gx + (yr - 10) / 40 * mw
    text(gx + mw / 2, py0 - 10, f"{pnl} · {scenario}", 11, 700, INK, "middle")
    add(f'<rect x="{sx(20):.1f}" y="{py0}" width="{sx(40) - sx(20):.1f}" height="{ph}" fill="{GREY}" fill-opacity="0.14"/>')
    # Bd arrives at the start of year 20, after 19 Bd-free years
    add(f'<line x1="{sx(20):.1f}" y1="{py0}" x2="{sx(20):.1f}" y2="{py0 + ph}" stroke="{INK}" stroke-width="1" stroke-dasharray="3 3"/>')
    bx, by = sx(20) - 4, py0 + ph - 4
    text(bx, by, "Bd arrives", 9, 700, INK, extra=f'transform="rotate(-90 {bx:.1f} {by:.1f})"')
    add(f'<line x1="{gx}" y1="{py0 + ph}" x2="{gx + mw}" y2="{py0 + ph}" stroke="{MUTED}"/>')
    add(f'<line x1="{gx}" y1="{py0}" x2="{gx}" y2="{py0 + ph}" stroke="{MUTED}"/>')
    for v in (20, 40):
        text(sx(v), py0 + ph + 14, str(v), 10, 400, MUTED, "middle")
    trajectories(os.path.join(VIG1, f"fig4{pnl.lower()}_years.csv"), GREY, sx)
    for pid, _ in sorted(progs, key=lambda q: outcomes[q[0]][3] == "kept"):   # Bd kept out drawn last, on top
        trajectories(os.path.join(VIG, f"interventions_{pid}.csv"), OUTCOME[outcomes[pid][3]][0], sx)
    for m, (pid, lab) in enumerate(progs):
        col = OUTCOME[outcomes[pid][3]][0]           # the outcome of most runs
        add(f'<rect x="{gx}" y="{py0 + ph + 30 + m * 16}" width="12" height="4" rx="2" fill="{col}"/>')
        text(gx + 16, py0 + ph + 35 + m * 16, lab, 10, 700, col)
for v in (0, 50, 100):
    text(mx0 - 6, sya(v) + 4, str(v), 10, 400, MUTED, "end")
text(x0 + 20, py0 + ph / 2, "adult frogs", 11, 400, INK, "middle", extra=f'transform="rotate(-90 {x0 + 20} {py0 + ph / 2})"')
lx = x0 + 24
add(f'<rect x="{lx}" y="{TOP2 + 297}" width="12" height="4" rx="2" fill="{GREY}"/>')
text(lx + 16, TOP2 + 302, "no management; programmes coloured by outcome, as in panel 6", 11, 400, INK)

# panel 6: R0 under the programme against the outcome
x0, w = 960, 400
panel(x0, TOP2, w, RH2, "6", "Only R₀ ≤ 1 keeps Bd out")
ax0, ax1 = x0 + 206, x0 + w - 24
lg = lambda r: ax0 + (math.log10(r) - math.log10(0.5)) / (math.log10(12) - math.log10(0.5)) * (ax1 - ax0)
order = sorted(outcomes, key=lambda k: outcomes[k][1])
top_y, dy = TOP2 + 64, 182 / len(order)
bottom = top_y + len(order) * dy
add(f'<line x1="{lg(1):.1f}" y1="{top_y - 8}" x2="{lg(1):.1f}" y2="{bottom - 8:.1f}" stroke="{INK}" stroke-width="1" stroke-dasharray="4 3"/>')
for k, pid in enumerate(order):
    label, R0, per_run, most = outcomes[pid]
    yy = top_y + k * dy
    text(x0 + 20, yy + 4, label, 11, 400, INK)
    add(f'<line x1="{ax0}" y1="{yy:.1f}" x2="{ax1}" y2="{yy:.1f}" stroke="{RULE}"/>')
    for j, o in enumerate(per_run):                  # one dot per run
        add(f'<circle cx="{lg(R0) + (j - 1) * 7:.1f}" cy="{yy:.1f}" r="3.4" fill="{OUTCOME[o][0]}"/>')
    text(lg(R0) + (14 if R0 < 4 else -14), yy + 4, f"{R0:.2f}", 10, 700, OUTCOME[most][0], "start" if R0 < 4 else "end")
for v in (0.5, 1, 2, 5, 10):
    text(lg(v), bottom + 4, f"{v:g}", 10, 400, MUTED, "middle")
text((ax0 + ax1) / 2, bottom + 19, "R₀ while in force (log scale)", 11, 400, MUTED, "middle")
for j, key in enumerate(("kept", "crash", "persisted", "gone")):  # legend, two columns
    lxx, lyy = x0 + 26 + (j % 2) * (150 if j % 2 == 0 else 136), TOP2 + 282 + (j // 2) * 16
    lxx = x0 + 26 if j % 2 == 0 else x0 + 140
    add(f'<circle cx="{lxx}" cy="{lyy}" r="4" fill="{OUTCOME[key][0]}"/>')
    text(lxx + 9, lyy + 4, OUTCOME[key][1], 11, 400, INK)
text(x0 + w - 20, TOP2 + 314 - 2, "one dot per run, at year 39", 10, 400, MUTED, "end")

text(40, H - 14, "Briggs CJ, Knapp RA, Vredenburg VT (2010) PNAS 107:9695–9700. Panels 2, 3 and 6: R₀ from the "
     "composite's next-generation matrix (here in closed form; the vignette's values). Panels 5–6: 3 runs per "
     "programme, with the seeds of Fig. 4.", 11, 400, MUTED)
add("</svg>")
with open(OUT, "w") as fh:
    fh.write("\n".join(out))
print("wrote", os.path.relpath(OUT, os.path.join(HERE, "..")))
for pid, (label, R0, per_run, most) in outcomes.items():
    print(f"  {pid:12s} R0 {R0:.3f}  runs at year 39: {', '.join(per_run)}")

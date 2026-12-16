"""Graphical abstract for vignettes/briggs2010.

Draws how the model is composed at every level (rate laws from factors, a slot as a
product of mechanism and stages, a pond glued by oapply, a year as phases), how it composes
with a model that is not a Petri net (a reservoir host; its density thresholds in closed
form from data/briggs2010/parameters.toml), and two results read from the vignette's own
simulation output (Fig. 3A persistence map, Fig. 4 adult numbers). Writes vignettes/briggs2010/graphical_abstract.svg.
Standard library only.  Run:  python3 scripts/briggs2010_graphical_abstract.py
"""
import csv, math, os, tomllib

HERE = os.path.dirname(os.path.abspath(__file__))
VIG = os.path.join(HERE, "..", "vignettes", "briggs2010")
OUT = os.path.join(VIG, "graphical_abstract.svg")

W, H = 1400, 800
BLUE, ORANGE, GREEN, GOLD = "#257de0", "#f47230", "#00b894", "#f2a600"
INK, MUTED, RULE, PANEL = "#1d2733", "#5b6672", "#d9dee4", "#f7f9fb"
RAMP = ["#eef4fc", "#9cc3f0", BLUE, "#0b3d7a"]
REF_GREY = "#8c8c8c"
FONT = "Helvetica Neue, Helvetica, Arial, sans-serif"


def rd(name):
    with open(os.path.join(VIG, name)) as fh:
        return list(csv.DictReader(l for l in fh if not l.startswith("#")))


def hexrgb(h):
    return tuple(int(h[i:i + 2], 16) for i in (1, 3, 5))


def ramp(x):
    x = min(max(x, 0.0), 1.0) * (len(RAMP) - 1)
    i = min(int(x), len(RAMP) - 2)
    t = x - i
    a, b = hexrgb(RAMP[i]), hexrgb(RAMP[i + 1])
    return "#%02x%02x%02x" % tuple(round(p + (q - p) * t) for p, q in zip(a, b))


out = []
def add(s): out.append(s)


def text(x, y, s, size=14, weight=400, fill=INK, anchor="start", italic=False, extra=""):
    style = ' font-style="italic"' if italic else ""
    add(f'<text x="{x:.1f}" y="{y:.1f}" font-size="{size}" font-weight="{weight}" fill="{fill}" '
        f'text-anchor="{anchor}"{style} {extra}>{s}</text>')


def panel(x, y, w, h, num, title):
    add(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="14" fill="{PANEL}" stroke="{RULE}"/>')
    add(f'<circle cx="{x + 26}" cy="{y + 28}" r="13" fill="{INK}"/>')
    text(x + 26, y + 33, num, 14, 700, "#fff", "middle")
    text(x + 48, y + 33, title, 17, 700)


def species(x, y, label, r=20, fill="#fff", stroke=BLUE, size=14):
    add(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{fill}" stroke="{stroke}" stroke-width="2.2"/>')
    text(x, y + size * 0.35, label, size, 700, stroke, "middle")


def trans(x, y, label=None, w=16, h=16, fill=INK, lab_dy=-14, size=12):
    add(f'<rect x="{x - w / 2}" y="{y - h / 2}" width="{w}" height="{h}" rx="2" fill="{fill}"/>')
    if label:
        text(x, y + lab_dy, label, size, 400, MUTED, "middle")


def arc(x1, y1, x2, y2, color=INK, curve=0.0, width=1.6, marker="arr"):
    mx, my = (x1 + x2) / 2, (y1 + y2) / 2
    dx, dy = x2 - x1, y2 - y1
    cx, cy = mx - dy * curve, my + dx * curve
    add(f'<path d="M{x1:.1f},{y1:.1f} Q{cx:.1f},{cy:.1f} {x2:.1f},{y2:.1f}" fill="none" '
        f'stroke="{color}" stroke-width="{width}" marker-end="url(#{marker})"/>')


def big_arrow(x1, y, x2):
    add(f'<path d="M{x1},{y} L{x2 - 10},{y}" stroke="{MUTED}" stroke-width="3" '
        f'marker-end="url(#big)" fill="none"/>')


add(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" '
    f'font-family="{FONT}">')
add('<defs>'
    f'<marker id="arr" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="{INK}"/></marker>'
    f'<marker id="arrb" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="{BLUE}"/></marker>'
    f'<marker id="arro" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="{ORANGE}"/></marker>'
    f'<marker id="big" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="5" markerHeight="5" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="{MUTED}"/></marker>'
    '</defs>')
add(f'<rect width="{W}" height="{H}" fill="#fff"/>')

# ---- title -------------------------------------------------------------------------
text(40, 50, "A chytrid model composed at every level", 28, 700)
text(40, 80, "Briggs, Knapp &amp; Vredenburg (2010), on why chytrid wipes out some frog populations and "
     "persists in others, rebuilt from composable parts", 16, 400, MUTED)
MONO = 'font-family="Menlo, Consolas, monospace"'

# ---- row 1: how the model is built ----------------------------------------------------
TOP, RH = 106, 316
P1, P2, P3, P4 = (40, 300), (360, 340), (720, 340), (1080, 280)

# panel 1: rate laws from factors
x0, w = P1
panel(x0, TOP, w, RH, "1", "Rate laws from factors")
text(x0 + 22, TOP + 60, "Six generic factors, × and +", 13, 400, MUTED)
glyphs = [("tokens", lambda t: t),
          ("atleast", lambda t: 1.0 if t >= 0.5 else 0.0),
          ("below", lambda t: 1.0 if t < 0.5 else 0.0),
          ("saturating", lambda t: (4 * t / (4 * t + 0.6)) / (4 / 4.6)),
          ("hill", lambda t: (t / 0.5) ** 4 / (1 + (t / 0.5) ** 4) / (16 / 17)),
          ("logistic", lambda t: max(0.0, 1 - t / 0.8))]
cw, ch, gap = 82, 54, 9
for k, (name, fn) in enumerate(glyphs):
    cx0 = x0 + 15 + (k % 3) * (cw + gap)
    cy0 = TOP + 74 + (k // 3) * (ch + 8)
    add(f'<rect x="{cx0}" y="{cy0}" width="{cw}" height="{ch}" rx="8" fill="#fff" stroke="{RULE}"/>')
    gx, gy, gw, gh = cx0 + 14, cy0 + 8, cw - 28, 20
    add(f'<line x1="{gx}" y1="{gy + gh}" x2="{gx + gw}" y2="{gy + gh}" stroke="{RULE}" stroke-width="1.2"/>')
    pts = " ".join(f"{gx + gw * n / 40:.1f},{gy + gh * (1 - fn(n / 40)):.1f}" for n in range(41))
    add(f'<polyline points="{pts}" fill="none" stroke="{BLUE}" stroke-width="2" stroke-linejoin="round"/>')
    text(cx0 + cw / 2, cy0 + 45, name, 11, 400, INK, "middle", extra=MONO)
text(x0 + 22, TOP + 222, "Bd death of a frog", 12, 700)
text(x0 + 22, TOP + 240, "X × atleast(S, Smax_adult)", 12, 400, ORANGE, extra=MONO)
add(f'<line x1="{x0 + 20}" y1="{TOP + 260}" x2="{x0 + w - 20}" y2="{TOP + 260}" stroke="{RULE}"/>')
text(x0 + 22, TOP + 280, "Constants are named parameters,", 12, 400, MUTED)
text(x0 + 22, TOP + 296, "shared by name across blocks", 12, 400, MUTED)

big_arrow(P1[0] + P1[1] + 4, TOP + RH / 2, P2[0] - 2)

# panel 2: a slot = mechanism × stages
x0, w = P2
panel(x0, TOP, w, RH, "2", "A slot = mechanism × stages")
text(x0 + 22, TOP + 60, "A pullback over a type net (Catlab)", 13, 400, MUTED)
# the mechanism: one establishment event, Z + X → X + S
my = TOP + 128
text(x0 + 70, TOP + 86, "mechanism", 12, 700, INK, "middle")
species(x0 + 34, my, "Z", 15, "#fff", ORANGE, 13)
species(x0 + 106, my, "S", 15, "#fff", BLUE, 13)
species(x0 + 70, my + 50, "X", 13, "#fff", GREEN, 12)
trans(x0 + 70, my, None, 13, 13)
arc(x0 + 50, my, x0 + 62, my, ORANGE, 0, marker="arro")
arc(x0 + 78, my, x0 + 90, my, BLUE, 0, marker="arrb")
add(f'<line x1="{x0 + 70}" y1="{my + 7}" x2="{x0 + 70}" y2="{my + 36}" stroke="{GREEN}" stroke-width="1.6"/>')
text(x0 + 70, my - 14, "establish", 11, 400, MUTED, "middle")
text(x0 + 148, my + 22, "×", 26, 700, INK, "middle")
# the stages of a line: sub1 → sub2 → adult
text(x0 + 250, TOP + 86, "stages", 12, 700, INK, "middle")
st = [("sub₁", x0 + 196), ("sub₂", x0 + 250), ("adult", x0 + 304)]
for k, (lab, sx_) in enumerate(st):
    species(sx_, my + 20, "", 16, "#fff", GREEN)
    text(sx_, my + 25, lab, 11, 700, GREEN, "middle")
    if k < 2:
        arc(sx_ + 18, my + 20, st[k + 1][1] - 18, my + 20, MUTED, 0)
text(x0 + 250, my + 56, "each with its γ, ν, f, Smax, θ", 11, 400, MUTED, "middle")
# the product: one establishment per stage, then lumped exactly
text(x0 + 22, TOP + 222, "= one event per stage, lumped exactly:", 12, 700)
text(x0 + 22, TOP + 240, "Z × (w₁ X_sub1 + w₂ X_sub2 + w₃ X_adult)", 12, 400, ORANGE, extra=MONO)
add(f'<line x1="{x0 + 20}" y1="{TOP + 260}" x2="{x0 + w - 20}" y2="{TOP + 260}" stroke="{RULE}"/>')
text(x0 + 22, TOP + 280, "Typed: a pool never glues to a count;", 12, 400, MUTED)
text(x0 + 22, TOP + 296, "the mechanism is written once", 12, 400, MUTED)

big_arrow(P2[0] + P2[1] + 4, TOP + RH / 2, P3[0] - 2)

# panel 3: a pond = slots glued by oapply
x0, w = P3
panel(x0, TOP, w, RH, "3", "A pond = slots glued by oapply")
text(x0 + 22, TOP + 60, "Along a nested wiring diagram", 13, 400, MUTED)
cx, cy = x0 + 150, TOP + 158
n = 9
for k in range(n):
    a = 2 * math.pi * k / n - math.pi / 2
    px, py = cx + 100 * math.cos(a), cy + 72 * math.sin(a)
    add(f'<line x1="{cx + 24 * math.cos(a):.1f}" y1="{cy + 24 * math.sin(a):.1f}" x2="{px - 16 * math.cos(a):.1f}" '
        f'y2="{py - 14 * math.sin(a):.1f}" stroke="{ORANGE}" stroke-width="1.6" stroke-dasharray="3 3"/>')
    add(f'<rect x="{px - 16:.1f}" y="{py - 13:.1f}" width="32" height="26" rx="7" fill="#fff" '
        f'stroke="{GREEN}" stroke-width="1.6" stroke-dasharray="4 3"/>')
    species(px, py, "S", 9, "#fff", BLUE, 9)
species(cx, cy, "Z", 24, "#fff", ORANGE, 15)
text(x0 + w - 22, TOP + 116, "up to", 12, 400, MUTED, "end")
text(x0 + w - 22, TOP + 136, "47,504", 16, 700, INK, "end")
text(x0 + w - 22, TOP + 152, "species", 12, 400, MUTED, "end")
text(x0 + w - 22, TOP + 176, "138,505", 16, 700, INK, "end")
text(x0 + w - 22, TOP + 192, "transitions", 12, 400, MUTED, "end")
add(f'<line x1="{x0 + 20}" y1="{TOP + 260}" x2="{x0 + w - 20}" y2="{TOP + 260}" stroke="{RULE}"/>')
text(x0 + 22, TOP + 280, "Groups of groups; substituted (ocompose),", 12, 400, MUTED)
text(x0 + 22, TOP + 296, "the nested diagram is the flat one", 12, 400, MUTED)

big_arrow(P3[0] + P3[1] + 4, TOP + RH / 2, P4[0] - 2)

# panel 4: a year = phases, as data
x0, w = P4
panel(x0, TOP, w, RH, "4", "A year = phases, as data")
text(x0 + 22, TOP + 60, "Each transition knows its phase", 13, 400, MUTED)
phs = [("summer", "100 days, τ-leaped", ORANGE), ("winter", "survival, exact", BLUE),
       ("spring", "breeding, ageing, exact", GREEN)]
for k, (name, sub, col) in enumerate(phs):
    yy = TOP + 96 + k * 50
    add(f'<rect x="{x0 + 22}" y="{yy - 15}" width="88" height="30" rx="15" fill="{col}"/>')
    text(x0 + 66, yy + 5, name, 14, 700, "#fff", "middle")
    text(x0 + 120, yy + 5, sub, 11, 400, MUTED)
    if k < 2:
        add(f'<path d="M{x0 + 66},{yy + 16} L{x0 + 66},{yy + 31}" stroke="{MUTED}" stroke-width="2" marker-end="url(#big)"/>')
# loop back to the summer
add(f'<path d="M{x0 + 22},{TOP + 196} C{x0 + 4},{TOP + 196} {x0 + 4},{TOP + 96} {x0 + 18},{TOP + 96}" fill="none" '
    f'stroke="{MUTED}" stroke-width="2" marker-end="url(#big)"/>')
text(x0 + 22, TOP + 230, "a year: Vector{Phase}", 12, 400, ORANGE, extra=MONO)
add(f'<line x1="{x0 + 20}" y1="{TOP + 260}" x2="{x0 + w - 20}" y2="{TOP + 260}" stroke="{RULE}"/>')
text(x0 + 22, TOP + 280, "A new season is a new phase,", 12, 400, MUTED)
text(x0 + 22, TOP + 296, "not a new simulator", 12, 400, MUTED)

# ---- row 2: what it composes with, and the paper reproduced ---------------------------
TOP2, RH2 = 440, 330
Q0, Q1, Q2 = (40, 380), (440, 360), (820, 540)

# panel 5: composes with a model that is not a Petri net
x0, w = Q0
panel(x0, TOP2, w, RH2, "5", "Composes with other kinds of model")
text(x0 + 22, TOP2 + 60, "40 frog slots (Petri nets) + a reservoir host", 13, 400, MUTED)
text(x0 + 22, TOP2 + 77, "written as four jumps, its ODE derived from them", 13, 400, MUTED)
bx, by = x0 + 30, TOP2 + 100
add(f'<rect x="{bx}" y="{by}" width="110" height="52" rx="10" fill="#fff" stroke="{GREEN}" stroke-width="1.6" stroke-dasharray="4 3"/>')
text(bx + 55, by + 22, "frog slots", 12, 700, GREEN, "middle")
text(bx + 55, by + 38, "open Petri nets", 11, 400, MUTED, "middle")
species(x0 + w / 2, by + 26, "Z", 18, "#fff", ORANGE, 13)
rx_ = x0 + w - 140
add(f'<rect x="{rx_}" y="{by}" width="110" height="52" rx="10" fill="#fff" stroke="{GOLD}" stroke-width="1.6"/>')
text(rx_ + 55, by + 22, "reservoir", 12, 700, GOLD, "middle")
text(rx_ + 55, by + 38, "four jumps", 11, 400, MUTED, "middle")
for x1, x2 in ((bx + 110, x0 + w / 2 - 20), (x0 + w / 2 + 20, rx_)):
    add(f'<line x1="{x1}" y1="{by + 26}" x2="{x2}" y2="{by + 26}" stroke="{ORANGE}" stroke-width="1.6" stroke-dasharray="3 3"/>')
# the density threshold of Bd, in closed form from the paper's parameters (Fig. 2): the
# symmetric mode's Jacobian has a determinant linear in the number of frogs N
with open(os.path.join(HERE, "..", "data", "briggs2010", "parameters.toml"), "rb") as fh:
    par = tomllib.load(fh)
V, gam, mu, eta, sig, nu, fr = (par[k] for k in ("V", "gamma", "mu", "eta", "sigma", "nu", "f"))
a_, b_, c_ = nu * gam / V, eta * nu * fr - sig, eta * (1 - fr)
alone = b_ * mu / (-(b_ * gam / V) - a_ * c_)
def with_reservoir(R, sr):   # R tolerant hosts, losing sporangia at rate sr (the vignette's reservoir)
    return b_ * (eta * nu * gam * R / V - sr * (gam * R / V + mu)) / (sr * (b_ * gam / V + a_ * c_))
marks = [(alone, REF_GREY, "frogs alone"), (with_reservoir(20, 0.4), ORANGE, "+ reservoir that holds Bd"),
         (with_reservoir(50, 1.0), BLUE, "+ reservoir that clears it")]
lx0, lx1, ly = x0 + 34, x0 + w - 34, TOP2 + 214
n_lo, n_hi = 14, 28
sxn = lambda v: lx0 + (v - n_lo) / (n_hi - n_lo) * (lx1 - lx0)
text(x0 + 22, TOP2 + 180, "Frogs needed for Bd to grow (density threshold):", 12, 700)
add(f'<line x1="{lx0}" y1="{ly}" x2="{lx1}" y2="{ly}" stroke="{MUTED}" stroke-width="1.2"/>')
for v in range(n_lo, n_hi + 1, 2):
    add(f'<line x1="{sxn(v):.1f}" y1="{ly - 3}" x2="{sxn(v):.1f}" y2="{ly + 3}" stroke="{MUTED}"/>')
    text(sxn(v), ly + 17, str(v), 10, 400, MUTED, "middle")
for k, (v, col, lab) in enumerate(marks):
    add(f'<circle cx="{sxn(v):.1f}" cy="{ly}" r="6" fill="{col}"/>')
    yy = TOP2 + 258 + k * 19
    add(f'<circle cx="{x0 + 30}" cy="{yy - 4}" r="5" fill="{col}"/>')
    text(x0 + 42, yy, f"{lab}: {v:.1f} frogs", 12, 400, INK)

# Fig. 3A heatmap
x0, w = Q1
panel(x0, TOP2, w, RH2, "6", "Fig. 3A: coexistence is rare")
d = rd("fig3a.csv")
fs = sorted({float(r["f"]) for r in d})
gs = sorted({float(r["gamma"]) for r in d})
px0, py0, pw, ph = x0 + 66, TOP2 + 62, 210, 210
cw, chh = pw / len(fs), ph / len(gs)
for r in d:
    i, j = fs.index(float(r["f"])), gs.index(float(r["gamma"]))
    p = float(r["both"]) / float(r["runs"])
    add(f'<rect x="{px0 + i * cw:.2f}" y="{py0 + ph - (j + 1) * chh:.2f}" width="{cw + 0.4:.2f}" '
        f'height="{chh + 0.4:.2f}" fill="{ramp(p)}"/>')
add(f'<rect x="{px0}" y="{py0}" width="{pw}" height="{ph}" fill="none" stroke="{MUTED}" stroke-width="1"/>')
for v in (0, 0.5, 1):
    xx = px0 + (v / 1.0) * (pw - cw) + cw / 2
    text(xx, py0 + ph + 16, f"{v:g}", 11, 400, MUTED, "middle")
text(px0 + pw / 2, py0 + ph + 34, "reinfection fraction f", 12, 400, INK, "middle")
for e in (-7, -5, -3):
    j = min(range(len(gs)), key=lambda k: abs(math.log10(gs[k]) - e))
    yy = py0 + ph - (j + 0.5) * chh
    text(px0 - 6, yy + 4, f"10<tspan dy='-6' font-size='9'>{e}</tspan>", 11, 400, MUTED, "end")
text(x0 + 22, py0 + ph / 2, "encounter rate γ", 12, 400, INK, "middle",
     extra=f'transform="rotate(-90 {x0 + 22} {py0 + ph / 2})"')
# colour key
kx, ky = px0 + pw + 22, py0 + 10
for k in range(40):
    add(f'<rect x="{kx}" y="{ky + (39 - k) * 4:.1f}" width="12" height="4.4" fill="{ramp(k / 39)}"/>')
text(kx + 18, ky + 8, "1", 11, 400, MUTED)
text(kx + 18, ky + 162, "0", 11, 400, MUTED)
text(kx - 2, ky + 184, "P(frogs and", 11, 400, MUTED)
text(kx - 2, ky + 198, "Bd persist)", 11, 400, MUTED)

# Fig. 4: adults over time
x0, w = Q2
panel(x0, TOP2, w, RH2, "7", "Fig. 4: exposure decides enzootic vs epizootic")
px0, py0, pw, ph = x0 + 62, TOP2 + 62, 280, 210
y_lo, y_hi = 10, 55
add(f'<line x1="{px0}" y1="{py0 + ph}" x2="{px0 + pw}" y2="{py0 + ph}" stroke="{MUTED}"/>')
add(f'<line x1="{px0}" y1="{py0}" x2="{px0}" y2="{py0 + ph}" stroke="{MUTED}"/>')
sx = lambda yr: px0 + (yr - y_lo) / (y_hi - y_lo) * pw
sy = lambda n: py0 + ph - n / 110 * ph
for v in (0, 50, 100):
    text(px0 - 6, sy(v) + 4, str(v), 11, 400, MUTED, "end")
    add(f'<line x1="{px0}" y1="{sy(v):.1f}" x2="{px0 + pw}" y2="{sy(v):.1f}" stroke="{RULE}" stroke-width="0.8"/>')
for v in (10, 20, 30, 40, 50):
    text(sx(v), py0 + ph + 16, str(v), 11, 400, MUTED, "middle")
text(px0 + pw / 2, py0 + ph + 34, "year", 12, 400, INK, "middle")
text(x0 + 20, py0 + ph / 2, "adult frogs", 12, 400, INK, "middle",
     extra=f'transform="rotate(-90 {x0 + 20} {py0 + ph / 2})"')
add(f'<line x1="{sx(20)}" y1="{py0}" x2="{sx(20)}" y2="{py0 + ph}" stroke="{INK}" stroke-dasharray="4 3" stroke-width="1.2"/>')
text(sx(20) + 4, py0 + 10, "Bd arrives", 11, 700, INK)
series = [("a", BLUE, "A  low exposure", "enzootic: adults persist with Bd"),
          ("b", GOLD, "B  100× exposure", "slow decline, 2–5 adults by year 50"),
          ("c", ORANGE, "C  high, every stage", "epizootic: all stages gone by year 23")]
for p, col, _, _ in series:
    dd = rd(f"fig4{p}_years.csv")
    for s in sorted({r["seed"] for r in dd}):
        pts = [(int(float(r["year"])), float(r["adult_end"])) for r in dd if r["seed"] == s]
        pts = [(yr, v) for yr, v in pts if y_lo <= yr <= y_hi]
        path = " ".join(f"{'M' if k == 0 else 'L'}{sx(yr):.1f},{sy(v):.1f}" for k, (yr, v) in enumerate(pts))
        main = s == "1"
        add(f'<path d="{path}" fill="none" stroke="{col}" stroke-width="{2.4 if main else 1.2}" '
            f'stroke-opacity="{1 if main else 0.35}" stroke-linejoin="round"/>')
lx = px0 + pw + 24
for k, (p, col, l1, l2) in enumerate(series):
    yy = py0 + 22 + k * 66
    add(f'<rect x="{lx}" y="{yy - 10}" width="18" height="5" rx="2" fill="{col}"/>')
    text(lx + 26, yy - 3, l1, 13, 700, INK)
    words = l2.split(": ")
    if len(words) == 2:
        text(lx + 26, yy + 15, words[0], 12, 700, col)
        text(lx + 26, yy + 31, words[1], 12, 400, MUTED)
    else:
        text(lx + 26, yy + 15, l2.split(", ")[0] + ",", 12, 400, MUTED)
        text(lx + 26, yy + 31, l2.split(", ")[1], 12, 400, MUTED)

text(40, H - 16, "Briggs CJ, Knapp RA, Vredenburg VT (2010) PNAS 107:9695–9700. doi:10.1073/pnas.0912886107. "
     "Panels 5–7: this reproduction (5: closed form from the paper's parameters; 6: 40 runs per cell; 7: 3 runs per regime, first in full).", 11, 400, MUTED)
add("</svg>")

with open(OUT, "w") as fh:
    fh.write("\n".join(out))
print("wrote", os.path.normpath(OUT))

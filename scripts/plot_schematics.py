#!/usr/bin/env python3
"""Schematics of the computational steps (Supplementary Figures 1 to 6), written as SVG and exported to PNG and PDF.
Marks are schematic unless a panel shows values, which are read from results/.
Canvas units: 10 per mm, 180 mm wide. Needs rsvg-convert.
Usage: python3 scripts/plot_schematics.py
Author: Thai Huu Loc Tran
"""
import csv, json, math, os, random, subprocess

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
R, F = os.path.join(ROOT, "results"), os.path.join(ROOT, "figures")
M = json.load(open(os.path.join(R, "final_metrics.json")))
def table(path, delim="\t"): return list(csv.DictReader(open(os.path.join(R, path)), delimiter=delim))

W = 1800
INK, GREY, LINE, EMPTY = "#111111", "#8C96A8", "#DCE1EA", "#EEF0F4"
BLUE, RED, GREEN, PURPLE, ORANGE, CYAN, PINK, YELLOW = "#636EFA", "#EF553B", "#00CC96", "#AB63FA", "#FFA15A", "#19D3F3", "#FF6692", "#FECB52"
FONT = "Arial, Helvetica, sans-serif"
svg = []
add = svg.append
LOG2 = "log<tspan baseline-shift='sub' font-size='19'>2</tspan>"
SUBMAX = "C<tspan baseline-shift='sub' font-size='20'>max</tspan>"


def text(x, y, s, size=27, weight="normal", anchor="start", fill=INK, rot=None, style=None):
    r = f" transform='rotate({rot} {x:.1f} {y:.1f})'" if rot is not None else ""
    st = f" font-style='{style}'" if style else ""
    add(f"<text x='{x:.1f}' y='{y:.1f}' font-family='{FONT}' font-size='{size}' font-weight='{weight}' text-anchor='{anchor}' fill='{fill}'{r}{st}>{s}</text>")


def line(x1, y1, x2, y2, col=INK, w=3, dash=None, head=False):
    d = f" stroke-dasharray='{dash}'" if dash else ""
    h = " marker-end='url(#ah)'" if head else ""
    add(f"<line x1='{x1:.1f}' y1='{y1:.1f}' x2='{x2:.1f}' y2='{y2:.1f}' stroke='{col}' stroke-width='{w}' stroke-linecap='round'{d}{h}/>")


def rect(x, y, w, h, fill, op=1.0, stroke=None, dash=None, sw=2.5, rx=0):
    s = f" stroke='{stroke}' stroke-width='{sw}'" if stroke else ""
    d = f" stroke-dasharray='{dash}'" if dash else ""
    add(f"<rect x='{x:.1f}' y='{y:.1f}' width='{w:.1f}' height='{h:.1f}' rx='{rx}' fill='{fill}' fill-opacity='{op}'{s}{d}/>")


def circle(cx, cy, r, fill, op=1.0, stroke=None, sw=2.5):
    s = f" stroke='{stroke}' stroke-width='{sw}'" if stroke else ""
    add(f"<circle cx='{cx:.1f}' cy='{cy:.1f}' r='{r:.1f}' fill='{fill}' fill-opacity='{op}'{s}/>")


def path(d, col=INK, w=3, fill="none", op=1.0, dash=None):
    ds = f" stroke-dasharray='{dash}'" if dash else ""
    add(f"<path d='{d}' stroke='{col}' stroke-width='{w}' fill='{fill}' fill-opacity='{op}' stroke-linejoin='round' stroke-linecap='round'{ds}/>")


def poly(pts, col=INK, w=3, fill="none", op=1.0, dash=None):
    path("M " + " L ".join(f"{x:.1f},{y:.1f}" for x, y in pts), col, w, fill, op, dash)


def arrow(x1, y1, x2, y2=None, col=GREY, w=4):
    line(x1, y1, x2, y1 if y2 is None else y2, col, w, head=True)


def bars(x, y0, vals, col, w=16, gap=7, scale=60, op=0.9, base=True):
    """signed bars from the baseline y0; col may be a list"""
    for i, v in enumerate(vals):
        c = col[i] if isinstance(col, list) else col
        if v is None: continue
        h = abs(v) * scale
        rect(x + i * (w + gap), y0 - h if v > 0 else y0, w, max(h, 1.5), c, op)
    if base: line(x - 6, y0, x + len(vals) * (w + gap) - gap + 6, y0, INK, 2)
    return x + len(vals) * (w + gap) - gap


def tiles(x, y, grid, s=22, gap=4, cols=None):
    """grid of squares; each value is a colour or None"""
    for r, row in enumerate(grid):
        for c, v in enumerate(row):
            rect(x + c * (s + gap), y + r * (s + gap), s, s, v or EMPTY)


def well(cx, cy, r, cols, n, seed, stroke=INK):
    rnd = random.Random(seed)
    circle(cx, cy, r, "white", stroke=stroke, sw=3)
    k = 0
    while k < n:
        a, d = rnd.uniform(0, 2 * math.pi), r * 0.8 * math.sqrt(rnd.random())
        circle(cx + d * math.cos(a), cy + d * math.sin(a), max(3.2, r * 0.11), cols[k % len(cols)], 0.9); k += 1


def person(x, y, c, s=1.0):
    circle(x, y, 13 * s, c)
    path(f"M {x - 21 * s} {y + 62 * s} Q {x} {y + 4 * s} {x + 21 * s} {y + 62 * s} Z", c, 0, c)


def logx(v, x0, x1, lo, hi): return x0 + (math.log10(v) - lo) / (hi - lo) * (x1 - x0)


def axis(x0, x1, y, ticks, title=None, lab=None, size=25):
    line(x0, y, x1, y, INK, 2.5)
    for i, (xp, s) in enumerate(ticks):
        line(xp, y, xp, y + 9, INK, 2.5); text(xp, y + 38, s, size, anchor="middle")
    if title: text((x0 + x1) / 2, y + 78, title, 27, anchor="middle")


def yaxis(x, y0, y1, ticks, title=None, size=25):
    line(x, y0, x, y1, INK, 2.5)
    for yp, s in ticks:
        line(x - 9, yp, x, yp, INK, 2.5); text(x - 16, yp + 9, s, size, anchor="end")
    if title: text(x - 92, (y0 + y1) / 2, title, 27, anchor="middle", rot=-90)


def gauss(x, mu, sd): return math.exp(-0.5 * ((x - mu) / sd) ** 2)


def curve(x0, x1, y0, h, mu, sd, col, fill_from=None, fill_to=None, n=80, w=3.5, fop=0.35, lo=None, hi=None):
    """normal density drawn over [lo, hi] mapped to [x0, x1]; optional shaded part"""
    lo = mu - 3.5 * sd if lo is None else lo; hi = mu + 3.5 * sd if hi is None else hi
    X = [lo + (hi - lo) * i / n for i in range(n + 1)]
    px = lambda v: x0 + (v - lo) / (hi - lo) * (x1 - x0)
    if fill_from is not None:
        a, b = max(fill_from, lo), min(hi if fill_to is None else fill_to, hi)
        P = [(px(a + (b - a) * i / 40), y0 - h * gauss(a + (b - a) * i / 40, mu, sd)) for i in range(41)]
        poly([(px(a), y0)] + P + [(px(b), y0)], col, 0, col, fop)
    poly([(px(v), y0 - h * gauss(v, mu, sd)) for v in X], col, w)
    return px


def start():
    del svg[:]
    add("<svg xmlns='http://www.w3.org/2000/svg' width='180mm' height='@HMM@mm' viewBox='0 0 1800 @H@'>")
    add(f"<defs><marker id='ah' viewBox='0 0 10 10' refX='8' refY='5' markerWidth='4.5' markerHeight='4.5' orient='auto'><path d='M0,0 L10,5 L0,10 Z' fill='context-stroke'/></marker></defs>")
    add("<rect width='1800' height='@H@' fill='white'/>")


def panel(letter, y, title=None, first=False):
    if not first: line(40, y, W - 40, y, LINE, 2.5)
    text(40, y + 62, letter, 34, "bold")
    if title: text(110, y + 60, title, 30, "bold")


def finish(name, H):
    add("</svg>")
    s = "\n".join(svg).replace("@HMM@", f"{H / 10:.1f}").replace("@H@", str(H))
    p = os.path.join(F, name)
    open(p + ".svg", "w").write(s)
    subprocess.run(["rsvg-convert", "-d", "600", "-p", "600", "-o", p + ".png", p + ".svg"], check=True)
    subprocess.run(["rsvg-convert", "-f", "pdf", "-o", p + ".pdf", p + ".svg"], check=True)


TIER = {"1": GREEN, "2": YELLOW, "3": ORANGE, "4": RED}
tiers = table("atlas_clinical_exposure_tiers.csv", ",")
def tier_of(r): return r["exposure_tier"].split("_")[1]


# ---------------------------------------------------------------- Supplementary Figure 1: exposure scale and tiers
def fig_exposure():
    start()
    ex = ["Gemcitabine", "Paclitaxel", "Bortezomib", "Trametinib"]
    rows = {e: [r for r in tiers if r["atlas"] == "Tahoe-100M" and r["compound"] == e] for e in ex}
    # a: plasma, total and unbound
    y = 30; panel("a", y, "Unbound maximum concentration in plasma", True)
    rnd = random.Random(3)
    cx, cy = 230, y + 250
    rect(cx - 150, cy - 110, 300, 220, "#FDECEA", 1, stroke=RED, sw=3, rx=40)
    for k in range(7):
        px_, py_ = cx - 105 + (k % 4) * 70 + rnd.uniform(-8, 8), cy - 50 + (k // 4) * 95 + rnd.uniform(-10, 10)
        add(f"<ellipse cx='{px_:.1f}' cy='{py_:.1f}' rx='30' ry='21' fill='{GREY}' fill-opacity='0.55'/>")
        for a in (0.6, 2.4, 4.4)[: 2 + k % 2]: circle(px_ + 30 * math.cos(a), py_ + 21 * math.sin(a), 8, BLUE)
    for k in range(3): circle(cx - 118 + k * 108 + rnd.uniform(-6, 6), cy + 2 + rnd.uniform(-8, 8), 8, GREEN)
    text(cx, cy + 150, "plasma", 27, anchor="middle")
    add(f"<ellipse cx='455' cy='{cy - 62}' rx='30' ry='21' fill='{GREY}' fill-opacity='0.55'/>"); circle(485, cy - 62, 8, BLUE); text(510, cy - 53, "bound to protein")
    circle(455, cy + 8, 8, GREEN); text(510, cy + 17, "unbound")
    # stacked bars, one per example compound
    bx, bw, by = 930, 620, y + 150
    text(bx, by - 28, f"total {SUBMAX}, split by protein binding", 27)
    for i, e in enumerate(ex):
        fu = float(rows[e][0]["f_unbound_plasma"]); yy = by + i * 62
        text(bx - 20, yy + 30, e, 27, anchor="end")
        rect(bx, yy, bw * (1 - fu), 40, BLUE, 0.55); rect(bx + bw * (1 - fu), yy, max(bw * fu, 5), 40, GREEN)
        text(bx + bw + 18, yy + 30, f"{100 * fu:.3g}%", 27)
    rect(bx, by + len(ex) * 62 + 16, 28, 28, BLUE, 0.55); text(bx + 40, by + len(ex) * 62 + 39, "bound")
    rect(bx + 170, by + len(ex) * 62 + 16, 28, 28, GREEN); text(bx + 210, by + len(ex) * 62 + 39, "unbound")
    text(bx + bw + 18, by - 28, "unbound", 27)
    # b: doses on the concentration scale
    y = 560; panel("b", y, "Atlas doses against the unbound maximum of each compound")
    x0, x1, lo, hi = 420, 1440, -3.4, 2.3
    X = lambda v: logx(v, x0, x1, lo, hi)
    top = y + 130
    for d, lab in [(0.05, "0.05"), (0.5, "0.5"), (5, "5 µM")]:
        line(X(d), top, X(d), top + len(ex) * 70 + 6, GREY, 3, dash="9 8"); text(X(d), top - 16, lab, 27, anchor="middle")
    text(x0 - 60, top - 16, "Tahoe-100M dose", 27, anchor="end")
    for i, e in enumerate(ex):
        yy = top + 42 + i * 70; rr = sorted(rows[e], key=lambda r: float(r["nominal_dose_uM"]))
        cu, ct = float(rr[0]["cmax_unbound_uM"]), float(rr[0]["cmax_total_uM"])
        text(x0 - 60, yy + 9, e, 27, anchor="end")
        line(x0, yy, x1, yy, LINE, 2.5)
        line(X(ct), yy, X(cu) + 16, yy, BLUE, 3, head=True)
        circle(X(ct), yy, 11, "white", stroke=BLUE, sw=4); circle(X(cu), yy, 12, GREEN)
        for k, r in enumerate(rr): rect(x1 + 60 + k * 44, yy - 18, 36, 36, TIER[tier_of(r)]); text(x1 + 78 + k * 44, yy + 9, tier_of(r), 24, "bold", "middle")
    text(x1 + 122, top - 16, "tier per dose", 25, anchor="middle")
    ya = top + len(ex) * 70 + 26
    axis(x0, x1, ya, [(X(10 ** k), s) for k, s in [(-3, "0.001"), (-2, "0.01"), (-1, "0.1"), (0, "1"), (1, "10"), (2, "100")]], "concentration (µM)")
    lx = 150; ly = ya + 20
    circle(lx, ly, 11, "white", stroke=BLUE, sw=4); text(lx + 24, ly + 9, "total", 25)
    circle(lx, ly + 44, 12, GREEN); text(lx + 24, ly + 53, "unbound", 25)
    # c: serum in the medium
    y = 1150; panel("c", y, "Dose in culture medium with 10% serum")
    cx, cy = 230, y + 240
    path(f"M {cx - 130} {cy - 110} L {cx - 130} {cy + 70} Q {cx - 130} {cy + 110} {cx - 90} {cy + 110} L {cx + 90} {cy + 110} Q {cx + 130} {cy + 110} {cx + 130} {cy + 70} L {cx + 130} {cy - 110}", INK, 3.5)
    rect(cx - 128, cy - 60, 256, 168, "#FFF3D6", 1, rx=30)
    rnd = random.Random(8)
    add(f"<ellipse cx='{cx - 40}' cy='{cy + 40}' rx='30' ry='21' fill='{GREY}' fill-opacity='0.55'/>"); circle(cx - 12, cy + 30, 8, BLUE); circle(cx - 62, cy + 26, 8, BLUE)
    for k in range(6): circle(cx - 95 + k * 38 + rnd.uniform(-5, 5), cy - 20 + (k % 2) * 110 * 0.4 + rnd.uniform(-10, 10) + (40 if k in (1, 2) else 0) * 0, 8, GREEN)
    text(cx, cy + 152, "well", 27, anchor="middle")
    bx, bw, by = 930, 620, y + 150
    text(bx, by - 28, "nominal dose, split by binding in medium", 27)
    for i, e in enumerate(ex):
        fm = float(rows[e][0]["f_unbound_medium_10pct_fbs"]); yy = by + i * 62
        text(bx - 20, yy + 30, e, 27, anchor="end")
        rect(bx, yy, bw * (1 - fm), 40, BLUE, 0.55); rect(bx + bw * (1 - fm), yy, max(bw * fm, 5), 40, GREEN)
        text(bx + bw + 18, yy + 30, f"{100 * fm:.3g}%", 27)
    text(bx + bw + 18, by - 28, "unbound", 27)
    # d: tiers
    y = 1680; panel("d", y, "Exposure tiers")
    x0, x1 = 150, 980; ya = y + 250
    Xr = lambda v: logx(v, x0, x1, -2, 3)
    segs = [(0.01, 1, "1", "1"), (1, 10, "3", "3"), (10, 1000, "4", "4")]
    for a, b, k, lab in segs:
        rect(Xr(a), ya - 70, Xr(b) - Xr(a), 56, TIER[k], 0.9); text((Xr(a) + Xr(b)) / 2, ya - 32, "tier " + lab, 27, "bold", "middle")
    rect(Xr(1), ya - 150, Xr(4.2) - Xr(1), 56, TIER["2"], 0.95); text(Xr(1) + 12, ya - 112, "tier 2", 27, "bold")
    text(Xr(4.2) + 16, ya - 122, "reachable only after", 25); text(Xr(4.2) + 16, ya - 92, "serum adjustment", 25)
    axis(x0, x1, ya, [(Xr(v), s) for v, s in [(0.01, "0.01"), (0.1, "0.1"), (1, "1"), (10, "10"), (100, "100"), (1000, "1000")]], f"dose / unbound {SUBMAX}")
    # counts of conditions per tier
    gx, gy0, gh = 1180, ya, 150
    cnt = {a: {k: 0 for k in "1234"} for a in ("Tahoe-100M", "sci-Plex 3")}
    for r in tiers: cnt[r["atlas"]][tier_of(r)] += 1
    mx = max(max(v.values()) for v in cnt.values())
    for j, a in enumerate(cnt):
        for i, k in enumerate("1234"):
            v = cnt[a][k]; x = gx + j * 300 + i * 58; h = gh * v / mx
            rect(x, gy0 - h, 46, h, TIER[k]); text(x + 23, gy0 - h - 8, str(v), 24, anchor="middle"); text(x + 23, gy0 + 34, k, 25, anchor="middle")
        line(gx + j * 300 - 8, gy0, gx + j * 300 + 4 * 58 - 4, gy0, INK, 2.5)
        text(gx + j * 300 + 110, gy0 + 78, a, 27, anchor="middle")
    text(gx + 265, y + 60, "conditions per tier", 30, "bold", "middle")
    finish("figS1_exposure_scale", 2060)


UP, DOWN = RED, BLUE


def legend(x, y, items, size=25, sq=24, pitch=None):
    for i, (c, lab) in enumerate(items):
        xx = x + (pitch * i if pitch else 0); yy = y + (0 if pitch else i * 40)
        rect(xx, yy, sq, sq, c); text(xx + sq + 12, yy + sq - 3, lab, size)


# ---------------------------------------------------------------- Supplementary Figure 2: background of DE calls
def fig_background():
    start()
    rnd = random.Random(11)
    LC = [BLUE, RED, GREEN, PURPLE, ORANGE, CYAN]
    y = 30; panel("a", y, "Tahoe-100M: calls of inert compounds on the same plate and cell line", True)
    # plate with inert wells
    px0, py0 = 80, y + 130
    rect(px0 - 22, py0 - 22, 12 * 34 + 10, 8 * 34 + 10, "white", stroke=INK, sw=3, rx=14)
    inert = {(1, 2), (3, 9), (6, 5), (4, 0), (0, 7), (7, 10), (2, 4), (5, 11)}
    for r in range(8):
        for c in range(12):
            v = (r, c) in inert; veh = c == 6 and r in (0, 7)
            circle(px0 + c * 34, py0 + r * 34, 12, GREEN if v else (GREY if veh else LINE), 1 if v or veh else 1)
    legend(px0 - 22, py0 + 8 * 34 + 14, [(GREEN, "inert compound"), (GREY, "vehicle"), (LINE, "other compounds")])
    arrow(px0 + 12 * 34 + 14, py0 + 120, px0 + 12 * 34 + 84)
    wx = px0 + 12 * 34 + 180
    well(wx, py0 + 120, 80, LC, 46, 5); text(wx, py0 + 240, "one well,", 25, anchor="middle"); text(wx, py0 + 272, "50 cell lines pooled", 25, anchor="middle")
    arrow(wx + 100, py0 + 120, wx + 170)
    # strip of inert contrasts with the 95th percentile, then contrasts with excess
    gx, gy0, gh = 1010, py0 + 250, 250
    vals = sorted(rnd.gauss(170, 38) for _ in range(22)) + [262, 300]
    q = sorted(vals)[int(0.95 * len(vals)) - 1] + 6
    S = lambda v: gy0 - gh * v / 620
    yaxis(gx, gy0, gy0 - gh, [(S(0), "0"), (S(300), "300"), (S(600), "600")], "DE calls")
    for v in vals: circle(gx + 70 + rnd.uniform(-30, 30), S(v), 8, GREEN, 0.85)
    line(gx, S(q), gx + 660, S(q), INK, 3, dash="10 8"); text(gx + 668, S(q) - 14, "95th", 25); text(gx + 668, S(q) + 16, "percentile", 25)
    text(gx + 70, gy0 + 38, "inert", 25, anchor="middle"); text(gx + 70, gy0 + 68, "contrasts", 25, anchor="middle")
    for i, v in enumerate([120, 215, 330, 560]):
        x = gx + 200 + i * 110
        rect(x, S(min(v, q)), 60, gy0 - S(min(v, q)), GREY, 0.45)
        if v > q: rect(x, S(v), 60, S(q) - S(v), PURPLE)
    text(gx + 200 + 195, gy0 + 38, "contrasts of one cell line", 25, anchor="middle")
    rect(gx + 200, gy0 + 60, 24, 24, PURPLE); text(gx + 236, gy0 + 81, "excess", 25)
    line(gx, gy0, gx + 640, gy0, INK, 2.5)
    y = 600; panel("b", y, "sci-Plex 3: vehicle wells against vehicle wells")
    vx, vy = 110, y + 150
    for rep, pick in enumerate([(3, 17), (8, 26), (12, 30)]):
        yy = vy + rep * 92
        for k in range(32):
            c = ORANGE if k in pick else GREY
            circle(vx + k * 27, yy, 10.5, c, 1 if k in pick else 0.45)
        text(vx + 32 * 27 + 10, yy + 9, f"draw {rep + 1}", 25)
    for k in range(3): circle(vx + 32 * 27 + 50, vy + 3 * 92 - 38 + k * 16, 3.5, INK)
    text(vx + 32 * 27 + 76, vy + 3 * 92 - 12, "10 draws", 25)
    legend(vx - 12, vy + 3 * 92 + 16, [(ORANGE, "two wells taken as treated"), (GREY, "remaining vehicle wells of the cell line")])
    gx, gy0, gh = 1330, vy + 230, 220
    S = lambda v: gy0 - gh * v / 12
    yaxis(gx, gy0, gy0 - gh, [(S(0), "0"), (S(5), "5"), (S(10), "10")], "DE calls")
    line(gx, gy0, gx + 330, gy0, INK, 2.5)
    for k, v in enumerate([0, 0, 1, 0, 2, 0, 0, 1, 4, 0]): circle(gx + 40 + k * 28, S(v), 9, ORANGE, 0.9)
    text(gx + 165, gy0 + 40, "draws", 25, anchor="middle")
    arrow(vx + 32 * 27 + 150, vy + 92, gx - 130)
    finish("figS2_background", 1180)


# ---------------------------------------------------------------- Supplementary Figure 3: response size at lower doses
def fig_response():
    start()
    rnd = random.Random(4)
    n = 26
    hi = [rnd.choice([-1, 1]) * rnd.uniform(1.1, 2.6) if rnd.random() < 0.55 else rnd.uniform(-0.45, 0.45) for _ in range(n)]
    resp = [abs(v) > 1 for v in hi]
    lo = [(0.16 * v + rnd.gauss(0, 0.42)) if r else rnd.gauss(0, 0.4) for v, r in zip(hi, resp)]
    ctl = [rnd.gauss(0.03, 0.4) for _ in range(n)]
    bw, gap, sc = 26, 11, 56
    X0 = 420
    def row(yb, vals, cols): return bars(X0, yb, vals, cols, bw, gap, sc)
    y = 30; panel("a", y, "Responsive set: genes DE at 10 µM", True)
    yb = y + 250
    xe = row(yb, hi, [(UP if v > 0 else DOWN) if r else GREY for v, r in zip(hi, resp)])
    text(X0 - 40, yb - 40, LOG2 + " fold change", 25, anchor="end"); text(X0 - 40, yb - 8, "at 10 µM", 25, anchor="end"); text(X0 - 40, yb + 30, "genes", 25, anchor="end")
    legend(xe + 50, yb - 120, [(UP, "DE, increased"), (DOWN, "DE, decreased"), (GREY, "not DE")])
    y = 440; panel("b", y, "The same genes at a lower dose, counted along the 10 µM direction")
    yb = y + 200
    row(yb, [v if r else None for v, r in zip(lo, resp)], [UP if v > 0 else DOWN for v in lo])
    text(X0 - 40, yb + 9, "change at the lower dose", 25, anchor="end")
    proj = [v * (1 if h > 0 else -1) if r else None for v, h, r in zip(lo, hi, resp)]
    arrow(X0 + 380, yb + 90, X0 + 380, yb + 150)
    text(X0 + 400, yb + 130, "decreased at 10 µM: sign reversed", 25)
    yb2 = yb + 260
    row(yb2, proj, PURPLE)
    pv = [v for v in proj if v is not None]; mean = sum(pv) / len(pv)
    line(X0 - 6, yb2 - mean * sc, xe + 6, yb2 - mean * sc, INK, 3, dash="10 8"); text(xe + 22, yb2 - mean * sc + 9, "mean", 25)
    text(X0 - 40, yb2 - 6, "change along the", 25, anchor="end"); text(X0 - 40, yb2 + 26, "10 µM direction", 25, anchor="end")
    y = 1040; panel("c", y, "Correction for noise shared through the vehicle wells")
    yb = y + 210
    row(yb, [v if r else None for v, r in zip(ctl, resp)], GREY)
    cv = [v for v, r in zip(ctl, resp) if r]; cm = sum(cv) / len(cv)
    line(X0 - 6, yb - cm * sc, xe + 6, yb - cm * sc, INK, 3, dash="10 8"); text(xe + 22, yb - cm * sc + 9, "mean", 25)
    text(X0 - 40, yb - 22, "same genes and direction,", 25, anchor="end"); text(X0 - 40, yb + 10, "other compounds at", 25, anchor="end"); text(X0 - 40, yb + 42, "reachable doses", 25, anchor="end")
    # pictorial subtraction
    ex, ey = 520, yb + 250; sc2 = 420
    def vbar(x, v, col, lab1, lab2=None):
        rect(x, ey - v * sc2, 54, v * sc2, col); line(x - 14, ey, x + 68, ey, INK, 2.5)
        text(x + 27, ey + 36, lab1, 25, anchor="middle")
        if lab2: text(x + 27, ey + 66, lab2, 25, anchor="middle")
    vbar(ex, mean, PURPLE, "mean,", "this compound"); text(ex + 150, ey - 30, "−", 46, anchor="middle")
    vbar(ex + 260, max(cm, 0.02), GREY, "mean,", "other compounds"); text(ex + 420, ey - 30, "=", 46, anchor="middle")
    vbar(ex + 530, mean - cm, GREEN, "corrected", "mean change")
    y = 1640; panel("d", y, "Spread of the true changes over the responsive genes")
    cy = y + 300
    px = curve(110, 500, cy, 150, 0.3, 0.75, PURPLE, lo=-2.2, hi=2.8); text(305, cy + 40, "variance of the", 25, anchor="middle"); text(305, cy + 70, "observed changes", 25, anchor="middle")
    text(560, cy - 60, "−", 46, anchor="middle")
    curve(620, 1010, cy, 150, 0.3, 0.5, GREY, lo=-2.2, hi=2.8); text(815, cy + 40, "mean squared", 25, anchor="middle"); text(815, cy + 70, "standard error", 25, anchor="middle")
    text(1070, cy - 60, "=", 46, anchor="middle")
    px = curve(1130, 1520, cy, 150, 0.3, 0.56, GREEN, fill_from=0.3 + 1.2816 * 0.56, lo=-2.2, hi=2.8)
    line(px(0.3), cy, px(0.3), cy - 150, INK, 2.5, dash="8 7"); line(px(0.3 + 1.2816 * 0.56), cy, px(0.3 + 1.2816 * 0.56), cy - 70, INK, 3)
    text(px(0.3), cy - 164, "corrected mean", 25, anchor="middle"); text(px(0.3 + 1.2816 * 0.56) + 14, cy - 76, "90th percentile", 25)
    text(1325, cy + 40, "variance of the", 25, anchor="middle"); text(1325, cy + 70, "true changes", 25, anchor="middle")
    y = 2070; panel("e", y, "Change at each exposure, sci-Plex 3")
    P = M["sciplex"]["power"]; G = [("<=1x", "up to 1"), ("1-10x", "1 to 10"), ("10-100x", "10 to 100"), (">100x", "above 100")]
    gx, gy0, gh = 420, y + 400, 270
    S = lambda v: gy0 - gh * v / 3.6
    yaxis(gx, gy0, gy0 - gh, [(S(0), "0"), (S(1), "1"), (S(2), "2"), (S(3), "3")], LOG2 + " fold change")
    line(gx, gy0, gx + 900, gy0, INK, 2.5)
    for i, (k, lab) in enumerate(G):
        x = gx + 60 + i * 210
        rect(x, S(P[k]["effect_log2"]), 60, gy0 - S(P[k]["effect_log2"]), GREEN); rect(x + 70, S(P[k]["effect_p90"]), 60, gy0 - S(P[k]["effect_p90"]), CYAN)
        text(x + 30, S(P[k]["effect_log2"]) - (8 if abs(P[k]["effect_log2"] - P["<=1x"]["effect_10uM"]) > 0.35 else 26), f"{P[k]['effect_log2']:.2f}", 23, anchor="middle"); text(x + 100, S(P[k]["effect_p90"]) - 8, f"{P[k]['effect_p90']:.2f}", 23, anchor="middle")
        text(x + 65, gy0 + 38, lab, 25, anchor="middle")
    e10 = P["<=1x"]["effect_10uM"]
    line(gx, S(e10), gx + 900, S(e10), INK, 3, dash="10 8"); text(gx + 912, S(e10) + 9, "mean change", 25); text(gx + 912, S(e10) + 41, "at 10 µM", 25)
    text(gx + 450, gy0 + 80, f"dose / unbound {SUBMAX}", 27, anchor="middle")
    legend(gx + 912, gy0 - 60, [(GREEN, "corrected mean"), (CYAN, "90th percentile")])
    finish("figS3_response_size", 2580)


# ---------------------------------------------------------------- Supplementary Figure 4: power and replicate wells
def fig_power():
    start()
    L = M["sciplex"]["power"]["lines"]; ln = "A549"; a0, a1, m = L[ln]["a0"], L[ln]["a1"], L[ln]["median_gene_rate_per_cell"]
    y = 30; panel("a", y, "Variance of the log count of a gene in one well", True)
    gx, gy0, gw, gh = 330, y + 400, 620, 270
    X = lambda N: logx(N, gx, gx + gw, 1, 5)
    vmax = (1 + a1) / (30 * m) + a0
    S = lambda v: gy0 - gh * min(v, vmax) / vmax
    Ns = [10 ** (1.48 + 3.52 * i / 80) for i in range(81)]
    poly([(X(N), S((1 + a1) / (N * m))) for N in Ns], BLUE, 4)
    line(gx, S(a0), gx + gw, S(a0), ORANGE, 4)
    poly([(X(N), S((1 + a1) / (N * m) + a0)) for N in Ns], INK, 4, dash="12 9")
    axis(gx, gx + gw, gy0, [(X(v), s) for v, s in [(10, "10"), (100, "100"), (1000, "1,000"), (10000, "10,000"), (100000, "100,000")]], "cells per well")
    yaxis(gx, gy0, gy0 - gh, [(S(0), "0"), (S(0.2), "0.2"), (S(0.4), "0.4")], "variance")
    lx = gx + gw + 90
    for i, (c, d, a, b) in enumerate([(BLUE, None, "counting part,", "falls with the number of cells"), (ORANGE, None, "between wells,", "does not depend on cells"), (INK, "12 9", "sum", "")]):
        yy = y + 170 + i * 92
        line(lx, yy, lx + 60, yy, c, 4, dash=d); text(lx + 78, yy + 9, a, 25); text(lx + 78, yy + 41, b, 25)
    text(lx, y + 460, f"gene at the median expression, {ln}", 25)
    y = 580; panel("b", y, "Smallest detectable change by design")
    P = M["sciplex"]["power"]["<=1x"]
    D = [("2 wells, 150 cells", 2, 150, P["mde_150_cells_2_wells"]), ("8 wells, 150 cells", 8, 150, P["mde_150_cells_8_wells"]), ("2 wells, unlimited cells", 2, 900, P["mde_infinite_cells_2_wells"])]
    bx = 1010; bs = 420
    for i, (lab, r, N, v) in enumerate(D):
        yy = y + 170 + i * 150
        for k in range(r): well(110 + k * 62, yy, 26 if N < 500 else 26, [RED], 9 if N < 500 else 34, 7 + k + 10 * i, stroke=RED)
        text(110 - 26, yy + 64, lab, 25)
        rect(bx, yy - 26, v * bs, 52, PURPLE); text(bx + v * bs + 14, yy + 9, f"{v:.2f}", 25)
    yb = y + 170 + 3 * 150 - 60
    for v, lab, c in [(P["effect_log2"], "mean change at reachable doses", GREEN), (P["effect_p90"], "90th percentile", CYAN)]:
        line(bx + v * bs, y + 110, bx + v * bs, yb, c, 4, dash="10 8")
    axis(bx, bx + 1.5 * bs, yb, [(bx + v * bs, f"{v:g}") for v in (0, 0.5, 1, 1.5)], LOG2 + " fold change")
    line(bx + 60, yb + 120, bx + 120, yb + 120, GREEN, 4, dash="10 8"); text(bx + 134, yb + 129, "mean change at reachable doses", 25)
    line(bx + 60, yb + 160, bx + 120, yb + 160, CYAN, 4, dash="10 8"); text(bx + 134, yb + 169, "90th percentile of the change", 25)
    text(110 - 26, yb + 129, "vehicle arm as observed", 25)
    y = 1350; panel("c", y, "Power for one gene")
    cy = y + 360; lo_, hi_ = -3.4, 6.6
    px = curve(250, 1250, cy, 210, 0, 1, GREY, lo=lo_, hi=hi_)
    curve(250, 1250, cy, 210, 3.1, 1, PURPLE, fill_from=2.4, lo=lo_, hi=hi_)
    line(250, cy, 1250, cy, INK, 2.5)
    line(px(2.4), cy + 14, px(2.4), cy - 250, INK, 3, dash="10 8"); text(px(2.4), cy - 262, "significance threshold", 25, anchor="middle")
    text(px(0), cy + 40, "no change", 25, anchor="middle"); text(px(3.1), cy + 40, "change / standard error", 25, anchor="middle")
    rect(1320, cy - 150, 26, 26, PURPLE, 0.35); text(1360, cy - 128, "power", 25)
    y = 1830; panel("d", y, "Power over the responsive genes, sci-Plex 3")
    pc = table("supporting/power_curve.tsv")
    WC = {"2": BLUE, "4": CYAN, "8": GREEN, "16": ORANGE, "32": RED}
    for j, (eff, ttl) in enumerate([("p90", "90th percentile of the change"), ("mean", "mean change")]):
        gx, gy0, gw, gh = 230 + j * 800, y + 480, 560, 280
        X = lambda N: logx(N, gx, gx + gw, 1, 4.8); S = lambda v: gy0 - gh * v
        text(gx + gw / 2, gy0 - gh - 40, ttl + " at reachable doses", 25, anchor="middle")
        line(gx, S(0.8), gx + gw, S(0.8), GREY, 2.5, dash="10 8")
        for wl, c in WC.items():
            pts = sorted((float(r["cells_per_well"]), float(r["median_power"])) for r in pc if r["effect"] == eff and r["wells"] == wl)
            poly([(X(N), S(v)) for N, v in pts if 10 <= N <= 10 ** 4.8], c, 4)
        axis(gx, gx + gw, gy0, [(X(v), s) for v, s in [(10, "10"), (100, "100"), (1000, "1,000"), (10000, "10,000")]], "cells per well")
        yaxis(gx, gy0, gy0 - gh, [(S(0), "0"), (S(0.5), "0.5"), (S(0.8), "0.8"), (S(1), "1")], "median power" if j == 0 else None)
    text(230, y + 610, "treated wells", 25)
    for i, (wl, c) in enumerate(WC.items()):
        line(430 + i * 130, y + 601, 480 + i * 130, y + 601, c, 4); text(492 + i * 130, y + 610, wl, 25)
    finish("figS4_power", 2480)


# ---------------------------------------------------------------- Supplementary Figure 5: specificity of the high-dose response
def fig_specificity():
    start()
    rnd = random.Random(21); n = 30; s, g = 26, 6
    def strip(x, yy, on, col, lab=None, lab2=None):
        tiles(x, yy, [[col if v else None for v in on]], s, g)
        if lab: text(x - 24, yy + 21 - (14 if lab2 else 0), lab, 25, anchor="end")
        if lab2: text(x - 24, yy + 35, lab2, 25, anchor="end")
    lowA = [rnd.random() < 0.2 for _ in range(n)]; highA = [v or rnd.random() < 0.35 if rnd.random() > 0.08 else False for v in lowA]
    y = 30; panel("a", y, "DE genes of one compound and cell line, divided by dose", True)
    X0 = 560; yy = y + 130
    strip(X0, yy, lowA, GREEN, "DE at a reachable dose"); strip(X0, yy + 54, highA, RED, "DE at 5 µM")
    arrow(X0 + 470, yy + 96, X0 + 470, yy + 146)
    strip(X0, yy + 170, [a and b for a, b in zip(lowA, highA)], ORANGE, "also DE at a reachable dose")
    onlyA = [b and not a for a, b in zip(lowA, highA)]
    strip(X0, yy + 224, onlyA, PURPLE, "DE at 5 µM only")
    text(X0 + n * (s + g) / 2, yy + 300, "genes", 25, anchor="middle")
    y = 480; panel("b", y, "Overlap between two compounds of different mechanism classes")
    onlyB = [(v and rnd.random() < 0.3) or rnd.random() < 0.2 for v in onlyA]
    lowB = [(v and rnd.random() < 0.55) or rnd.random() < 0.1 for v in lowA]
    def jac(yy, A, B, col, ttl):
        text(110, yy - 22, ttl, 27, "bold")
        strip(X0, yy + 12, A, col, "compound A"); strip(X0, yy + 54, B, col, "compound B")
        both = [a and b for a, b in zip(A, B)]; either = [a or b for a, b in zip(A, B)]
        ex = X0; ey = yy + 130
        tiles(ex, ey, [[col] * sum(both)], s, g); text(ex + sum(both) * (s + g) + 8, ey + 21, "in both", 25)
        line(ex, ey + 44, ex + sum(either) * (s + g), ey + 44, INK, 3.5)
        tiles(ex, ey + 62, [[col] * sum(either)], s, g); text(ex + sum(either) * (s + g) + 8, ey + 83, "in either", 25)
        text(ex - 24, ey + 54, "Jaccard index", 25, anchor="end")
    jac(y + 150, onlyA, onlyB, PURPLE, "sets DE at 5 µM only")
    jac(y + 440, lowA, lowB, GREEN, "sets at the highest reachable dose")
    y = 1190; panel("c", y, "Similarity between compounds of one mechanism class")
    cls = [PURPLE, PURPLE, ORANGE, ORANGE, CYAN, CYAN]; names = ["A1", "A2", "B1", "B2", "C1", "C2"]
    base = {c: [rnd.gauss(0, 1) for _ in range(9)] for c in set(cls)}
    prof = [[0.6 * v + rnd.gauss(0, 0.6) for v in base[c]] for c in cls]
    for i, (pr, c) in enumerate(zip(prof, cls)):
        x = 110 + (i % 2) * 250; yy = y + 190 + (i // 2) * 150
        bars(x, yy, pr, c, 14, 6, 26); text(x + 85, yy + 62, names[i], 25, anchor="middle")
    text(110, y + 610, LOG2 + " fold change profiles,", 25); text(110, y + 642, "one cell line and dose", 25)
    arrow(580, y + 340, 650)
    def corr(a, b):
        ma, mb = sum(a) / len(a), sum(b) / len(b)
        return sum((u - ma) * (v - mb) for u, v in zip(a, b)) / math.sqrt(sum((u - ma) ** 2 for u in a) * sum((v - mb) ** 2 for v in b))
    mx, my, ms = 730, y + 170, 52
    pairs = []
    for i in range(6):
        text(mx + i * (ms + 5) + ms / 2, my - 12, names[i], 23, anchor="middle"); text(mx - 12, my + i * (ms + 5) + 34, names[i], 23, anchor="end")
        for j in range(6):
            if i == j: rect(mx + j * (ms + 5), my + i * (ms + 5), ms, ms, EMPTY); continue
            r = corr(prof[i], prof[j]); same = cls[i] == cls[j]
            rect(mx + j * (ms + 5), my + i * (ms + 5), ms, ms, GREEN, max(0.08, min(1, (r + 0.3) / 1.2)), stroke=INK if same else None, sw=4)
            if i < j: pairs.append((r, same))
    text(mx + 3 * (ms + 5), my + 6 * (ms + 5) + 34, "correlation of each pair", 25, anchor="middle")
    rect(mx + 20, my + 6 * (ms + 5) + 56, 30, 30, "white", stroke=INK, sw=4); text(mx + 64, my + 6 * (ms + 5) + 80, "same class", 25)
    arrow(1120, y + 340, 1190)
    pairs.sort(reverse=True); rx, ry = 1230, y + 150
    for k, (r, same) in enumerate(pairs):
        rect(rx, ry + k * 27, 150 * max(0.05, (r + 0.5) / 1.5), 21, PURPLE if same else GREY, 1 if same else 0.55)
    text(rx, ry - 16, "pairs ranked by correlation", 25)
    legend(rx + 220, ry + 60, [(PURPLE, "same class"), (GREY, "different")])
    text(rx + 220, ry + 190, "AUROC: probability that", 25); text(rx + 220, ry + 222, "a same-class pair ranks", 25); text(rx + 220, ry + 254, "above a different pair", 25)
    finish("figS5_specificity", 1900)


# ---------------------------------------------------------------- Supplementary Figure 6: comparison with patient tumours
def fig_patients():
    start()
    rnd = random.Random(9); s, g = 26, 6; ng, nl = 22, 7
    def grid(seed, dens):
        r = random.Random(seed); d = [r.choice([1, -1]) for _ in range(ng)]; f = [r.random() * dens for _ in range(ng)]
        return [[(d[c] if r.random() > 0.12 else -d[c]) if r.random() < f[c] else 0 for c in range(ng)] for _ in range(nl)]
    def keep(G): return [max(sum(G[r][c] == k for r in range(nl)) for k in (1, -1)) >= 3 for c in range(ng)]
    def sgn(G, c): return 1 if sum(G[r][c] for r in range(nl)) > 0 else -1
    def draw(x, yy, G, ttl):
        text(x, yy - 20, ttl, 27, "bold")
        tiles(x, yy, [[UP if v > 0 else DOWN if v < 0 else None for v in row] for row in G], s, g)
        k = keep(G)
        for c in range(ng):
            if k[c]: rect(x + c * (s + g) - 3, yy - 3, s + 6, nl * (s + g) - g + 6, "none", stroke=INK, sw=3.5)
        return k
    y = 30; panel("a", y, "Signature of a compound at one dose", True)
    Glo, Ghi = grid(2, 0.5), grid(5, 1.0)
    x1, x2, yy = 250, 1010, y + 150
    klo = draw(x1, yy, Glo, "0.05 µM"); khi = draw(x2, yy, Ghi, "5 µM")
    text(x1 - 20, yy + 3 * (s + g) + 6, "cell lines", 25, anchor="end", rot=None)
    text(x1 + ng * (s + g) / 2, yy + nl * (s + g) + 30, "genes", 25, anchor="middle"); text(x2 + ng * (s + g) / 2, yy + nl * (s + g) + 30, "genes", 25, anchor="middle")
    ly = yy + nl * (s + g) + 64
    legend(x1, ly, [(UP, "DE, increased"), (DOWN, "DE, decreased")], pitch=290)
    rect(x1 + 600, ly, 24, 24, "white", stroke=INK, sw=3.5); text(x1 + 636, ly + 21, "same direction in at least three cell lines", 25)
    yy2 = ly + 90
    lowsig = [sgn(Glo, c) if klo[c] else 0 for c in range(ng)]
    hisig = [sgn(Ghi, c) if khi[c] and not klo[c] else 0 for c in range(ng)]
    tiles(x1, yy2, [[UP if v > 0 else DOWN if v < 0 else None for v in lowsig]], s, g); text(x1, yy2 + 60, "low-dose signature", 25)
    tiles(x2, yy2, [[UP if v > 0 else DOWN if v < 0 else None for v in hisig]], s, g); text(x2, yy2 + 60, "high-dose signature: genes DE at neither lower dose", 25)
    y = 680; panel("b", y, "Change in paired tumour biopsies")
    for k in range(4):
        person(120 + k * 62, y + 150, GREY, 0.9); person(120 + k * 62, y + 330, ORANGE, 0.9)
    text(380, y + 190, "before treatment", 25); text(380, y + 370, "during treatment", 25)
    arrow(214, y + 232, 214, y + 296, INK, 3.5)
    gx, gy0, gh = 900, y + 400, 270
    line(gx, gy0, gx, gy0 - gh, INK, 2.5); text(gx - 30, gy0 - gh / 2, "expression of one gene", 25, anchor="middle", rot=-90)
    line(gx, gy0, gx + 420, gy0, INK, 2.5)
    ds = []
    for k in range(9):
        a = gy0 - 70 - rnd.uniform(0, 110); d = rnd.gauss(52, 34); ds.append(d)
        line(gx + 110, a, gx + 310, a - d, GREY, 2.5); circle(gx + 110, a, 9, GREY); circle(gx + 310, a - d, 9, ORANGE)
    text(gx + 110, gy0 + 36, "before", 25, anchor="middle"); text(gx + 310, gy0 + 36, "during", 25, anchor="middle")
    ax = gx + 520; md = sum(ds) / len(ds)
    line(ax, gy0 - 100, ax, gy0 - 100 - md * 2.2, RED, 6, head=True); text(ax + 30, gy0 - 150, "mean within-patient", 25); text(ax + 30, gy0 - 118, "difference, paired <tspan font-style='italic'>t</tspan> test", 25)
    y = 1180; panel("c", y, "Direction of change, gene by gene")
    def arrows(x, yy, dirs, col):
        for i, d in enumerate(dirs):
            xx = x + i * 78
            line(xx, yy + (26 if d > 0 else -26), xx, yy - (26 if d > 0 else -26), col, 6, head=True)
    iv = [1, -1, 1, 1, -1, 1, -1, -1, 1, 1, -1, 1]; pt = [1, 1, -1, 1, -1, -1, -1, 1, 1, -1, 1, 1]
    ax, ay = 420, y + 170
    text(ax - 60, ay + 9, "atlas signature", 25, anchor="end"); arrows(ax, ay, iv, BLUE)
    text(ax - 60, ay + 119, "patients", 25, anchor="end"); arrows(ax, ay + 110, pt, ORANGE)
    text(ax - 60, ay + 217, "same direction", 25, anchor="end")
    for i, (a, b) in enumerate(zip(iv, pt)): rect(ax + i * 78 - 15, ay + 193, 30, 30, GREEN if a == b else EMPTY)
    ex = ax + 12 * 78 + 40; same = sum(a == b for a, b in zip(iv, pt))
    tiles(ex, ay + 60, [[GREEN] * same], 24, 5); line(ex, ay + 98, ex + len(iv) * 29, ay + 98, INK, 3.5)
    tiles(ex, ay + 112, [[GREEN if a == b else EMPTY for a, b in sorted(zip(iv, pt), key=lambda t: t[0] != t[1])]], 24, 5)
    text(ex, ay + 30, "agreement", 25); text(ex, ay + 172, "signature genes measured", 25)
    y = 1650; panel("d", y, "Gene set scores, everolimus cohort")
    ps = [r for r in table("supporting/pathway_scores.tsv") if r["cohort"] == "everolimus"]
    pw = M["biopsy"]["cohorts"]["everolimus"]["pathway"]
    for j, (col, lab, key) in enumerate([("in_vitro_0.05uM", "0.05 µM", "0.05uM"), ("in_vitro_5uM", "5 µM", "5uM")]):
        gx, gy0, gw, gh = 300 + j * 780, y + 470, 440, 330
        xs = [float(r[col]) for r in ps]; ys = [float(r["patient"]) for r in ps]
        xm, ym = max(abs(v) for v in xs) * 1.12, max(abs(v) for v in ys) * 1.12
        X = lambda v: gx + gw / 2 + v / xm * gw / 2; Y = lambda v: gy0 - gh / 2 - v / ym * gh / 2
        rect(gx + gw / 2, gy0 - gh, gw / 2, gh / 2, GREEN, 0.13); rect(gx, gy0 - gh / 2, gw / 2, gh / 2, GREEN, 0.13)
        line(gx, gy0 - gh / 2, gx + gw, gy0 - gh / 2, GREY, 2); line(gx + gw / 2, gy0, gx + gw / 2, gy0 - gh, GREY, 2)
        for a, b in zip(xs, ys): circle(X(a), Y(b), 8, BLUE if j == 0 else RED, 0.8)
        rect(gx, gy0 - gh, gw, gh, "none", stroke=INK, sw=2.5)
        text(gx + gw / 2, gy0 + 40, f"score in the atlas, {lab}", 25, anchor="middle")
        if j == 0: text(gx - 30, gy0 - gh / 2, "score in patients", 25, anchor="middle", rot=-90)
        text(gx + gw + 20, gy0 - gh + 30, f"{pw[key]['agree']} of {pw[key]['n_sets']} sets", 25); text(gx + gw + 20, gy0 - gh + 62, "same sign", 25)
        text(gx + gw + 20, gy0 - gh + 118, "<tspan font-style='italic'>ρ</tspan> = " + f"{pw[key]['rho']:.2f}".replace("-", "−"), 25)
    rect(300, y + 540, 26, 26, GREEN, 0.13, stroke=GREY, sw=1.5); text(340, y + 562, "same sign in the atlas and in patients", 25)
    text(110, y + 110, "score of a set: mean over its genes minus the mean over all genes", 25)
    y = 2270; panel("e", y, "Reproducibility of the patient profile within a cohort")
    hx, hy = 150, y + 170
    order = list(range(12)); random.Random(3).shuffle(order)
    for k in range(12):
        person(hx + k * 52, hy, PURPLE if order[k] < 6 else CYAN, 0.75)
    text(hx - 20, hy + 96, "patients divided at random, 200 times", 25)
    arrow(hx + 12 * 52 + 30, hy + 20, hx + 12 * 52 + 110)
    bx = hx + 12 * 52 + 160
    hd = [1, 1, -1, 1, -1, -1, 1, -1, 1, 1]; od = [1, 1, -1, 1, 1, -1, 1, -1, 1, 1]
    text(bx, hy - 40, "first half: 500 genes with the smallest <tspan font-style='italic'>P</tspan> value", 25); arrows(bx + 20, hy + 6, hd, PURPLE)
    text(bx, hy + 96, "second half: sign of the mean change", 25); arrows(bx + 20, hy + 142, od, CYAN)
    for i, (a, b) in enumerate(zip(hd, od)): rect(bx + 20 + i * 78 - 15, hy + 196, 30, 30, GREEN if a == b else EMPTY)
    text(bx - 20, hy + 219, "same direction", 25, anchor="end")
    finish("figS6_patients", 2720)


if __name__ == "__main__":
    fig_exposure(); fig_background(); fig_response(); fig_power(); fig_specificity(); fig_patients()

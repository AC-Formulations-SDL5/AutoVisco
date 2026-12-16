"""Table-of-contents graphic (8 cm x 4 cm, 600 dpi; svg/png/tif/pdf) for the revised manuscript.

The platform as a self-driving rheometry loop: (1) the cone descends through each cell of a multi-cell deck
(platform_schematic.svg, redrawn here as vectors), (2) the gap dependence of torque (Eq. 13) tells a viscous liquid
from slip or yield, (3) measured flow curves, n, K and the flag are reported, and (4) the loop closes back to the
next formulation without an operator. Drawing axes are in millimetres of the printed graphic.
"""
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Circle, Ellipse, FancyArrowPatch, FancyBboxPatch, PathPatch, Polygon
from matplotlib.path import Path as MPath

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import revision_reanalysis as rr  # noqa: E402

RES, FIG = HERE / "outputs", HERE / "figures"
INK, RED, LOOP = "#253e55", "#D93025", "#008C95"                 # ink and teal of the platform drawing
# one representative run per material (open symbols: flagged), in darker shades of the sample colours of the drawing
REPS = [("PEO", "10%300K_7158", "#1B87B8"), ("Sepineo", "1%sep_2148", "#2F9274"), ("Solagum", "1%sola_522", "#D9861A"),
        ("Carbopol", "980carb0.3%_49810", "#BF5C9A"), ("SYY", "SYY", "#6A5ABF")]
plt.rcParams.update({"font.family": "Arial", "font.size": 6, "axes.linewidth": 0.7, "svg.fonttype": "none",
                     "axes.edgecolor": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
                     "xtick.major.width": 0.7, "ytick.major.width": 0.7, "xtick.major.size": 2, "ytick.major.size": 2,
                     "xtick.labelsize": 5.5, "ytick.labelsize": 5.5, "axes.labelsize": 6, "lines.solid_capstyle": "round"})

nn = pd.read_csv(RES / "nonnewtonian_powerlaw.csv").replace({"family": {"PEG": "PEO"}})
flow = pd.read_csv(RES / "nonnewtonian_flowcurve_points.csv").replace({"family": {"PEG": "PEO"}})
gi = nn.status.astype(str).str.contains("gap-independent")
flagged = set(zip(nn.label[gi], nn.run[gi]))

W, H = 80, 40  # mm
fig = plt.figure(figsize=(W / 25.4, H / 25.4), dpi=600)
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W), ax.set_ylim(0, H), ax.set_aspect("equal"), ax.axis("off")


def step(x, y, k, text, color=INK):
    ax.add_patch(Circle((x, y), 1.5, fc=color, ec="none", zorder=5))
    ax.text(x, y - 0.08, str(k), color="w", fontsize=5.8, fontweight="bold", ha="center", va="center", zorder=6)
    ax.text(x + 2.2, y, text, color=color, fontsize=6.4, fontweight="bold", ha="left", va="center")


def draw_svg(path, x0, y0, width, view):
    """Draw the platform SVG as matplotlib vectors; view = (xmin, ymin, xmax, ymax) in SVG units.

    shortcut: covers only what this file uses (basic shapes, absolute M L Q C H V Z, translate); extend for others.
    """
    k = width / (view[2] - view[0])

    def visit(el, dx, dy):
        m = re.match(r"translate\(([-\d.]+)[ ,]+([-\d.]+)\)", el.get("transform", ""))
        if m:
            dx, dy = dx + float(m[1]), dy + float(m[2])

        def pt(x, y):
            return x0 + (float(x) + dx - view[0]) * k, y0 + (view[3] - float(y) - dy) * k

        tag, a = el.tag.split("}")[-1], el.attrib
        st = dict(fc=a.get("fill", "black"), ec=a.get("stroke", "none"), zorder=2, joinstyle="round",
                  lw=float(a.get("stroke-width", 1)) * k * 72 / 25.4, capstyle=a.get("stroke-linecap", "butt"))
        if tag == "rect":
            w, h, r = (float(a.get(q, 0)) * k for q in ("width", "height", "rx"))
            x, y = pt(a["x"], float(a["y"]) + float(a["height"]))
            ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}", **st))
        elif tag == "ellipse":
            ax.add_patch(Ellipse(pt(a["cx"], a["cy"]), 2 * float(a["rx"]) * k, 2 * float(a["ry"]) * k, **st))
        elif tag == "polygon":
            ax.add_patch(Polygon([pt(*p.split(",")) for p in a["points"].split()], closed=True, **st))
        elif tag == "line":
            ax.add_patch(PathPatch(MPath([pt(a["x1"], a["y1"]), pt(a["x2"], a["y2"])]), **st))
        elif tag == "path":
            v, c, cur = [], [], (0.0, 0.0)
            for cmd, args in re.findall(r"([A-Za-z])([^A-Za-z]*)", a["d"]):
                n = [float(q) for q in re.findall(r"-?[\d.]+", args)]
                if cmd == "Z":
                    v.append(v[0]), c.append(MPath.CLOSEPOLY)
                    continue
                n = {"H": lambda: [n[0], cur[1]], "V": lambda: [cur[0], n[0]]}.get(cmd, lambda: n)()
                code = {"M": MPath.MOVETO, "L": MPath.LINETO, "H": MPath.LINETO, "V": MPath.LINETO,
                        "Q": MPath.CURVE3, "C": MPath.CURVE4}[cmd]
                pts = list(zip(n[::2], n[1::2]))
                v += [pt(*p) for p in pts]
                c += [code] * len(pts)
                cur = pts[-1]
            ax.add_patch(PathPatch(MPath(v, c), **st))
        for child in el:
            visit(child, dx, dy)

    visit(ET.parse(path).getroot(), 0, 0)


# ------------------------------------------------------------------ 1: the platform
draw_svg(HERE / "platform_schematic.svg", 0.8, 13.6, 38.4, (54, 26, 1151, 608))
step(2.6, 37.4, 1, "measure")
ax.text(21.5, 11.1, "liquids, gels, pastes · 1–125 Pa s", ha="center", va="center", fontsize=6, color=INK)
ax.text(21.5, 8.3, "10% mean error · 1.1 min hands-on/sample", ha="center", va="center", fontsize=5.2, color=INK)

# ------------------------------------------------------------------ 2: gap physics (Eq. 13)
Y0, YH = 13.0, 21.2
a2 = fig.add_axes([44.6 / W, Y0 / H, 13.2 / W, YH / H])
h = np.linspace(0, 0.5, 80)
for n, c, lab, y in ((1.0, INK, "viscous", 0.40), (0.3, "#D9861A", "thinning", 0.755)):
    g = rr.G_n(h, n)
    a2.plot(h, g / g[0], color=c, lw=1.5)
    a2.text(0.5, y, lab, color=c, fontsize=6, ha="right", va="center")
a2.plot(h, np.ones_like(h), color=RED, lw=1.5, ls=(0, (2.4, 1.2)), dash_capstyle="butt")
a2.text(0.5, 1.03, "slip / yield", color=RED, fontsize=6, ha="right", va="bottom")
a2.set_xlim(0, 0.5), a2.set_ylim(0.25, 1.15)
a2.set_xticks([0, 0.5], ["0", "0.5"]), a2.set_yticks([])
a2.set_xlabel("gap h (mm)", labelpad=0)
a2.set_ylabel("torque", labelpad=2)
step(44.4, 37.4, 2, "physics test")

# ------------------------------------------------------------------ 3: reported rheology
a3 = fig.add_axes([65.7 / W, Y0 / H, 13.2 / W, YH / H])
for fam, lab, c in REPS:
    g = flow[(flow.family == fam) & (flow.label == lab)]
    run = g.groupby("run").size().idxmax()
    g = g[g.run == run].sort_values("gdot")
    fl = (lab, run) in flagged
    b, a = np.polyfit(np.log(g.gdot), np.log(g.eta_Pas), 1)
    g = g.iloc[np.unique(np.searchsorted(np.log(g.gdot), np.linspace(*np.log(g.gdot.iloc[[0, -1]]), 4)))]  # 4 spaced points
    a3.plot(g.gdot, np.exp(a) * g.gdot ** b, color=c, lw=1.3)
    a3.plot(g.gdot, g.eta_Pas, "o", ms=2.6, mfc="w" if fl else c, mec=c, mew=0.8)
    print(fam, lab, run, "flagged" if fl else "power law", len(g))
a3.set_xscale("log"), a3.set_yscale("log"), a3.minorticks_off()
a3.set_xlim(0.1, 600), a3.set_ylim(0.3, 1500)
a3.set_xticks([1e0, 1e2], ["1", "100"]), a3.set_yticks([1e0, 1e2], ["1", "100"])
a3.set_xlabel("shear rate (s$^{-1}$)", labelpad=0)
a3.set_ylabel("viscosity (Pa s)", labelpad=0)
a3.text(0.99, 0.99, "n, K + flag", transform=a3.transAxes, ha="right", va="top", fontsize=6, fontweight="bold", color=INK)
a3.plot(0.18, 0.62, "o", ms=2.6, mfc="w", mec=INK, mew=0.8)
a3.text(0.29, 0.62, "flagged", fontsize=5.5, ha="left", va="center", color=INK)
for a in (a2, a3):
    a.tick_params(pad=1)
    a.spines[["top", "right"]].set_visible(False)
step(65.2, 37.4, 3, "report")

# ------------------------------------------------------------------ 4: the loop closes without an operator
r, yl, xl, xr = 1.5, 4.8, 2.0, 72.6
ax.add_patch(FancyArrowPatch(path=MPath([(xr, 7.2), (xr, yl + r), (xr, yl), (xr - r, yl), (xl + r, yl), (xl, yl), (xl, yl + r), (xl, 13.0)],
                                        [1, 2, 3, 3, 2, 3, 3, 2]),
                             arrowstyle="-|>", mutation_scale=7, lw=1.3, color=LOOP, capstyle="round"))
step(23.0, 2.2, 4, "next formulation, no operator", color=LOOP)

for ext in ("svg", "png", "tif", "pdf"):
    fig.savefig(FIG / f"TOC_graphic.{ext}", dpi=600)
print("wrote", FIG / "TOC_graphic.svg")

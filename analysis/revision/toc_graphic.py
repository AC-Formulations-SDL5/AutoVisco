"""Table-of-contents graphic (8 cm x 4 cm, 600 dpi; svg/png/tif/pdf) for the revised manuscript.

The platform as a self-driving rheometry loop: (1) the gantry descends the cone through each cell of a multi-cell
deck, (2) the gap dependence of torque (Eq. 13) tells a viscous liquid from slip or yield, (3) n, K and the flag
are reported, and (4) the loop closes back to the next formulation without an operator.
Drawing axes are in millimetres of the printed graphic.
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Polygon, Rectangle, Circle

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import revision_reanalysis as rr  # noqa: E402

RES, FIG = HERE / "outputs", HERE / "figures"
FAM = {"PEO": "#4285F4", "Sepineo": "#34A853", "Solagum": "#FF6D00", "Carbopol": "#EA4335",
       "SYY": "#8E24AA", "Sekisui B-41": "#46BDC6"}
RED, INK, STEEL, LOOP = "#EA4335", "0.15", "0.45", "#1A73E8"
plt.rcParams.update({"font.family": "Arial", "font.size": 5, "axes.linewidth": 0.4, "svg.fonttype": "none",
                     "xtick.major.width": 0.4, "ytick.major.width": 0.4, "xtick.major.size": 1.5,
                     "ytick.major.size": 1.5, "xtick.labelsize": 4.5, "ytick.labelsize": 4.5,
                     "lines.solid_capstyle": "round"})

nn = pd.read_csv(RES / "nonnewtonian_powerlaw.csv").replace({"family": {"PEG": "PEO"}})
flow = pd.read_csv(RES / "nonnewtonian_flowcurve_points.csv").replace({"family": {"PEG": "PEO"}})
gi = nn.status.astype(str).str.contains("gap-independent")
flagged = set(zip(nn.label[gi], nn.run[gi]))

W, H = 80, 40  # mm
fig = plt.figure(figsize=(W / 25.4, H / 25.4), dpi=600)
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, W), ax.set_ylim(0, H), ax.set_aspect("equal"), ax.axis("off")


def step(x, y, k, text, color=INK):
    ax.add_patch(Circle((x, y), 1.25, fc=color, ec="none", zorder=5))
    ax.text(x, y - 0.05, str(k), color="w", fontsize=4.8, fontweight="bold", ha="center", va="center", zorder=6)
    if text:
        ax.text(x + 1.9, y, text, color=color, fontsize=5, fontweight="bold", ha="left", va="center")


def rbox(x, y, w, h, **kw):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.6", **kw))


def arrow(p0, p1, color=STEEL, lw=0.8, ms=5, **kw):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=ms, lw=lw, color=color, **kw))


# ------------------------------------------------------------------ 1: gantry over a multi-cell deck
rbox(2.5, 5.0, 37.0, 2.2, fc="0.82", ec="none")                                   # deck
for x in (4.2, 37.8):                                                              # gantry posts
    ax.add_patch(Rectangle((x - 0.7, 7.2), 1.4, 23.0, fc="0.62", ec="none"))
rbox(2.8, 29.6, 36.4, 2.0, fc="0.5", ec="none")                                    # x beam
ax.text(31.0, 30.6, "AutoVisco", color="w", fontsize=4.6, fontweight="bold", ha="center", va="center")
cells = ["PEO", "Sepineo", "Solagum", "Carbopol", "SYY"]
cx = [8.5, 13.9, 19.3, 24.7, 30.1]
for fam, x in zip(cells, cx):
    ax.add_patch(Rectangle((x - 2.0, 7.4), 4.0, 6.4, fc=FAM[fam], alpha=0.28, ec="none"))   # sample
    ax.plot([x - 2.2, x - 2.2, x + 2.2, x + 2.2], [15.0, 7.2, 7.2, 15.0], color=INK, lw=0.6)
    if fam == "SYY":                                                                     # filler particles
        rng = np.random.default_rng(3)
        for px, py in zip(rng.uniform(x - 1.6, x + 1.6, 9), rng.uniform(8.0, 13.2, 9)):
            ax.add_patch(Circle((px, py), 0.38, fc=FAM[fam], alpha=0.55, ec="none"))
ax.text(19.3, 3.3, "multi-cell deck: liquids, gels, pastes", ha="center", va="center", fontsize=4.6, color=INK)
xw = 35.3                                                                          # wash station
ax.add_patch(Rectangle((xw - 1.6, 7.4), 3.2, 5.6, fc="#BFD9F5", ec="none"))
ax.plot([xw - 1.8, xw - 1.8, xw + 1.8, xw + 1.8], [14.0, 7.2, 7.2, 14.0], color=INK, lw=0.6)
for px, py in ((xw - 0.6, 9.5), (xw + 0.5, 11.0), (xw - 0.1, 12.2)):
    ax.add_patch(Circle((px, py), 0.35, fc="w", ec="#7FB3EA", lw=0.3))
ax.text(xw - 0.4, 15.2, "wash", ha="center", va="bottom", fontsize=4.2, color=STEEL)
xc = cx[2]                                                                         # head over cell 3
rbox(xc - 2.6, 28.7, 5.2, 3.8, fc="0.3", ec="none")                                # carriage
ax.add_patch(Rectangle((xc - 0.45, 24.0), 0.9, 4.7, fc="0.55", ec="none"))          # z-rail
rbox(xc - 2.3, 19.3, 4.6, 4.9, fc="0.25", ec="none")                                # torque head
ax.text(xc, 21.75, "T", color="w", fontsize=5, fontweight="bold", ha="center", va="center")
ax.add_patch(Rectangle((xc - 0.25, 13.2), 0.5, 6.1, fc="0.6", ec="none"))           # shaft
ax.add_patch(Polygon([[xc - 1.8, 13.4], [xc + 1.8, 13.4], [xc, 9.0]], closed=True, fc="0.85", ec="0.3", lw=0.4))
arrow((xc + 3.4, 24.5), (xc + 3.4, 16.5), color=RED)
ax.text(xc + 4.0, 20.5, "descend\n+ speeds", color=RED, fontsize=4.4, ha="left", va="center", linespacing=1.1)
ax.add_patch(FancyArrowPatch((8.0, 33.4), (30.5, 33.4), arrowstyle="<|-|>", mutation_scale=4, lw=0.5, color=STEEL))
ax.text(9.0, 34.0, "next cell", color=STEEL, fontsize=4.4, ha="left", va="bottom")
step(3.2, 37.6, 1, "measure")

# ------------------------------------------------------------------ 2: gap physics (Eq. 13)
arrow((40.3, 19.5), (44.6, 19.5), ms=6)
ax.text(42.4, 20.6, "T(h, Ω)", ha="center", va="bottom", fontsize=4.4, color=STEEL)
a2 = fig.add_axes([49.0 / W, 11.0 / H, 12.0 / W, 21.0 / H])
h = np.linspace(0, 0.5, 80)
for n, c, lab, dy in ((1.0, INK, "viscous", -0.06), (0.3, FAM["Solagum"], "thinning", 0.05)):
    g = rr.G_n(h, n)
    a2.plot(h, g / g[0], color=c, lw=0.9)
    a2.text(0.5, g[-1] / g[0] + dy, lab, color=c, fontsize=4.4, ha="right", va="bottom" if dy > 0 else "top")
a2.plot(h, np.full_like(h, 0.985), color=RED, lw=0.9, ls=(0, (2.2, 1.1)))
a2.text(0.5, 1.03, "slip / yield", color=RED, fontsize=4.4, ha="right", va="bottom")
a2.set_xlim(0, 0.5), a2.set_ylim(0.25, 1.2)
a2.set_xticks([0, 0.5], ["0", "0.5"]), a2.set_yticks([])
a2.set_xlabel("gap h (mm)", labelpad=0.5, fontsize=4.6)
a2.set_ylabel("torque", labelpad=1, fontsize=4.6)
step(47.2, 34.4, 2, "physics test")

# ------------------------------------------------------------------ 3: reported rheology
a3 = fig.add_axes([66.6 / W, 11.0 / H, 12.4 / W, 21.0 / H])
for (fam, lab, run), g in flow.groupby(["family", "label", "run"]):
    if fam in FAM:
        g = g.sort_values("gdot")
        a3.plot(g.gdot, g.eta_Pas, color=FAM[fam], lw=0.7, alpha=0.9,
                ls=(0, (1.8, 1)) if (lab, run) in flagged else "-")
a3.set_xscale("log"), a3.set_yscale("log"), a3.minorticks_off()
a3.set_xticks([1e0, 1e2], ["1", "100"]), a3.set_yticks([1e0, 1e2], ["1", "100"])
a3.set_xlabel("γ̇ (s$^{-1}$)", labelpad=0.5, fontsize=4.6)
a3.set_ylabel("η (Pa s)", labelpad=0.5, fontsize=4.6)
a3.text(0.96, 0.97, "n, K\n+ flag", transform=a3.transAxes, ha="right", va="top", fontsize=4.8,
        fontweight="bold", color=INK, linespacing=1.05)
for a in (a2, a3):
    a.tick_params(pad=0.8)
    for sp in ("top", "right"):
        a.spines[sp].set_visible(False)
step(64.4, 34.4, 3, "report")

# ------------------------------------------------------------------ 4: loop closes without an operator
arrow((76.5, 35.6), (xc + 2.0, 33.0), color=LOOP, lw=1.0, ms=6, connectionstyle="arc3,rad=0.13", zorder=4)
step(30.5, 37.0, 4, None, color=LOOP)
ax.text(32.4, 37.0, "next formulation, no operator", color=LOOP, fontsize=4.8, fontweight="bold",
        ha="left", va="center", zorder=6, bbox=dict(fc="w", ec="none", pad=0.4))

# ------------------------------------------------------------------ headline numbers
ax.text(79.2, 2.2, "1–125 Pa s · 10% mean error · 1.1 min hands-on per sample", ha="right", va="center",
        fontsize=4.5, color=STEEL)

for ext in ("svg", "png", "tif", "pdf"):
    fig.savefig(FIG / f"TOC_graphic.{ext}", dpi=600)
print("wrote", FIG / "TOC_graphic.svg")

"""Figures for the revised AutoVisco manuscript (Figs. 2B-D, 3-7, S2, S5 and S8).

Every panel is computed from the public data release through revision_reanalysis.py; run that script
first. Usage: python analysis/revision/revision_figures.py [repo root] [output dir] [figure dir]
"""
from __future__ import annotations

import glob
import sys
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

sys.argv += [None] * (4 - len(sys.argv))
REPO = Path(sys.argv[1] or Path(__file__).resolve().parents[2])
RES = Path(sys.argv[2] or Path(__file__).resolve().parent / "outputs")
FIG = Path(sys.argv[3] or Path(__file__).resolve().parent / "figures")
FIG.mkdir(parents=True, exist_ok=True)
sys.argv = [sys.argv[0], str(REPO), str(RES)]
import revision_reanalysis as rr  # noqa: E402

mpl.rcParams.update({"font.family": "Arial", "font.size": 9, "axes.linewidth": 0.8, "axes.labelsize": 9,
                     "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 7, "legend.frameon": False,
                     "xtick.direction": "out", "ytick.direction": "out", "xtick.top": False, "ytick.right": False,
                     "xtick.major.size": 3, "ytick.major.size": 3, "xtick.minor.size": 1.6, "ytick.minor.size": 1.6,
                     "xtick.major.width": 0.7, "ytick.major.width": 0.7, "xtick.minor.width": 0.5, "ytick.minor.width": 0.5,
                     "lines.markeredgecolor": "k", "lines.markeredgewidth": 0.35, "errorbar.capsize": 0,
                     "svg.fonttype": "none", "pdf.fonttype": 42, "lines.linewidth": 1.2})
BLUE, RED, YEL, GRN, ORA, CYA, PUR, GREY = "#4285F4", "#EA4335", "#FBBC05", "#34A853", "#FF6D00", "#46BDC6", "#8E24AA", "#9AA0A6"
FAM = {"PEO": BLUE, "Sepineo": GRN, "Solagum": ORA, "Carbopol": RED, "SYY": PUR, "Sekisui B-41": CYA, "HY-500": GREY}
CMAP = mpl.colors.LinearSegmentedColormap.from_list("g", [BLUE, YEL, RED])


def letter(ax, s):
    ax._panel_letter = s  # placed in save(), after layout, just left of the panel's axis labels


def save(fig, name):
    eng = fig.get_layout_engine()
    if eng is not None:
        eng.set(w_pad=0.04, h_pad=0.10, wspace=0.02, hspace=0.02)
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    inv = fig.transFigure.inverted()
    L = []
    for ax in fig.axes + [a for sf in fig.subfigs for a in sf.axes]:
        s = getattr(ax, "_panel_letter", None)
        if s:
            L.append([s, ax.get_tightbbox(rend).transformed(inv).x0, ax.get_window_extent(rend).transformed(inv).y1])
    for k, tol in ((1, 0.1), (2, 0.04)):  # letters share x within a column and y within a row
        for item in L:
            group = [o[k] for o in L if abs(o[k] - item[k]) < tol]
            item.append(min(group) if k == 1 else max(group))
    for s, _, _, x, y in L:
        fig.text(x, y + 0.012, s, fontsize=11, fontweight="normal", va="bottom", ha="left")
    fig.set_layout_engine("none")
    for ext in ("svg", "pdf"):
        fig.savefig(FIG / f"{name}.{ext}", bbox_inches="tight", pad_inches=0.02)
    fig.savefig(FIG / f"{name}.png", dpi=600, bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)


cal = rr.load_calibration_table()
c = rr.calibrate(cal)
auto = pd.read_csv(RES / "silicone_automatic_descents.csv")
nn = pd.read_csv(RES / "nonnewtonian_powerlaw.csv").replace({"family": {"PEG": "PEO"}})
flow = pd.read_csv(RES / "nonnewtonian_flowcurve_points.csv").replace({"family": {"PEG": "PEO"}})
loo = pd.read_csv(RES / "calibration_loo.csv")
mu_norm = mpl.colors.LogNorm(1, 125)



# ------------------------------------------------------------------ Figure 2: manual descent (photo panel + physics of the record)
def figure2():
    man = pd.read_csv(REPO / "data/01_manual_descent/manual_vs_auto_drag.csv", header=1)
    man["Label"] = man.Label.ffill()
    oils = [("sigma_60000", "60 Pa s, 0.7 rpm", RED), ("sigma_10000", "10 Pa s, 4.3 rpm", ORA), ("sigma_1000", "1 Pa s, 45 rpm", BLUE)]
    fig = plt.figure(figsize=(7.1, 4.05), layout="constrained")
    top, bot = fig.subfigures(2, 1, height_ratios=[2.15, 1.9])
    ax = top.subplots()
    ax.imshow(plt.imread(Path(__file__).resolve().parent / "inputs" / "fig2_panelA.png"))
    ax.axis("off")
    letter(ax, "A")
    axB, axC, axD = bot.subplots(1, 3)
    hh = np.linspace(0, 0.42, 100)
    spread, sens = [], []
    for lab, name, col in oils:
        g = man[man.Label == lab][["height_mm", "Torque_%", "Rotational_Drag"]].dropna().sort_values("height_mm")
        pos = g[g.height_mm >= 0]
        f = rr.fit_reg(pos.height_mm.values, pos["Torque_%"].values)
        r2 = 1 - np.sum((pos["Torque_%"] - rr.reg_hyperbola(pos.height_mm, f["A"], f["B"], f["hc"])) ** 2) / np.sum(
            (pos["Torque_%"] - pos["Torque_%"].mean()) ** 2)
        axB.plot(g.height_mm, g["Torque_%"], "o", ms=2.8, color=col, label=f"{name} (R² = {r2:.3f})")
        axB.plot(hh, rr.reg_hyperbola(hh, f["A"], f["B"], f["hc"]), "-", color=col, lw=0.9)
        D0 = np.interp(0, g.height_mm, g.Rotational_Drag)
        axC.plot(pos.height_mm, pos.Rotational_Drag / D0, "o", ms=2.8, color=col)
        spread.append(np.interp(hh, pos.height_mm, pos.Rotational_Drag / D0))
        e = (pos.Rotational_Drag / D0 - 1) * 100
        axD.plot(pos.height_mm * 1000, e, "o", ms=2.8, color=col)
        sens.append(np.interp([13, 50], pos.height_mm * 1000, e))
    axB.axvspan(-0.05, 0, color="0.85", lw=0)
    axB.text(-0.045, 0.03, "past\ncontact", transform=axB.get_xaxis_transform(), fontsize=5.8, color="0.35", va="bottom")
    axB.set_xlim(-0.05, 0.45)
    axB.set_xlabel("Height h (mm)")
    axB.set_ylabel("Torque T (% full scale)")
    axB.legend(loc="upper right", fontsize=5.6, handletextpad=0.2, borderaxespad=0.2, title="lines: Eq. 9 fit", title_fontsize=5.6)
    letter(axB, "B")
    G1 = rr.G_n(hh)
    axC.plot(hh, G1 / G1[0], "k-", lw=1, label="Eq. 7, ideal cone (no fit)")
    sp = np.ptp(np.array(spread), axis=0) / np.mean(np.array(spread), axis=0) * 100
    rms = np.sqrt(np.mean((np.array(spread) / (G1 / G1[0]) - 1) ** 2)) * 100
    axC.text(0.97, 0.80, f"60-fold viscosity range,\none shape: spread ≤ {sp.max():.0f}%\nRMS from Eq. 7: {rms:.1f}%",
             transform=axC.transAxes, ha="right", va="top", fontsize=6.2)
    axC.set_xlabel("Height h (mm)")
    axC.set_ylabel("D / D(contact)")
    axC.legend(loc="upper right", fontsize=5.8, borderaxespad=0.2)
    letter(axC, "C")
    s13, s50 = np.mean(sens, axis=0)
    hm = np.linspace(0, 100, 50)
    Gm = rr.G_n(hm / 1000)
    axD.plot(hm, (Gm / Gm[0] - 1) * 100, "k-", lw=1, label="Eq. 7")
    axD.axvline(13, color="0.5", lw=0.6, ls=":")
    axD.text(0.97, 0.97, f"gap set too high by\n13 µm (one step): {s13:+.0f}%\n50 µm: {s50:+.0f}%", transform=axD.transAxes,
             ha="right", va="top", fontsize=6.2)
    axD.legend(loc="lower left", fontsize=6)
    axD.set_xlim(0, 100)
    axD.set_ylim(-35, 2)
    axD.set_xlabel(r"Gap-setting error $\Delta h$ (µm)")
    axD.set_ylabel("Viscosity error (%)")
    letter(axD, "D")
    save(fig, "Figure_2")


# ------------------------------------------------------------------ Figure 3: lubrication framework
def figure3():
    fig, axs = plt.subplots(2, 3, figsize=(7.1, 4.4), layout="constrained")
    axs = axs.ravel()
    h = np.linspace(0, 1.0, 201)
    ax = axs[0]
    G1 = rr.G_n(h)
    ax.plot(h, G1 / G1[0], color="k", label="Eq. 7 (exact, n = 1)")
    ax.plot(h, rr.HC_GEO / (h + rr.HC_GEO), "--", color=RED, label=r"Eq. 9, $h_{c}$ = 3$R$tan$\alpha$/4")
    for n, col in ((0.6, BLUE), (0.3, GRN)):
        g = rr.G_n(h, n)
        ax.plot(h, g / g[0], color=col, label=f"Eq. 13, n = {n}")
    dev = np.max(np.abs(rr.HC_GEO / (h + rr.HC_GEO) / (G1 / G1[0]) - 1)) * 100
    ax.text(0.97, 0.97, f"Eq. 9 vs Eq. 7: ≤ {dev:.1f}%\nlower n: flatter gap\ndependence", transform=ax.transAxes,
            ha="right", va="top", fontsize=6.5)
    ax.set_xlabel("Tip clearance h (mm)")
    ax.set_ylabel(r"Torque / torque at contact")
    ax.set_ylim(-0.08, 1.05)
    ax.legend(loc="lower left", fontsize=6, handlelength=1.5, borderaxespad=0.2)
    letter(ax, "A")

    ax = axs[1]
    ir = ax.inset_axes([0.0, 0.0, 1.0, 0.27])  # residual strip inside the panel, coloured by viscosity
    dv = []
    for s in sorted(cal, key=lambda q: q["mu_ref"]):
        f = rr.fit_reg(s["h"], s["D"], c["hc"])
        y = (s["D"] - f["B"]) / f["A"]
        col = CMAP(mu_norm(s["mu_ref"] / 1000))
        ax.plot(s["h"], y, "-", color=col, lw=0.8, alpha=0.9)
        r_ = (y * (s["h"] + c["hc"]) - 1) * 100
        dv.append(r_)
        ir.plot(s["h"], r_, "o", ms=2.4, color=col, mec="none")
    dv = np.concatenate(dv)
    hh = np.linspace(0, 0.5, 100)
    ax.plot(hh, 1 / (hh + c["hc"]), "k--", lw=1)
    ax.text(0.95, 0.95, rf"model 1/(h + $h_{{c}}^{{\star}}$), $h_{{c}}^{{\star}}$ = {c['hc']:.2f} mm" + "\n"
            + f"{len(cal)} oils, RMS deviation {np.sqrt(np.mean(dv ** 2)):.1f}%", transform=ax.transAxes,
            ha="right", va="top", fontsize=6.2)
    ir.axhline(0, color="k", lw=0.6)
    ir.set_ylim(-6, 6)
    ir.set_yticks([-4, 0, 4], ["−4", "0", "4"], fontsize=5.5)
    ir.set_xticks([])
    ir.set_xlim(ax.get_xlim())
    ir.text(0.99, 0.92, "residual (%)", transform=ir.transAxes, ha="right", va="top", fontsize=5.8)
    ir.patch.set_alpha(0.85)
    ax.set_ylim(-0.25, 4.7)
    ax.set_yticks([2, 3, 4])
    ax.set_xlabel("Height above endpoint h (mm)")
    ax.set_ylabel(r"(D $-$ B)/A (mm$^{-1}$)")
    sm = mpl.cm.ScalarMappable(norm=mu_norm, cmap=CMAP)
    cb = fig.colorbar(sm, ax=ax, pad=0.02, fraction=0.06, aspect=25)
    cb.set_label(r"$\mu_{ref}$ (Pa s)", fontsize=7, labelpad=1)
    cb.ax.tick_params(labelsize=6.5)
    letter(ax, "B")

    ax = axs[2]
    rows = []
    for f in sorted(glob.glob(str(REPO / "data/08_analysis_outputs/model_comparison_*kcp.csv"))):
        d = pd.read_csv(f, index_col=0)
        rows.append(d["ΔAIC"].rename(float(Path(f).stem.split("_")[-1][:-3])))
    t = pd.DataFrame(rows).sort_index()
    names = {"regularized": "reg. hyperbola", "gen_power": "gen. power", "saturation": "saturation", "hyperbolic": "hyperbola"}
    cols = {"regularized": RED, "gen_power": GREY, "saturation": GREY, "hyperbolic": GREY}
    order = ["regularized", "gen_power", "saturation", "hyperbolic"]
    for i, m in enumerate(order):
        v = t[m].values + 1  # +1 so the best model (dAIC = 0) sits at 1 on the log axis
        ax.plot(i + np.linspace(-0.2, 0.2, len(v)), v, "o", ms=3.5, color=cols[m])
        ax.hlines(np.median(v), i - 0.3, i + 0.3, color="k", lw=1)
    ax.axhline(11, color="0.4", lw=0.6, ls=":")
    ax.text(3.55, 13, r"$\Delta$AIC > 10: no support", ha="right", va="bottom", fontsize=6, color="0.35")
    wins = int((t["regularized"] == 0).sum())
    ax.text(0, 0.8, f"best: {wins}/{len(t)}", ha="center", va="top", fontsize=6, color=RED)
    ax.set_yscale("log")
    ax.set_ylim(0.4, 400)
    ax.set_xlim(-0.6, 3.6)
    ax.set_xticks(range(4), ["Reg.\nhyperbola", "Gen.\npower", "Satu-\nration", "Hyper-\nbola"], fontsize=7)
    ax.set_ylabel(r"$\Delta$AIC + 1")
    ax.text(0.04, 0.96, f"{len(t)} standards, {t.index.min():g}–{t.index.max():g} Pa s", transform=ax.transAxes,
            va="top", fontsize=6.5)
    letter(ax, "C")

    ax = axs[3]
    hp = pd.read_csv(REPO / "data/02_hitpoints/hitpoints.csv")
    bad = (hp - hp.median()).abs() > 1.0  # one logged value (cell 12, -132.56 mm) is twice the true height: acquisition error
    hp = hp.mask(bad)
    off = hp - hp["cell_1"].median()
    ax.boxplot([off[col].dropna().values for col in off.columns], positions=range(1, off.shape[1] + 1), widths=0.6,
               patch_artist=True, boxprops=dict(facecolor=mpl.colors.to_rgba(BLUE, 0.25), edgecolor="k", lw=0.6),
               medianprops=dict(color="k", lw=1), whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6),
               flierprops=dict(marker="o", ms=2, mfc="none", mec="0.4"))
    ax.set_xticks(range(1, 19, 2), [str(i) for i in range(1, 19, 2)])
    ax.set_xlabel("Cell")
    ax.set_ylabel(r"$\Delta$ contact height (mm)")
    med = off.median()
    iqr = (off.quantile(0.75) - off.quantile(0.25))
    ax.annotate("", xy=(18.9, med.max()), xytext=(18.9, med.min()),
                arrowprops=dict(arrowstyle="<->,head_length=0.25,head_width=0.12", lw=0.7, color=RED, shrinkA=0, shrinkB=0))
    ax.text(19.9, (med.max() + med.min()) / 2, f"between cells\n{med.max() - med.min():.1f} mm", color=RED, fontsize=6.2,
            rotation=90, ha="center", va="center", multialignment="center")
    ax.text(1, 1.55, f"within a cell: IQR ≤ {iqr.max():.2f} mm", fontsize=6.2, va="top")
    ax.set_xlim(0.2, 21.0)
    letter(ax, "D")

    ax = axs[4]
    ng = np.linspace(0.15, 1.0, 60)
    hwin = np.linspace(0, 0.4, 21)
    Sg = [rr.lubrication_shape_factors(hwin, n, c["hc"])[1] for n in ng]
    S1 = [rr.steepness(s["h"], s["D"]) for s in cal]
    ax.plot(ng, Sg, "k-", label="Eq. 13 prediction")
    ax.fill_between(ng, 0.9, 0.95 * np.array(Sg), color=RED, alpha=0.08, lw=0)
    ax.text(0.98, 0.915, "flag zone:\nS < 0.95 × prediction", fontsize=5.8, color=RED, va="bottom", ha="right")
    med = np.median(S1)
    ax.errorbar(1, med, yerr=[[med - min(S1)], [max(S1) - med]], fmt="s", ms=4, color=GREY, mec="k", ecolor="0.3",
                elinewidth=0.8, capsize=2, label=f"silicone (N = {len(S1)})")
    d = nn[nn.n_fixed_height.notna() & nn.S_median.notna() & (nn.n_speeds >= 3)]
    for fam, g in d.groupby("family"):
        ax.plot(g.n_fixed_height, g.S_median, "o", ms=3.5, color=FAM[fam], label=f"{fam} (N = {len(g)})")
    ax.set_xlabel("Flow index n (Eq. 14)")
    ax.set_ylabel("Gap steepness S")
    ax.set_ylim(0.9, 2.05)
    ax.legend(loc="upper left", ncol=2, fontsize=5.5, columnspacing=0.6, handlelength=1, handletextpad=0.3)
    letter(ax, "E")

    ax = axs[5]
    lub = pd.read_csv(RES / "lubrication_vs_hyperbola.csv")
    ax.plot(lub.mu_ref_Pas, lub.ratio_mu_lub_to_ref, "o", ms=3.5, color=BLUE, label="direct Eq. 7 fit")
    beta = np.exp(np.median(np.log(lub.ratio_mu_lub_to_ref)))
    q1, q3 = np.percentile(lub.ratio_mu_lub_to_ref, [25, 75])
    ax.axhspan(q1, q3, color=RED, alpha=0.12, lw=0)
    ax.axhline(beta, color=RED, ls="--", label=rf"$\beta$ = {beta:.2f} (IQR {q1:.2f}–{q3:.2f})")
    ax.set_xscale("log")
    ax.set_ylim(1.0, 1.9)
    ax.set_xlabel(r"$\mu_{ref}$ (Pa s)")
    ax.set_ylabel(r"$\mu_{Eq. 7}$ / $\mu_{ref}$")
    tr = stats.linregress(np.log10(lub.mu_ref_Pas), np.log(lub.ratio_mu_lub_to_ref))
    ax.text(0.04, 0.05, f"no trend with viscosity:\nslope {tr.slope:+.3f} ± {tr.stderr:.3f}/decade, p = {tr.pvalue:.2f}",
            transform=ax.transAxes, fontsize=6, va="bottom")
    ax.legend(loc="upper right", fontsize=6.5)
    letter(ax, "F")
    save(fig, "Figure_3")



# ------------------------------------------------------------------ Figure 4: physical basis (schematic, curves from Eq. 13)
def figure4():
    from matplotlib.patches import FancyArrowPatch, Polygon, Rectangle
    fig = plt.figure(figsize=(7.1, 2.45), layout="constrained")
    axA, axB, axC = fig.subplots(1, 3, gridspec_kw=dict(width_ratios=[1.15, 1.25, 0.95]))
    SAMPLE, STEEL = "#DCE8FA", "#C9CDD2"

    # A: geometry of the lifted cone (angle exaggerated)
    ax = axA
    ax.set_aspect("equal")
    ax.axis("off")
    t, h = np.tan(np.deg2rad(14)), 0.07
    ax.add_patch(Rectangle((-1.25, -0.16), 2.5, 0.16, fc=STEEL, ec="k", lw=0.6))
    ax.add_patch(Polygon([(-1.08, 0), (-1.0, h + t), (0, h), (1.0, h + t), (1.08, 0)], fc=SAMPLE, ec="none"))
    ax.add_patch(Polygon([(-1, h + t), (0, h), (1, h + t), (1, h + t + 0.2), (0.12, h + t + 0.2), (0.12, 0.95),
                          (-0.12, 0.95), (-0.12, h + t + 0.2), (-1, h + t + 0.2)], fc="#9AA3AD", ec="k", lw=0.7))
    ax.add_patch(FancyArrowPatch((-0.3, 0.8), (0.3, 0.8), connectionstyle="arc3,rad=0.35", arrowstyle="-|>,head_length=3,head_width=1.8",
                                 color="k", lw=0.8))
    ax.text(0.36, 0.82, r"$\omega$", fontsize=9, va="center")
    for r_ in (0.4, 0.8):  # linear velocity profiles u = omega r z / H
        H = h + r_ * t
        for z in np.linspace(0.15, 1, 4) * H:
            ax.annotate("", xy=(r_ + 0.42 * r_ * z / H, z), xytext=(r_, z),
                        arrowprops=dict(arrowstyle="-|>,head_length=0.18,head_width=0.08", color=BLUE, lw=0.6, shrinkA=0, shrinkB=0))
        ax.plot([r_, r_ + 0.42 * r_], [0, H], color=BLUE, lw=0.6, ls=":")
    r_ = -0.95; H = h + abs(r_) * t
    ax.annotate("", xy=(r_, 0), xytext=(r_, H), arrowprops=dict(arrowstyle="<->,head_length=0.2,head_width=0.08", lw=0.6, shrinkA=0, shrinkB=0))
    ax.text(r_ - 0.05, H / 2 + 0.02, r"$H(r)=h+r\,\tan\alpha$", ha="right", va="center", fontsize=6.5)
    ax.annotate("", xy=(0, 0), xytext=(0, h), arrowprops=dict(arrowstyle="<->,head_length=0.15,head_width=0.06", lw=0.6, shrinkA=0, shrinkB=0))
    ax.text(0.04, -0.3, r"$h$ $\rightarrow$ 0 at the detected endpoint", fontsize=6.5, ha="center", va="top")
    ax.text(-0.02, h / 2, "h", fontsize=6.5, ha="right", va="center")
    ax.plot([0, -0.75], [h, h], color="k", lw=0.5, ls=(0, (2, 1.5)))
    ax.text(-0.62, h + 0.075, r"$\alpha$", fontsize=7, va="center", ha="center")
    ax.text(0.0, 1.32, r"local shear rate  $\dot{\gamma}(r)=\omega r/H(r)$", ha="center", fontsize=7)
    ax.text(0.0, 1.13, r"at contact: $\dot{\gamma}=\omega/\tan\alpha$, uniform (Eq. 11)", ha="center", fontsize=7, color=BLUE)
    ax.text(1.25, -0.42, "angle exaggerated", fontsize=5.5, color="0.4", ha="right", va="top")
    ax.set_xlim(-1.75, 1.3)
    ax.set_ylim(-0.55, 1.45)
    letter(ax, "A")

    # B: velocity profiles in the gap and their drag signature
    ax = axB
    ax.axis("off")
    ax.set_xlim(0, 3)
    ax.set_ylim(0, 2)
    regimes = [("viscous flow", "lin", BLUE), ("wall slip", "slip", RED), ("yield: band + plug", "plug", RED)]
    hs = np.linspace(0, 0.4, 41)
    for i, (name, kind, col) in enumerate(regimes):
        x0, y0, w, H = i + 0.12, 1.12, 0.76, 0.5
        ax.add_patch(Rectangle((x0, y0 - 0.06), w, 0.06, fc=STEEL, ec="k", lw=0.5))
        ax.add_patch(Rectangle((x0, y0 + H), w, 0.06, fc="#9AA3AD", ec="k", lw=0.5))
        ax.add_patch(Rectangle((x0, y0), w, H, fc=SAMPLE, ec="none"))
        ax.annotate("", xy=(x0 + w, y0 + H + 0.14), xytext=(x0 + w - 0.3, y0 + H + 0.14),
                    arrowprops=dict(arrowstyle="-|>,head_length=0.25,head_width=0.1", lw=0.6, color="k"))
        zz = np.linspace(0.08, 0.92, 6)
        u = dict(lin=zz, slip=np.full_like(zz, 0.5), plug=np.clip((zz - 0.7) / 0.3, 0, 1))[kind]
        for z, ui in zip(zz, u):
            if ui > 0.02:
                ax.annotate("", xy=(x0 + 0.08 + 0.55 * ui, y0 + z * H), xytext=(x0 + 0.08, y0 + z * H),
                            arrowprops=dict(arrowstyle="-|>,head_length=0.15,head_width=0.07", lw=0.6, color=col, shrinkA=0, shrinkB=0))
        if kind == "slip":
            for yy in (y0 + 0.02, y0 + H - 0.04):
                ax.text(x0 + w - 0.03, yy, "slip", fontsize=5, color=col, ha="right", va="center", style="italic")
        ax.text(x0 + w / 2, y0 + H + 0.3, name, ha="center", va="bottom", fontsize=6.5, color=col)
        ia = ax.inset_axes([x0 + 0.02, 0.18, w - 0.04, 0.62], transform=ax.transData)
        if kind == "lin":
            for n, ls in ((1.0, "-"), (0.3, "--")):
                g = rr.G_n(hs, n)
                ia.plot(hs, g / np.interp(0.2, hs, g), color=col, ls=ls, lw=1)
            S1, S3 = (rr.G_n(np.array([0.0]), n)[0] / rr.G_n(np.array([0.2]), n)[0] for n in (1.0, 0.3))
            ia.text(0.98, 0.95, f"n = 1: S = {S1:.2f}\nn = 0.3: S = {S3:.2f}", transform=ia.transAxes, ha="right", va="top", fontsize=4.8)
        else:
            ia.plot(hs, np.ones_like(hs), color=col, lw=1)
            ia.text(0.98, 0.95, "S ≈ 1: flagged", transform=ia.transAxes, ha="right", va="top", fontsize=5.2, color=col)
        ia.axvline(0.2, color="0.6", lw=0.5, ls=":")
        ia.set_ylim(0.55, 2.0)
        ia.set_xticks([0, 0.2, 0.4], ["0", "0.2", "0.4"], fontsize=5.5)
        ia.set_yticks([1, 1.5, 2] if i == 0 else [], ["1", "1.5", "2"] if i == 0 else [], fontsize=5.5)
        ia.tick_params(length=2, pad=1)
        ia.set_xlabel("h (mm)", fontsize=6, labelpad=1)
        if i == 0:
            ia.set_ylabel("D / D(0.2 mm)", fontsize=6, labelpad=1)
    letter(ax, "B")

    # C: fixed-height speed scaling (Eq. 14) for a power-law fluid
    ax = axC
    n, K = 0.5, 40.0
    rpm = np.array([0.5, 1, 2, 4, 8])
    for z, col in zip((0.4, 0.2, 0.1, 0.0), (YEL, ORA, RED, "#8B1A1A")):
        T = 100 * K * (2 * np.pi * rpm / 60) ** n * rr.G_n(np.array([z]), n)[0] / rr.M_FULL
        ax.loglog(rpm, T, "o-", ms=3, color=col, lw=1)
        ax.text(rpm[-1] * 1.12, T[-1], f"{z:g} mm", fontsize=5.8, va="center", color=col)
    ax.set_xlabel(r"Speed $\Omega$ (rpm)")
    ax.set_ylabel(r"Torque $T$ (% full scale)")
    ax.text(0.04, 0.97, f"same slope n = {n:g} at every h:\nn needs neither h, " + r"$h_{c}$" + "\nnor the gap zero (Eq. 14)",
            transform=ax.transAxes, va="top", fontsize=6)
    ax.text(0.96, 0.04, f"power-law fluid, n = {n:g}", transform=ax.transAxes, ha="right", fontsize=5.8, color="0.4")
    ax.minorticks_off()
    ax.set_xlim(0.4, 22)
    ax.set_xticks([0.5, 1, 2, 4, 8], ["0.5", "1", "2", "4", "8"])
    ax.set_yticks([20, 40, 60, 100], ["20", "40", "60", "100"])
    ax.set_ylim(12, 110)
    letter(ax, "C")
    save(fig, "Figure_4")


# ------------------------------------------------------------------ Figure 5: calibration and validation
def figure5():
    fig, axs = plt.subplots(2, 3, figsize=(7.1, 4.5), layout="constrained")
    axs = axs.ravel()
    ax = axs[0]
    for s in cal:
        ax.plot(s["h"], s["D"], "-", color=CMAP(mu_norm(s["mu_ref"] / 1000)), lw=1)
    rk = [stats.spearmanr([s["mu_ref"] for s in cal if s["h"].max() >= hq],
                          [np.interp(hq, np.sort(s["h"]), s["D"][np.argsort(s["h"])]) for s in cal if s["h"].max() >= hq])[0]
          for hq in (0.0, 0.1, 0.2)]
    ax.text(0.97, 0.03, f"drag ranks viscosity at every height:\nSpearman ρ ≥ {min(rk):.3f} (h = 0–0.2 mm)", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=6)
    ax.set_yscale("log")
    ax.set_ylim(0.25, 250)
    ax.set_xlabel("Height above endpoint h (mm)")
    ax.set_ylabel(r"Drag D = T/$\Omega$ (% rpm$^{-1}$)")
    sm = mpl.cm.ScalarMappable(norm=mu_norm, cmap=CMAP)
    cb = fig.colorbar(sm, ax=ax, pad=0.02, fraction=0.05)
    cb.set_label(r"$\mu_{ref}$ (Pa s)", fontsize=8)
    letter(ax, "A")

    ax = axs[1]
    ax.loglog(c["mu"], c["A"], "o", ms=4, color=BLUE)
    m = np.geomspace(0.8, 160, 50)
    ax.plot(m, np.exp(c["lnk"]) * m ** c["p"], "k-")
    ax.text(0.05, 0.95, rf"A = k$\mu^{{p}}$" + "\n" + rf"p = {c['p']:.3f} $\pm$ {c['se_p']:.3f}" + "\n"
            + rf"$R^2$ = {stats.pearsonr(np.log(c['mu']), np.log(c['A']))[0] ** 2:.4f}" + "\nlinear in μ (p = 1)",
            transform=ax.transAxes, va="top", fontsize=7)
    ax.set_xlabel(r"$\mu_{ref}$ (Pa s)")
    ax.set_ylabel("A (% rpm$^{-1}$ mm)")
    letter(ax, "B")

    def parity(ax, ref, pred, col, lab, band=10):
        lim = np.array([0.6, 200])
        ax.fill_between(lim, lim * (1 - band / 100), lim * (1 + band / 100), color=GREY, alpha=0.2, lw=0)
        ax.plot(lim, lim, "k--", lw=0.8)
        ax.loglog(ref, pred, "o", ms=3.5, color=col, label=lab, alpha=0.85)
        ax.set_xlim(lim)
        ax.set_ylim(lim)
        ax.set_xlabel(r"$\mu_{ref}$ (Pa s)")
        ax.set_ylabel(r"$\mu_{pred}$ (Pa s)")

    ax = axs[2]
    e = (loo.mu_loo_Pas / loo.mu_ref_Pas - 1) * 100
    parity(ax, loo.mu_ref_Pas, loo.mu_loo_Pas, BLUE, None)
    out = np.abs(e) > 10
    ax.plot(loo.mu_ref_Pas[out], loo.mu_loo_Pas[out], "o", ms=6, mfc="none", mec=RED, mew=0.8)
    ax.text(0.05, 0.95, f"leave-one-oil-out\nMAE {np.mean(np.abs(e)):.1f}%\n{int((~out).sum())} of {len(e)} within ±10%",
            transform=ax.transAxes, va="top", fontsize=7)
    ax.text(0.95, 0.05, f"circled: outside ±10%\n({e[out].min():+.0f}% to {e[out].max():+.0f}%)", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=6, color=RED)
    letter(ax, "C")

    ax = axs[3]
    ea = (auto.mu_prod_loo_Pas / auto.mu_ref_Pas - 1) * 100
    ee = (auto.mu_endpoint_Pas / auto.mu_ref_Pas - 1) * 100
    ax.axhspan(-10, 10, color=GREY, alpha=0.2, lw=0)
    ax.axhline(0, color="k", lw=0.6)
    for err, col, lab in ((ea, GREY, "amplitude"), (ee, RED, "endpoint")):
        ax.semilogx(auto.mu_ref_Pas, err, "o", ms=3.2, color=col, alpha=0.85,
                    label=f"{lab}: bias {err.mean():+.0f}%, MAE {np.mean(np.abs(err)):.0f}%")
        ax.axhline(err.mean(), color=col, lw=1, ls="--")
    ax.set_xlabel(r"$\mu_{ref}$ (Pa s)")
    ax.set_ylabel("Prediction error (%)")
    ax.set_ylim(-75, 50)
    ax.legend(loc="lower left", fontsize=6, handletextpad=0.2, borderaxespad=0.3)
    letter(ax, "D")

    ax = axs[4]
    ye = (auto.mu_curated_cal_Pas / auto.mu_ref_Pas - 1) * 100
    ax.plot(auto.rho_end, ye, "o", ms=3.5, color=BLUE)
    lr = stats.linregress(auto.rho_end, ye)
    xr = np.linspace(auto.rho_end.min(), auto.rho_end.max(), 10)
    ax.plot(xr, lr.intercept + lr.slope * xr, "k-", lw=0.9)
    ax.text(0.04, 0.96, f"error tracks where the descent\nstopped: r = {lr.rvalue:.2f}", transform=ax.transAxes, va="top", fontsize=6.5)
    rho_cal = [s["D"][np.argmin(s["h"])] * s["rpm"] * rr.C_TAU / (s["mu_ref"] / 1000 * rr.gamma_nominal(s["rpm"])) for s in cal]
    ax.axvspan(min(rho_cal), max(rho_cal), color=GRN, alpha=0.15, lw=0)
    ax.text(np.mean(rho_cal), 0.04, "curated\nendpoints", transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=6, color=GRN)
    ax.axhline(0, color="k", lw=0.6)
    ax.set_xlabel(r"Endpoint stress / ideal cone-plate stress")
    ax.set_ylabel("Amplitude-route error (%)")
    letter(ax, "E")

    ax = axs[5]
    # (name, operator h, unattended h, operator range h); bar length = elapsed time for 18 samples
    rows = [("AutoVisco", 0.33, 5.37, None), ("Conventional\nsingle-gap", 7.5, 0.0, (6, 9)), ("Manual\nmulti-height", 27.0, 0.0, None)]
    y = np.arange(len(rows))[::-1].astype(float)
    for yi, (name, op, un, rng) in zip(y, rows):
        ax.barh(yi, op, 0.55, color=RED, zorder=3)  # on top of the blue edge so the 20 min sliver shows
        if un:
            ax.barh(yi, un, 0.55, left=op, color=mpl.colors.to_rgba(BLUE, 0.35), edgecolor=BLUE, lw=0.6)
        if rng:
            ax.errorbar(op, yi, xerr=[[op - rng[0]], [rng[1] - op]], color="k", lw=0.8, capsize=2)
        per = op * 60 / 18
        lab = f"{per:.0f} min" if per >= 2 else f"{per:.1f} min"
        tot = f"{rng[0]:g}–{rng[1]:g} h" if rng else f"{op + un:.2g} h"
        inside = op + un > 20  # long bar: label inside so it stays within the frame
        ax.text(op + un - 0.8 if inside else (rng[1] if rng else op + un) + 0.8, yi, f"{tot} elapsed\noperator {lab}/sample",
                va="center", ha="right" if inside else "left", fontsize=6, color="w" if inside else "k",
                fontweight="bold" if name == "AutoVisco" else "normal", linespacing=1.2, zorder=4)
        if name == "AutoVisco":
            ax.annotate("20 min", xy=(op / 2, yi + 0.27), xytext=(op / 2 + 0.3, yi + 0.55), fontsize=5.8, color=RED,
                        arrowprops=dict(arrowstyle="-", lw=0.6, color=RED))
    ax.set_yticks(y, [r[0] for r in rows], fontsize=7)
    ax.set_xlim(0, 30)
    ax.set_xticks([0, 10, 20, 30])
    ax.set_ylim(-0.6, 3.0)
    ax.set_xlabel("Time for 18 samples (h)")
    ax.legend(handles=[mpl.patches.Patch(color=RED, label="operator (hands-on)"),
                       mpl.patches.Patch(facecolor=mpl.colors.to_rgba(BLUE, 0.35), edgecolor=BLUE, label="instrument alone")],
              loc="upper right", fontsize=6, borderaxespad=0.2)
    letter(ax, "F")
    save(fig, "Figure_5")


# ------------------------------------------------------------------ Figure 6: non-Newtonian materials
def figure6():
    fig, axs = plt.subplots(2, 3, figsize=(7.1, 4.5), layout="constrained")
    axs = axs.ravel()
    d = nn[(nn.n_speeds >= 3) & nn.n_fixed_height.notna() & nn.n_endpoint.notna()]
    ax = axs[0]
    for fam, g in d.groupby("family"):
        ax.errorbar(g.n_fixed_height, g.n_endpoint, xerr=g.ci95_n_fixed_height, yerr=g.ci95_n_endpoint,
                    fmt="o", ms=3.5, color=FAM[fam], elinewidth=0.6, capsize=0, label=fam)
    ax.plot([0, 1.1], [0, 1.1], "k--", lw=0.8)
    ax.fill_between([0, 1.1], [-0.04, 1.06], [0.04, 1.14], color=GREY, alpha=0.25, lw=0)
    off = (d.n_endpoint - d.n_fixed_height).abs() > 0.04
    ax.plot(d.n_fixed_height[off], d.n_endpoint[off], "o", ms=7, mfc="none", mec="k", mew=0.6)
    ax.text(0.97, 0.03, f"{int((~off).sum())} of {len(d)} within ±0.04\n(circled: outside)",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=6)
    ax.set_xlim(0, 1.05)
    ax.set_ylim(0, 1.05)
    ax.set_xlabel("n, fixed height (Eq. 14)")
    ax.set_ylabel("n, endpoint stress (Eq. 12)")
    ax.legend(loc="upper left", fontsize=6, handletextpad=0.2, borderaxespad=0.2)
    letter(ax, "A")

    ax = axs[1]
    reps = [("PEO", "5%300K_577", "PEO-300K 5%"), ("PEO", "10%300K_7158", "PEO-300K 10%"), ("Sepineo", "1%sep_2148", "Sepineo 1%"),
            ("Sepineo", "2%sep_50110", "Sepineo 2%"), ("Solagum", "1%sola_522", "Solagum 1%"), ("Solagum", "3%sola_130700", "Solagum 3%"),
            ("Carbopol", "980carb0.35%_100800", "Carbopol 0.35%"), ("SYY", "SYY", "SYY")]
    hb, sl = [], []
    for fam, lab, name in reps:
        g = flow[(flow.family == fam) & (flow.label == lab)]
        run = g.groupby("run").size().idxmax()
        g = g[g.run == run].sort_values("gdot")
        res = stats.linregress(np.log(g.gdot), np.log(g.tau_Pa))
        sl.append(res.slope)
        ax.loglog(g.gdot, g.tau_Pa, "o", ms=3, color=FAM[fam], mec=FAM[fam], mfc="white" if "1%" in name or "5%" in name else FAM[fam])
        gg = np.geomspace(g.gdot.min(), g.gdot.max(), 20)
        ax.plot(gg, np.exp(res.intercept) * gg ** res.slope, "-", color=FAM[fam], lw=1)
        hb.append(plt.Line2D([], [], marker="o", ms=3, color=FAM[fam], mec=FAM[fam],
                             mfc="white" if "1%" in name or "5%" in name else FAM[fam], lw=1, label=name))
    ax.legend(handles=hb, loc="lower right", ncol=2, title=f"all slopes n = {min(sl):.2f}–{max(sl):.2f} < 1", title_fontsize=5.8, fontsize=5, handlelength=1.2, labelspacing=0.25, columnspacing=0.6,
              borderaxespad=0.2)
    ax.set_xlim(0.1, 1e3)
    ax.set_ylim(12, 260)  # colours as in A; open symbols = lower concentration (stated in caption)
    ax.set_xlabel(r"Shear rate $\dot{\gamma}$ (s$^{-1}$)")
    ax.set_ylabel(r"Shear stress $\tau$ (Pa)")
    letter(ax, "B")

    ax = axs[2]
    e = nn[(nn.n_speeds >= 3) & nn.S_median.notna() & nn.S_predicted.notna()]
    fl = e.status.astype(str).str.contains("gap-independent")
    for fam, g in e.groupby("family"):
        gf = fl[g.index]
        ax.plot(g.S_predicted[~gf], g.S_median[~gf], "o", ms=3.5, color=FAM[fam])
        ax.plot(g.S_predicted[gf], g.S_median[gf], "o", ms=3.5, mfc="white", mec=FAM[fam], mew=0.9)
    ax.annotate("flagged", xy=(1.12, 1.0), xytext=(1.3, 1.02), fontsize=6.3, color=RED, va="center",
                arrowprops=dict(arrowstyle="-", lw=0.6, color=RED))
    lim = [0.95, 1.55]
    ax.plot(lim, lim, "k--", lw=0.8)
    ax.fill_between(lim, [v * 0.95 for v in lim], lim, color=GREY, alpha=0.2, lw=0)
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_xlabel("S predicted (Eq. 13)")
    ax.set_ylabel("S measured")
    letter(ax, "C")

    ax = axs[3]
    r = nn[nn.eta_ratio_to_ref.notna() & nn.ref_in_window.astype(str).eq("True")]
    fams = [f for f in FAM if f in set(r.family)]
    for i, fam in enumerate(fams):
        g = r[r.family == fam]
        ax.plot(np.full(len(g), i) + np.linspace(-0.15, 0.15, len(g)), g.eta_ratio_to_ref, "o", ms=4, color=FAM[fam])
    ax.axhline(1, color="k", lw=0.8)
    ax.axhspan(0.7, 1.3, color=GREY, alpha=0.2, lw=0)
    md = np.median(r.eta_ratio_to_ref)
    ax.axhline(md, color=RED, lw=0.9, ls="--")
    ax.text(0.97, 0.97, f"median {md:.2f}\n{int((np.abs(r.eta_ratio_to_ref - 1) <= 0.3).sum())}/{len(r)} within ±30%",
            transform=ax.transAxes, ha="right", va="top", fontsize=6.3, color=RED)
    ax.set_yscale("log")
    ax.set_ylim(0.5, 2.5)
    ax.set_yticks([0.5, 0.7, 1, 1.4, 2], ["0.5", "0.7", "1", "1.4", "2"])
    ax.set_xticks(range(len(fams)), fams, rotation=30, fontsize=7)
    ax.minorticks_off()
    ax.set_ylabel(r"$\eta$ / $\eta_{ref}$ at reference rate")
    letter(ax, "D")

    peg = pd.read_csv(Path(sys.argv[0]).resolve().parent / "outputs" / "peg_campaign.csv")
    ax = axs[4]
    sc = ax.scatter(peg.Mw_blend_kg_mol, peg.n, c=peg.total_polymer_wt_pct, cmap=CMAP, s=14, edgecolors="k", linewidths=0.3)
    ax.set_xscale("log")
    ax.axhline(1, color="k", lw=0.6, ls="--")
    lb = np.log10(peg.Mw_blend_kg_mol)
    bins = np.linspace(lb.min(), lb.max() + 1e-9, 7)
    k = np.digitize(lb, bins)
    bm = [(10 ** lb[k == q].median(), peg.n[k == q].median()) for q in np.unique(k) if (k == q).sum() >= 3]
    ax.plot(*zip(*bm), "k-", lw=1.4, zorder=3, label="binned median")
    hi = peg.n[peg.Mw_blend_kg_mol >= 100]
    ax.axvline(100, color="0.4", lw=0.6, ls=":")
    ax.text(0.97, 0.97, f"M$_w$ ≥ 100 kg mol$^{{-1}}$:\nmedian n = {hi.median():.2f}", transform=ax.transAxes, ha="right",
            fontsize=6, va="top")
    ax.set_ylim(0.5, 1.1)
    ax.legend(loc="lower left", fontsize=6)
    ax.set_xlabel(r"Weight-average $M_{w}$ of blend (kg mol$^{-1}$)")
    ax.set_ylabel("Flow index n")
    cb = fig.colorbar(sc, ax=ax, pad=0.02, fraction=0.05)
    cb.set_label("Polymer (wt%)", fontsize=8)
    letter(ax, "E")

    ax = axs[5]
    for mw, col in ((600, RED), (100, BLUE)):
        g = peg[(peg.n_components == 1) & (peg.mw_kg_mol == mw)].sort_values("conc_wt_pct")
        res = stats.linregress(np.log(g.conc_wt_pct), np.log(g.K_Pa_sn))
        ax.loglog(g.conc_wt_pct, g.K_Pa_sn, "o", ms=4, color=col, label=f"{mw}K: slope {res.slope:.1f} ± {res.stderr:.1f}")
        if mw == 600:  # zero-shear expectation for entangled solutions, anchored at the 600K centroid
            x0_, y0_ = np.exp(np.mean(np.log(g.conc_wt_pct))), np.exp(np.mean(np.log(g.K_Pa_sn)))
            cw = np.array([x0_ / 1.6, x0_ * 1.6])
            ax.fill_between(cw, y0_ * (cw / x0_) ** 3.9, y0_ * (cw / x0_) ** 4.7, color="0.6", alpha=0.3, lw=0,
                            label="expected 3.9–4.7 (zero shear)")
        cc = np.geomspace(g.conc_wt_pct.min(), g.conc_wt_pct.max(), 20)
        ax.plot(cc, np.exp(res.intercept) * cc ** res.slope, "-", color=col, lw=0.8)
    ax.set_xlabel("Concentration (wt%)")
    ax.set_ylabel(r"K (Pa s$^{n}$)")
    ax.set_ylim(0.05, 3e4)
    ax.legend(loc="upper left", fontsize=6, title="PEO", title_fontsize=6.5)
    letter(ax, "F")
    save(fig, "Figure_6")



# ------------------------------------------------------------------ Figure 7A: repeat-unit structures
def draw_structures(ax, nrange):
    """Skeletal repeat units of the tested materials, simple to complex; backbones share y = 0, 1 unit = 1 bond."""
    from matplotlib.patches import Circle, FancyArrowPatch, RegularPolygon
    ax.set_aspect("equal")
    ax.axis("off")
    c, LW, FS = np.sqrt(3) / 2, 0.8, 6.5
    box = dict(boxstyle="square,pad=0.06", fc="w", ec="none")

    def bond(p, q, dbl=0, col="k"):
        ax.plot([p[0], q[0]], [p[1], q[1]], color=col, lw=LW, solid_capstyle="round", zorder=2)
        if dbl:  # second line of a double bond, offset to side dbl and shortened at the carbon end
            d = np.subtract(q, p); nv = np.array([-d[1], d[0]]) / np.hypot(*d) * 0.2 * dbl
            a, b = np.add(p, nv + 0.15 * d), np.add(q, nv)
            ax.plot([a[0], b[0]], [a[1], b[1]], color=col, lw=LW, zorder=2)

    def atom(p, s, ha="center", fs=FS):
        ax.text(p[0] - (0.28 if ha == "left" else 0), p[1], s, ha=ha, va="center", fontsize=fs, zorder=3, bbox=box)

    def bracket(x, y, side, sub="n", h=1.5):
        w = 0.22 * side
        ax.plot([x + w, x, x, x + w], [y - h / 2, y - h / 2, y + h / 2, y + h / 2], color="k", lw=LW, zorder=4)
        if sub:
            ax.text(x + 0.1, y - h / 2, sub, fontsize=FS - 0.5, style="italic", va="top", ha="left")

    def chain(x0, pts, col="k"):
        for p, q in zip(pts[:-1], pts[1:]):
            bond((x0 + p[0], p[1]), (x0 + q[0], q[1]), col=col)

    def pdms(x0):
        P = {k: (x0 + x, y) for k, (x, y) in dict(a=(0, 0), si=(1, 0), o=(2, 0), b=(3, 0), m1=(1, 1), m2=(1, -1)).items()}
        for i, j in (("a", "si"), ("si", "o"), ("o", "b"), ("si", "m1"), ("si", "m2")):
            bond(P[i], P[j])
        atom(P["si"], "Si"), atom(P["o"], "O"), atom(P["m1"], "CH$_3$"), atom(P["m2"], "CH$_3$")
        bracket(x0 + 0.5, 0, 1, None, 1.3), bracket(x0 + 2.5, 0, -1, "n", 1.3)

    def peo(x0):
        pts = [(0, 0), (c, 0.5), (2 * c, 0), (3 * c, 0.5), (4 * c, 0)]
        chain(x0, pts)
        atom((x0 + 3 * c, 0.5), "O")
        bracket(x0 + c / 2, 0.25, 1, None), bracket(x0 + 3.5 * c, 0.25, -1)

    def sepineo(x0):
        X = lambda x, y: (x0 + x, y)
        B = [X(0, 0), X(c, 0.5), X(2 * c, 0), X(3 * c, 0.5), X(4 * c, 0), X(5 * c, 0.5)]
        for p, q in zip(B[:-1], B[1:]):
            bond(p, q)
        ca, oa, na = X(c, 1.5), X(0, 2), X(2 * c, 2)  # acrylamide
        bond(B[1], ca), bond(ca, oa, 1), bond(ca, na)
        atom(oa, "O"), atom(na, "NH$_2$", "left")
        cb, ob, nb, cq = X(4 * c, -1), X(3 * c, -1.5), X(5 * c, -1.5), X(5 * c, -2.5)  # AMPS-Na
        m1, m2, ch, so = X(4 * c, -3), X(6 * c, -2), X(6 * c, -3), X(7 * c, -2.5)
        bond(B[4], cb), bond(cb, ob, -1), bond(cb, nb), bond(nb, cq), bond(cq, m1), bond(cq, m2), bond(cq, ch), bond(ch, so)
        atom(ob, "O"), atom(nb, "NH"), atom(so, "SO$_3^-$Na$^+$", "left")
        bracket(x0 + c / 2, 0.25, 1, None), bracket(x0 + 2.5 * c - 0.1, 0.25, -1, "x")
        bracket(x0 + 2.5 * c + 0.1, 0.25, 1, None), bracket(x0 + 4.5 * c, 0.25, -1, "y")

    def xanthan(x0):
        r = 0.7

        def ring(cx, cy, name):
            ax.add_patch(RegularPolygon((x0 + cx, cy), 6, radius=r, orientation=np.pi / 6, fill=False, ec="k", lw=LW, zorder=2))
            ax.text(x0 + cx, cy, name, ha="center", va="center", fontsize=5, color="0.3")

        def link(p, q):
            p, q = np.add(p, (x0, 0)), np.add(q, (x0, 0))
            d = q - p; o = (p + q) / 2 + np.array([-d[1], d[0]]) / np.hypot(*d) * 0.3
            bond(p, o), bond(o, q), atom(o, "O", fs=FS - 1)

        for cx, cy, nm in ((0, 0, "Glc"), (2.6, 0, "Glc"), (2.6, -2.3, "Man"), (4.9, -2.3, "GlcA"), (4.9, -4.6, "Man")):
            ring(cx, cy, nm)
        link((r, 0), (2.6 - r, 0))
        link((2.6 - r / 2, -r * c), (2.6 - r / 2, -2.3 + r * c))
        link((2.6 + r, -2.3), (4.9 - r, -2.3))
        link((4.9 - r / 2, -2.3 - r * c), (4.9 - r / 2, -4.6 + r * c))
        bond((x0 - r, 0), (x0 - r - 0.75, 0.4))
        o = (x0 + 2.6 + r + 0.6, 0.35)
        bond((x0 + 2.6 + r, 0), o), bond(o, (x0 + 2.6 + r + 1.35, 0)), atom(o, "O", fs=FS - 1)
        bond((x0 + 4.9 + r / 2, -2.3 - r * c), (x0 + 4.9 + r / 2 + 0.6, -3.2))
        atom((x0 + 4.9 + r / 2 + 0.6, -3.2), "COO$^-$", "left", fs=FS - 1)
        bracket(x0 - r - 0.4, 0.2, 1, None), bracket(x0 + 2.6 + r + 1.0, 0.2, -1)

    def carbopol(x0):
        X = lambda x, y: (x0 + x, y)
        B = [X(0, 0), X(c, 0.5), X(2 * c, 0), X(3 * c, 0.5)]
        for p, q in zip(B[:-1], B[1:]):
            bond(p, q)
        cc, o, oh = X(2 * c, -1), X(c, -1.5), X(3 * c, -1.5)
        bond(B[2], cc), bond(cc, o, -1), bond(cc, oh)
        atom(o, "O"), atom(oh, "OH", "left")
        bracket(x0 + c / 2, 0.25, 1, None), bracket(x0 + 2.5 * c, 0.25, -1)
        for y in (-3.0, -4.7):  # schematic network: two chains joined by crosslinks
            chain(x0, [(-0.2 + k * 0.5, y + 0.25 * (k % 2)) for k in range(8)], col="0.45")
        for xx in (0.8, 2.3):
            ax.plot([x0 + xx] * 2, [-2.85, -4.6], color=RED, lw=1.0, zorder=2)
            ax.plot([x0 + xx] * 2, [-2.85, -4.6], "o", ms=2, color=RED, mew=0)
        ax.text(x0 + 1.55, -3.75, "crosslinks", fontsize=5.5, color=RED, ha="center", va="center", bbox=box, zorder=3)

    def tim(x0):
        rng = np.random.default_rng(3)
        xx = np.linspace(0, 5, 60)
        for y0 in (-0.6, -2.2, -3.8):
            ax.plot(x0 + xx, y0 + 0.25 * np.sin(2.4 * xx + y0), color="0.45", lw=0.7, zorder=1)
        placed = []
        while len(placed) < 14:
            rr_, px, py = rng.uniform(0.25, 0.75), rng.uniform(0.4, 4.6), rng.uniform(-4.6, 0.2)
            if all(np.hypot(px - a, py - b) > rr_ + q + 0.08 for a, b, q in placed):
                placed.append((px, py, rr_))
                ax.add_patch(Circle((x0 + px, py), rr_, fc="#D9CBB0" if rr_ > 0.45 else "#B9C3CF", ec="0.25", lw=0.5, zorder=2))

    cols = [("Silicone oil", "PDMS", "linear\nchain", "0.4", pdms, 3.0, 0.0),
            ("PEO", "2–600 kg mol$^{-1}$", "linear,\nentangled", FAM["PEO"], peo, 4 * c, 0.0),
            ("Sepineo P 600", "AM–AMPS-Na copolymer", "polyelectrolyte\ncopolymer", FAM["Sepineo"], sepineo, 8.4, 0.0),
            ("Solagum SF 306", "xanthan + acacia gum", "branched\npolysaccharide", FAM["Solagum"], xanthan, 7.2, 1.45),
            ("Carbopol 980", "crosslinked PAA", "crosslinked\nmicrogel", FAM["Carbopol"], carbopol, 3.6, 0.2),
            ("Thermal pastes", "SYY, B-41, HY-500", "particle-filled\npaste", FAM["SYY"], tim, 5.0, 0.0)]
    gap, x = 2.2, 0.0
    for name, chem, kind, col, fn, w, off in cols:
        fn(x + off)
        xm = x + w / 2
        ax.text(xm, 3.25, name, ha="center", va="bottom", fontsize=7.5, fontweight="bold", color=col)
        ax.text(xm, 3.15, chem, ha="center", va="top", fontsize=6, color="0.3")
        ax.text(xm, -5.3, kind, ha="center", va="top", fontsize=6.5, color="0.2", linespacing=1.1)
        ax.text(xm, -7.5, nrange[name], ha="center", va="top", fontsize=6.5, color=col)
        x += w + gap
    x -= gap
    ax.add_patch(FancyArrowPatch((0, 4.9), (x, 4.9), arrowstyle="-|>,head_length=4,head_width=2", color="0.4", lw=0.8))
    ax.text(x / 2, 5.05, "increasing structural complexity", ha="center", va="bottom", fontsize=6.5, color="0.3")
    ax.set_xlim(-1.2, x + 0.3)
    ax.set_ylim(-9.3, 5.9)
    ax.text(x + 0.3, -9.3, "* apparent value; torque gap-independent (slip or yield flagged)", ha="right", va="bottom", fontsize=5.5, color="0.35")


# ------------------------------------------------------------------ Figure 7: flow map and benchmark
def figure7():
    fig = plt.figure(figsize=(7.1, 5.6), layout="constrained")
    top, bot = fig.subfigures(2, 1, height_ratios=[2.35, 3.0])  # own subfigure: panel C's side columns must not narrow A
    axS = top.subplots()
    axA, axB = bot.subplots(1, 2, gridspec_kw=dict(width_ratios=[1, 1.45]))
    ax = axA
    gw = np.geomspace(0.1, 1e3, 50)
    lo_t, hi_t = rr.C_TAU * 10 / 1.04, rr.C_TAU * 100 / 1.04  # 10-100% of full-scale torque, Eq. 12
    ax.fill_between(gw, lo_t / gw, hi_t / gw, color="#EEF3FC", lw=0, zorder=0)
    ax.axvline(rr.gamma_nominal(0.1), color="0.5", lw=0.6, ls=":", zorder=0)
    ax.text(rr.gamma_nominal(0.1) * 1.1, 0.4, "0.1 rpm\nspeed floor", fontsize=5.5, color="0.4", va="bottom")
    ax.text(2.2, 2.6, "torque window\n(10–100% full scale)", fontsize=5.8, color="#5A7BB5", rotation=-33,
            rotation_mode="anchor", ha="left", va="bottom")
    ax.loglog(rr.gamma_nominal(auto.rpm), auto.mu_endpoint_Pas, "s", ms=3, color=GREY, mec="0.35", alpha=0.7, zorder=1)
    flagged = nn.status.astype(str).str.contains("gap-independent")
    flagged = set(zip(nn.label[flagged], nn.run[flagged]))
    for (fam, lab, run), g in flow.groupby(["family", "label", "run"]):
        g = g.sort_values("gdot")
        ls = (0, (3, 1.5)) if (lab, run) in flagged else "-"
        ax.plot(g.gdot, g.eta_Pas, ls=ls, color=FAM[fam], lw=1.1, zorder=2)
        ax.plot(g.gdot, g.eta_Pas, "o", ms=2.6, color=FAM[fam], mew=0.3, zorder=3)
    d = nn[(nn.n_speeds >= 3) & nn.n_fixed_height.notna()]
    handles = [plt.Line2D([], [], marker="s", ls="none", ms=3.5, color=GREY, mec="0.35", label="Silicone (n = 1)")]
    for fam in [f for f in FAM if f in set(flow.family)]:
        nf = d.n_fixed_height[d.family == fam]
        rng = f"{nf.min():.2f}" if np.isclose(nf.min(), nf.max(), atol=0.005) else f"{nf.min():.2f}–{nf.max():.2f}"
        handles.append(plt.Line2D([], [], marker="o", ms=3.5, color=FAM[fam], lw=1.1, label=f"{fam} (n = {rng})"))
    handles.append(plt.Line2D([], [], color="0.3", ls=(0, (3, 1.5)), lw=1.1, label="flagged: slip / yield"))
    nr = {"Silicone oil": "n = 1", "Thermal pastes": "n = 0.16–0.46*"}
    for fam, key in (("PEO", "PEO"), ("Sepineo", "Sepineo P 600"), ("Solagum", "Solagum SF 306"), ("Carbopol", "Carbopol 980")):
        nf = d.n_fixed_height[d.family == fam]
        nr[key] = f"n = {nf.min():.2f}–{nf.max():.2f}" + ("*" if fam == "Carbopol" else "")
    draw_structures(axS, nr)
    letter(axS, "A")
    ax.legend(handles=handles, loc="upper right", fontsize=5.8, handlelength=1.6, borderaxespad=0.3, labelspacing=0.25)
    ax.set_xlim(0.1, 1e3)
    ax.set_ylim(0.3, 2e4)
    ax.set_xlabel(r"Shear rate $\dot{\gamma}$ (s$^{-1}$)")
    ax.set_ylabel(r"Apparent viscosity $\eta$ (Pa s)")
    letter(ax, "B")

    ax = axB
    methods = [("Liquid-handling dispense-rate proxy [35]", 1.5, 12, "single μ (Newtonian)", "6.5%"),
               ("Liquid handling + non-Newtonian extension [36]", 0.02, 20, "single apparent μ", "≈8%"),
               ("Inverted-vial video + ML [38]", 0.01, 1000, "single μ", "15–25%"),
               ("This work", 1, 125, "n, K over window + flag", "10%†")]
    ax.axvspan(1, 100, color="#EEF3FC", lw=0, zorder=0)
    ax.text(10, len(methods) - 0.45, "high-viscosity regime", ha="center", va="bottom", fontsize=6.5, color="#5A7BB5")
    for i, (name, lo, hi, out, err) in enumerate(reversed(methods)):
        ours = name == "This work"
        col = BLUE if ours else GREY
        ax.plot([lo, hi], [i, i], "-", color=col, lw=7 if ours else 5, solid_capstyle="round", zorder=2)
        ax.text(lo, i + 0.2, name, fontsize=7, va="bottom", fontweight="bold" if ours else "normal")
        kw = dict(fontsize=7, va="center", transform=ax.get_yaxis_transform(), clip_on=False,
                  color=BLUE if ours else "0.25", fontweight="bold" if ours else "normal")
        ax.text(1.04, i, out, **kw)
        ax.text(1.62, i, err, ha="right", **kw)
    hk = dict(fontsize=7, fontweight="bold", va="center", transform=ax.get_yaxis_transform(), clip_on=False)
    ax.text(1.04, len(methods) - 0.35, "Output", **hk)
    ax.text(1.62, len(methods) - 0.35, "Error", ha="right", **hk)
    ax.text(0, -0.21, "† mean absolute error, leave-one-oil-out, unattended descents (1–125 Pa s)",
            transform=ax.transAxes, fontsize=6, color="0.35", va="top")
    ax.set_xscale("log")
    ax.set_xlim(3e-3, 3e3)
    ax.set_ylim(-0.6, len(methods) - 0.1)
    ax.set_yticks([])
    ax.minorticks_off()
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    ax.set_xlabel("Viscosity range (Pa s)")
    letter(ax, "C")
    save(fig, "Figure_7")


# ------------------------------------------------------------------ Fig. S8: fit diagnostics
def figure_s8():
    fig, axs = plt.subplots(1, 4, figsize=(7.1, 1.9), layout="constrained")
    res, hs = [], []
    for s in cal:
        f = rr.fit_reg(s["h"], s["D"], c["hc"])
        r = s["D"] - rr.reg_hyperbola(s["h"], f["A"], f["B"], c["hc"])
        res += list(r / s["D"] * 100)
        hs += list(s["h"])
    ax = axs[0]
    ax.plot(hs, res, "o", ms=1.8, color=BLUE, alpha=0.35)
    hb_ = np.linspace(0, max(hs), 11)
    kb = np.digitize(hs, hb_)
    rm = [(np.median(np.array(hs)[kb == q]), np.median(np.array(res)[kb == q])) for q in np.unique(kb) if (kb == q).sum() >= 5]
    ax.plot(*zip(*rm), "k-", lw=1.2, label="binned median")
    ax.axhline(0, color="k", lw=0.6)
    ax.legend(loc="upper right", fontsize=6)
    ax.set_xlabel("h (mm)")
    ax.set_ylabel("Residual (% of D)")
    letter(ax, "A")
    ax = axs[1]
    (osm, osr), (sl, ic, _) = stats.probplot(res)
    ax.plot(osm, osr, "o", ms=1.8, color=BLUE)
    ax.plot(osm, sl * osm + ic, "k-", lw=0.8)
    ax.set_xlabel("Normal quantile")
    ax.set_ylabel("Residual (%)")
    letter(ax, "B")
    ax = axs[2]
    out = []
    for m in range(0, 7):
        hcs = [rr.fit_reg(s["h"][s["h"] >= np.sort(s["h"])[m]], s["D"][s["h"] >= np.sort(s["h"])[m]])["hc"] for s in cal]
        out.append(np.percentile(hcs, [25, 50, 75]))
    out = np.array(out)
    ax.fill_between(range(7), out[:, 0], out[:, 2], color=BLUE, alpha=0.25, lw=0)
    ax.plot(range(7), out[:, 1], "o-", ms=3, color=BLUE)
    ax.set_xticks(range(7))
    ax.set_xlabel("Points removed near contact, m")
    ax.set_ylabel(r"Free-fit $h_{c}$ (mm)")
    letter(ax, "C")
    ax = axs[3]
    rng = np.random.default_rng(0)
    s = cal[int(np.argmin(np.abs(c["mu"] - 45)))]
    boot = []
    f0 = rr.fit_reg(s["h"], s["D"])
    resid = s["D"] - rr.reg_hyperbola(s["h"], f0["A"], f0["B"], f0["hc"])
    for _ in range(500):
        yb = rr.reg_hyperbola(s["h"], f0["A"], f0["B"], f0["hc"]) + rng.choice(resid, len(resid))
        try:
            boot.append(rr.fit_reg(s["h"], yb)["hc"])
        except RuntimeError:
            pass
    ax.hist(boot, bins=30, color=BLUE, alpha=0.8)
    ax.axvline(c["hc"], color=RED, ls="--", label=r"production $h_{c}^{\star}$")
    for q in np.percentile(boot, [2.5, 97.5]):
        ax.axvline(q, color="k", lw=0.7, ls=":")
    ax.legend(loc="upper right", fontsize=6)
    ax.set_xlabel(r"Bootstrap $h_{c}$ (mm)")
    ax.set_ylabel("Count")
    letter(ax, "D")
    save(fig, "Figure_S8")
    pd.Series(dict(m_hc=list(out[:, 1]), boot_median=float(np.median(boot)),
                   boot_ci=list(np.percentile(boot, [2.5, 97.5])))).to_json(RES / "s8_numbers.json")


# ------------------------------------------------------------------ Fig. S5: inference pipeline (schematic)
def figure_s5():
    from matplotlib.patches import FancyBboxPatch
    fig, ax = plt.subplots(figsize=(7.1, 3.0))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 4.15)
    ax.axis("off")
    boxes = {
        "acq": (0.1, 3.7, "1. Descent record", "h, T(%), \u03a9 at 0.02 mm steps;\ncontact detection stops the\ndescent; endpoint h = 0", BLUE),
        "drag": (2.6, 3.7, "2. Drag profile", "D = T/\u03a9 (Eq. 8) per speed;\nfit Eq. 9 with h$_{c}^{\u22c6}$ fixed;\nsteepness S = D(0)/D(0.2 mm)", GRN),
        "check": (5.1, 3.7, "3. Gap test (Eq. 13)", "compare S with S(n) predicted;\nS far below prediction:\nflag slip / yield", ORA),
        "newt": (7.6, 3.7, "4a. Newtonian", "one or more speeds, n \u2248 1:\namplitude route (Eq. 10) or\nendpoint route (Eqs. 11-12)", PUR),
        "n": (2.6, 1.5, "4b. Flow index n", "\u2265 3 speeds: fixed-height\nspeed scaling (Eq. 14),\nindependent of gap zero", RED),
        "K": (5.1, 1.5, "5. Consistency K", "endpoint stress (Eq. 12) at\nnominal shear rate (Eq. 11);\nK = \u03c4/\u03b3\u0307$^{n}$ over the window", CYA),
        "out": (7.6, 1.5, "6. Report", "n, K, measured \u03b3\u0307 window,\nS and status flag; no\nextrapolation outside window", GREY),
    }
    for k, (x, y, t, body, col) in boxes.items():
        ax.add_patch(FancyBboxPatch((x, y - 1.0), 2.3, 1.35, boxstyle="round,pad=0.05", fc=mpl.colors.to_rgba(col, 0.12), ec=col, lw=1))
        ax.text(x + 1.15, y + 0.12, t, ha="center", va="center", fontsize=8, color=col)
        ax.text(x + 1.15, y - 0.45, body, ha="center", va="center", fontsize=6.5, linespacing=1.3)
    arrows = [((2.45, 3.1), (2.6, 3.1)), ((4.95, 3.1), (5.1, 3.1)), ((7.45, 3.1), (7.6, 3.1)), ((6.25, 2.65), (3.75, 1.9)),
              ((4.95, 1.15), (5.1, 1.15)), ((7.45, 1.15), (7.6, 1.15)), ((8.75, 2.65), (8.75, 1.9))]
    for a, b in arrows:
        ax.annotate("", xy=b, xytext=a, arrowprops=dict(arrowstyle="-|>", color="k", lw=0.8, shrinkA=0, shrinkB=0))
    ax.text(0.1, 0.15, "Calibrated once on silicone standards: h$_{c}^{\u22c6}$, k, p (Eq. 10), \u03c1 (Eq. 12); c$_{\u03c4}$ from geometry.",
            fontsize=6.5, va="center")
    save(fig, "Figure_S5")


def figure_s2():
    """Each calibration sweep divided by its own maximum drag, against the height above the endpoint."""
    fig, ax = plt.subplots(figsize=(3.5, 2.7), layout="constrained")
    sm = mpl.cm.ScalarMappable(norm=mu_norm, cmap=CMAP)
    at = []
    for s in cal:
        y = s["D"] / s["D"].max()
        ax.plot(s["h"], y, "-", lw=0.9, color=sm.to_rgba(s["mu_ref"] / 1000))
        if s["h"].max() >= 0.2:
            at.append(np.interp(0.2, s["h"], y))
    ax.text(0.97, 0.95, f"{len(cal)} oils, 1\u2013125 Pa s\nat h = 0.2 mm: {np.mean(at):.2f} \u00b1 {np.std(at, ddof=1):.2f} (SD)",
            transform=ax.transAxes, ha="right", va="top", fontsize=7)
    ax.set_xlabel("Height above endpoint h (mm)")
    ax.set_ylabel(r"$D / D_{max}$")
    fig.colorbar(sm, ax=ax, label=r"$\mu_{ref}$ (Pa s)")
    save(fig, "Figure_S2")


if __name__ == "__main__":
    figure2()
    figure3()
    figure4()
    figure5()
    figure6()
    figure7()
    figure_s8()
    figure_s5()
    figure_s2()
    print("figures written to", FIG)

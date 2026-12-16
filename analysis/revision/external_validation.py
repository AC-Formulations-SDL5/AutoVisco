"""External validation of AutoVisco PEO readings against a controlled-rate rotational rheometer (SI Section S14, Fig. S9).

Five PEO formulations from the campaign were measured on a TA Discovery HR-3 (40 mm 1 deg cone, 20 C, flow sweep
0.01-100 1/s; data/11_external_rheometer/hr3_flow_sweeps.csv). Each AutoVisco run is compared over its own measured window, set by the
10-100 % torque range (19.1-191 Pa) and the 0.1 rpm floor (0.2 1/s).

The correction has two numbers, a viscosity scale c and a flow-index offset d, pivoting at the window centre:
    n' = n + d,   eta'(g) = eta(g_c)/c * (g/g_c)**(n'-1).
It is scored by leave-one-sample-out: the runs of each formulation are corrected with c and d fitted on the other
four formulations only. Usage: python external_validation.py [campaign csv] [output dir] [figure dir]
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.argv += [None] * (4 - len(sys.argv))
CAMP = Path(sys.argv[1] or HERE / "outputs" / "peg_campaign.csv")
OUT = Path(sys.argv[2] or HERE / "outputs")
FIGDIR = sys.argv[3]
HR3 = pd.read_csv(HERE.parents[1] / "data" / "11_external_rheometer" / "hr3_flow_sweeps.csv", comment="#")
# submitted sample -> campaign batches made to the same recipe
BATCH = {"S1": ["B1-19"], "S2": ["B1-04", "B3-22", "B4-01", "B4-02"], "S3": ["B1-03"], "S4": ["B3-03"],
         "S5": ["B1-06", "B3-24"]}
TAU_LO, TAU_HI, GDOT_MIN = 19.1, 191.0, 0.2  # Pa, Pa, 1/s

lg = np.log(HR3.shear_rate_1_s.to_numpy())


def eta_ref(s, x):
    return np.exp(np.interp(np.log(x), lg, np.log(HR3[f"eta_{s}_Pas"].to_numpy())))


camp = pd.read_csv(CAMP)
rows = []
for s, batches in BATCH.items():
    for _, r in camp[camp.sample_id.isin(batches)].iterrows():
        K, n = r.K_Pa_sn, r.n
        x = np.geomspace(max(GDOT_MIN, (TAU_LO / K) ** (1 / n)), (TAU_HI / K) ** (1 / n), 30)
        n_ref, lnK_ref = np.polyfit(np.log(x), np.log(eta_ref(s, x) * x), 1)  # HR-3 power law over the same window
        gc = np.sqrt(x[0] * x[-1])
        rows.append(dict(formulation=s, batch=r.sample_id, trial=int(r.trial), test_date=r.test_date, gdot_lo=x[0],
                         gdot_hi=x[-1], gdot_c=gc, K=K, n=n, K_ref=np.exp(lnK_ref), n_ref=n_ref,
                         lr=np.log(K * gc ** (n - 1) / eta_ref(s, gc))))
D = pd.DataFrame(rows)
assert len(D) == 12 and D["formulation"].nunique() == 5


def fit(d):
    return float(np.exp(np.median(d.lr))), float(-np.median(d.n - d.n_ref))


def apply(d, c, dn):
    n2 = d.n + dn
    return d.K * d.gdot_c ** (d.n - n2) / c, n2  # K' so that eta'(g_c) = eta(g_c)/c


def worst_window_error(d, K, n):  # largest |eta/eta_ref - 1| anywhere in each run's window
    out = []
    for i, r in d.iterrows():
        x = np.geomspace(r.gdot_lo, r.gdot_hi, 30)
        out.append(np.max(np.abs(K[i] * x ** (n[i] - 1) / eta_ref(r.formulation, x) - 1)))
    return np.array(out)


D["K_cv"], D["n_cv"], D["c_cv"], D["dn_cv"] = np.nan, np.nan, np.nan, np.nan
for s in BATCH:
    c, dn = fit(D[D["formulation"] != s])
    m = D["formulation"] == s
    D.loc[m, "K_cv"], D.loc[m, "n_cv"] = apply(D[m], c, dn)
    D.loc[m, "c_cv"], D.loc[m, "dn_cv"] = c, dn
D["eta_err_raw"] = worst_window_error(D, D.K, D.n)
D["eta_err_cv"] = worst_window_error(D, D.K_cv, D.n_cv)
D["eta_ratio_raw"] = np.exp(D.lr)
D["eta_ratio_cv"] = D.eta_ratio_raw / D.c_cv  # the pivot leaves the centre ratio a pure scale


def summary(K, n, ratio, err):
    return {"median_eta_ratio_centre": float(np.median(ratio)),
            "runs_eta_centre_within_30pct": int(np.sum(np.abs(ratio - 1) <= 0.3)),
            "median_worst_eta_error_in_window": float(np.median(err)),
            "median_abs_dn": float(np.median(np.abs(n - D.n_ref))),
            "runs_dn_within_0.04": int(np.sum(np.abs(n - D.n_ref) <= 0.04)),
            "median_K_ratio": float(np.median(K / D.K_ref)),
            "runs_K_within_30pct": int(np.sum(np.abs(K / D.K_ref - 1) <= 0.3))}


c_all, dn_all = fit(D)
S = {"n_runs": len(D), "n_samples": 5,
     "correction_all_data": {"c": c_all, "dn": dn_all},
     "correction_loso_range": {"c": [float(D.c_cv.min()), float(D.c_cv.max())],
                               "dn": [float(D.dn_cv.min()), float(D.dn_cv.max())]},
     "raw": summary(D.K, D.n, D.eta_ratio_raw, D.eta_err_raw),
     "corrected_loso": summary(D.K_cv, D.n_cv, D.eta_ratio_cv, D.eta_err_cv)}
# campaign values corrected with the all-data c and d; only inside the K range the five formulations span
P = camp.copy()
ok = P.K_Pa_sn.between(5, 300) & P.n.notna()
gc = np.sqrt(np.maximum(GDOT_MIN, (TAU_LO / P.K_Pa_sn) ** (1 / P.n)) * (TAU_HI / P.K_Pa_sn) ** (1 / P.n))
K_all = P.K_Pa_sn * gc ** -dn_all / c_all
P["K_corr"] = np.where(ok, K_all, np.nan)
P["n_corr"] = np.where(ok, P.n + dn_all, np.nan)
S["campaign_corrected_rows"] = int(ok.sum())
for mw in (100, 600):
    m = (P.n_components == 1) & (P.mw_kg_mol == mw)  # trend check over all rows, as in the main text
    S[f"K_conc_slope_{mw}k"] = {k: float(np.polyfit(np.log(P.conc_wt_pct[m]), np.log(v[m]), 1)[0])
                                for k, v in (("raw", P.K_Pa_sn), ("corrected", K_all))}
OUT.mkdir(parents=True, exist_ok=True)
P[["sample_id", "trial", "K_Pa_sn", "n", "K_corr", "n_corr"]].to_csv(OUT / "peg_campaign_corrected.csv", index=False,
                                                                     float_format="%.4g")
D.drop(columns="lr").to_csv(OUT / "external_validation_runs.csv", index=False, float_format="%.4g")
(OUT / "external_validation_summary.json").write_text(json.dumps(S, indent=2))
print(json.dumps(S, indent=2))
assert S["corrected_loso"]["runs_K_within_30pct"] >= S["raw"]["runs_K_within_30pct"]  # held-out check, not a fit
print(D[["formulation", "batch", "trial", "K", "K_ref", "K_cv", "n", "n_ref", "n_cv", "eta_ratio_raw", "eta_ratio_cv"]]
      .round(3).to_string(index=False))

if FIGDIR:  # Fig. S9: HR-3 curves with AutoVisco windows (A), K parity (B), n parity (C)
    sys.argv = [sys.argv[0], None, str(OUT), FIGDIR]
    import matplotlib.pyplot as plt
    import revision_figures as rf

    C = {"S1": rf.GREY, "S2": rf.BLUE, "S3": rf.GRN, "S4": rf.ORA, "S5": rf.RED}
    fig = plt.figure(figsize=(7.0, 2.6), layout="constrained")
    a1, a2, a3 = fig.subplots(1, 3)
    for s in BATCH:
        a1.plot(HR3.shear_rate_1_s, HR3[f"eta_{s}_Pas"], "o", ms=3, mfc="none", mec=C[s], mew=0.7, label=s)
    for _, r in D.iterrows():
        x = np.geomspace(r.gdot_lo, r.gdot_hi, 20)
        a1.plot(x, r.K * x ** (r.n - 1), "-", lw=1.4, color=C[r["formulation"]], alpha=0.8)
        for a, ref, raw, cv in ((a2, r.K_ref, r.K, r.K_cv), (a3, r.n_ref, r.n, r.n_cv)):
            a.plot(ref, raw, "o", ms=4.5, color=C[r["formulation"]])
            a.plot(ref, cv, "o", ms=4.5, mfc="white", mec=C[r["formulation"]], mew=0.9)
    a1.set(xscale="log", yscale="log", ylim=(1.5, 3000), xlabel="Shear rate (s$^{-1}$)", ylabel="Viscosity (Pa s)")
    a1.legend(fontsize=6.5, ncol=3, loc="upper right", handletextpad=0.1, columnspacing=0.6, title="HR-3 symbols, AutoVisco lines",
              title_fontsize=6)
    for a, lim, band, lab in ((a2, np.array([4, 300.0]), "ratio", "K (Pa s$^n$)"),
                              (a3, np.array([0.55, 1.05]), 0.04, "n")):
        lo, hi = (lim / 1.3, lim * 1.3) if band == "ratio" else (lim - band, lim + band)
        a.fill_between(lim, lo, hi, color="0.92", lw=0)
        a.plot(lim, lim, "k--", lw=0.7)
        a.set(xlim=lim, ylim=lim, xlabel=f"{lab}, HR-3", ylabel=f"{lab}, AutoVisco")
        if band == "ratio":
            a.set(xscale="log", yscale="log")
        a.set_aspect("equal")
    a3.plot([], [], "o", ms=4.5, color="0.4", label="raw")
    a3.plot([], [], "o", ms=4.5, mfc="white", mec="0.4", label="corrected (held out)")
    a3.legend(fontsize=6.5, loc="lower right", handletextpad=0.1)
    for a, L in ((a1, "A"), (a2, "B"), (a3, "C")):
        rf.letter(a, L)
    rf.save(fig, "Figure_S9")

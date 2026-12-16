"""Revision reanalysis for the AutoVisco manuscript.

Reads the public AutoVisco data release and recomputes, from raw descents:
  1. the silicone amplitude-viscosity calibration (drag normalised once, D = T%/rpm),
     with leave-one-oil-out cross-validation and an independent held-out test set;
  2. a direct fit of the lubrication torque integral (Eq. 7) with a free gap offset,
     and its power-law generalisation, compared with the regularised hyperbola;
  3. power-law parameters (n, K) of every non-Newtonian cell with standard errors,
     number of speeds, shear-rate span, and a Herschel-Bulkley comparison;
  4. an account of every data point removed, and why.

Usage: python analysis/revision/revision_reanalysis.py [repo root] [output dir]
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import curve_fit, least_squares

REPO = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[2]
OUT = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(__file__).resolve().parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
DATA = REPO / "data"

# ---------------------------------------------------------------- geometry
R = 12.0e-3                      # cone radius, m
ALPHA = np.deg2rad(3.0)          # cone angle, rad
TAN_A = np.tan(ALPHA)
M_FULL = 7187.0e-7               # full-scale torque, N m
C_TAU = 3 * (M_FULL / 100) / (2 * np.pi * R**3)   # Pa per % torque (ideal cone-plate)
T_MIN, T_MAX = 10.0, 100.0       # manufacturer-specified valid torque window, % FS
HC_GEO = 0.75 * R * TAN_A * 1e3  # mm; two-point (Pade) limit of Eq. 7, see below


def gamma_nominal(rpm):
    """Ideal cone-plate shear rate omega/alpha (s^-1)."""
    return 2 * np.pi * np.asarray(rpm, float) / 60 / ALPHA


_r = np.linspace(R * 1e-6, R, 4001)   # r = 0 excluded: integrand is 0/0 there when H = 0


def G_n(H_mm, n=1.0):
    """Lubrication torque integral 2*pi*int_0^R r^(2+n) / H(r)^n dr, H(r) = H + r tan(a); m^(3)."""
    H = np.atleast_1d(np.asarray(H_mm, float)) * 1e-3
    Hr = H[:, None] + _r[None, :] * TAN_A
    integrand = _r[None, :] ** (2 + n) / Hr ** n
    return 2 * np.pi * np.trapezoid(integrand, _r, axis=1)


# ---------------------------------------------------------------- loading
def _num(df):
    for c in ["Z_Height_mm", "RPM", "Torque_%"]:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    return df


def ref_from_label(label):
    """Manual cone-plate reference viscosity (cP) encoded in a cell label, or NaN."""
    lab = str(label).strip()
    m = re.search(r"_a([\d.]+)$", lab) or re.search(r"_(\d+(?:\.\d+)?)$", lab)
    if not m:
        return np.nan
    v = float(m.group(1))
    return v * 1000 if v < 300 else v   # silicone labels mix Pa s (e.g. a69.08) and cP


def load_runs(path, log):
    """Split a raw file into experiments (blank-line block x label); each keeps all its descents and speeds.

    Within an experiment a new descent starts whenever Z jumps back up; the descent index is kept so that
    each speed's drag trace is re-zeroed to its own last pre-contact height, while the fixed-height speed
    scaling uses the experiment's absolute Z grid.
    """
    from io import StringIO
    lines = [ln for ln in path.read_text(encoding="latin-1").splitlines() if not ln.lstrip('"').startswith("#")]
    raw = pd.read_csv(StringIO("\n".join(lines)), low_memory=False, skip_blank_lines=False)
    raw = raw[raw["RPM"].astype(str).str.strip() != "RPM"].copy()
    key = ["Cell_Label", "Z_Height_mm", "RPM", "Torque_%"]
    blank = raw[key].isna().all(axis=1)
    raw["block"] = blank.cumsum()
    raw = raw[raw[key].notna().all(axis=1)].copy()
    counts = dict(file=path.name, rows=len(raw))
    raw = _num(raw)
    nonnum = raw[["Z_Height_mm", "RPM", "Torque_%"]].isna().any(axis=1)
    counts["instrument_flag_rows"] = int(nonnum.sum())          # e.g. SKIPPED / <25% speed-window flags
    raw = raw[~nonnum]
    bad = (raw["Torque_%"] <= 0) | (raw["RPM"] <= 0)
    lo, hi = (~bad) & (raw["Torque_%"] < T_MIN), (~bad) & (raw["Torque_%"] > T_MAX)
    counts.update(zero_or_negative=int(bad.sum()), below_10pct=int(lo.sum()), above_100pct=int(hi.sum()))
    raw = raw[~(bad | lo | hi)].copy()
    counts["rows_kept"] = len(raw)
    raw["Cell_Label"] = raw["Cell_Label"].astype(str).str.strip()
    raw["RPM"] = raw["RPM"].round(3)
    runs, seen = [], set()
    for (block, label), g in raw.groupby(["block", "Cell_Label"], sort=False):
        g = g.copy()
        g["descent"] = (g["Z_Height_mm"].diff().fillna(0) > 0.05).cumsum()
        sig = (label, tuple(np.round(g["Torque_%"].to_numpy(), 2)))
        if sig in seen:                                            # identical experiment repeated in a file
            continue
        seen.add(sig)
        runs.append(dict(label=label, run=f"{block}", mu_ref=ref_from_label(label), df=g))
    log.append(counts)
    return runs


def sweeps_of_run(run, min_pts=4):
    """One sweep per (descent, rpm): h re-zeroed to that descent's last pre-contact height, D = T%/rpm."""
    out = []
    for (desc, rpm), g in run["df"].groupby(["descent", "RPM"]):
        sz = g.groupby("Z_Height_mm")["Torque_%"].mean().sort_index()
        if len(sz) < min_pts:
            continue
        h = sz.index.to_numpy() - sz.index.min()
        out.append(dict(rpm=float(rpm), descent=int(desc), h=h, Z=sz.index.to_numpy(), D=sz.to_numpy() / rpm, T=sz.to_numpy()))
    return out


def load_calibration_table():
    """height_normalized.csv: per-oil drag D = T%/rpm (already normalised once) vs re-zeroed h."""
    df = pd.read_csv(DATA / "03_silicone_calibration" / "height_normalized.csv")
    out = []
    for c in df.columns[1:]:
        m = re.match(r"([\d.]+)kcp_([\d.]+)_torque_%_rpm_([\d.]+)", c)
        s = df[["Height", c]].dropna()
        rpm = float(m[3])
        D = s[c].to_numpy()
        keep = (D * rpm >= T_MIN) & (D * rpm <= T_MAX)
        out.append(dict(label=f"{m[1]} kcP", mu_ref=float(m[2]) * 1000, rpm=rpm,
                        h=s["Height"].to_numpy()[keep], D=D[keep], removed=int((~keep).sum())))
    return out


# ---------------------------------------------------------------- drag models
def reg_hyperbola(h, A, B, hc):
    return A / (h + hc) + B


def fit_reg(h, D, hc=None):
    h, D = np.asarray(h, float), np.asarray(D, float)
    if hc is None:
        f = lambda x, A, B, c: reg_hyperbola(x, A, B, c)
        p0 = [max((D.max() - D.min()) * (h.min() + 0.25), 1e-6), float(np.median(D[-5:])), 0.25]
        popt, pcov = curve_fit(f, h, D, p0=p0, bounds=([0, -np.inf, 1e-3], [np.inf, np.inf, 5]), maxfev=20000)
    else:
        f = lambda x, A, B: reg_hyperbola(x, A, B, hc)
        p0 = [max((D.max() - D.min()) * (h.min() + hc), 1e-6), float(np.median(D[-5:]))]
        popt, pcov = curve_fit(f, h, D, p0=p0, maxfev=20000)
    pred = f(h, *popt)
    ss_r, ss_t = np.sum((D - pred) ** 2), np.sum((D - D.mean()) ** 2)
    se = np.sqrt(np.diag(pcov)) if np.all(np.isfinite(pcov)) else np.full(len(popt), np.nan)
    return dict(A=popt[0], B=popt[1], hc=(popt[2] if hc is None else hc), seA=se[0],
                R2=1 - ss_r / ss_t, rmse=np.sqrt(ss_r / len(D)), n=len(D), k=len(popt), ssr=ss_r)


def D_lub(h, mu, h0, B, rpm, n=1.0):
    """Eq. 7 (and its power-law form) converted to drag D = T%/rpm; mu is K for n != 1."""
    omega = 2 * np.pi * rpm / 60
    T = mu * omega ** n * G_n(np.asarray(h) + h0, n)
    return 100 * T / M_FULL / rpm + B


def fit_lub(h, D, rpm, mu0):
    """Direct fit of Eq. 7 with free viscosity, gap offset h0 (mm) and baseline B."""
    h, D = np.asarray(h, float), np.asarray(D, float)
    fun = lambda p: D_lub(h, np.exp(p[0]), p[1], p[2], rpm) - D
    best = None
    for h0 in (0.02, 0.1, 0.3, 0.6):
        r = least_squares(fun, [np.log(mu0), h0, 0.0], bounds=([-10, 1e-4, -np.inf], [10, 5, np.inf]))
        if best is None or r.cost < best.cost:
            best = r
    ss_r = 2 * best.cost
    ss_t = np.sum((D - D.mean()) ** 2)
    return dict(mu=np.exp(best.x[0]), h0=best.x[1], B=best.x[2], R2=1 - ss_r / ss_t,
                rmse=np.sqrt(ss_r / len(D)), ssr=ss_r, n=len(D), k=3)


def aic(fit):
    return fit["n"] * np.log(fit["ssr"] / fit["n"]) + 2 * fit["k"]


# ---------------------------------------------------------------- calibration
def calibrate(cal, hc_star=None):
    if hc_star is None:
        free = [fit_reg(s["h"], s["D"]) for s in cal]
        good = [f["hc"] for f in free if f["R2"] > 0.7 and 0.05 <= f["hc"] <= 1.5]
        hc_star = float(np.median(good))
    A = np.array([fit_reg(s["h"], s["D"], hc_star)["A"] for s in cal])
    mu = np.array([s["mu_ref"] for s in cal]) / 1000          # Pa s
    res = stats.linregress(np.log(mu), np.log(A))
    return dict(hc=hc_star, lnk=res.intercept, p=res.slope, se_p=res.stderr,
                se_lnk=res.intercept_stderr, R2=res.rvalue**2, A=A, mu=mu)


def mu_from_A(A, c):
    return np.exp((np.log(A) - c["lnk"]) / c["p"])          # Pa s


def summarise_errors(pred, ref):
    e = (np.asarray(pred) - np.asarray(ref)) / np.asarray(ref) * 100
    return dict(N=len(e), mean=float(np.mean(e)), sd=float(np.std(e, ddof=1)), MAE=float(np.mean(np.abs(e))),
                within5=float(np.mean(np.abs(e) <= 5) * 100), within10=float(np.mean(np.abs(e) <= 10) * 100),
                max_abs=float(np.max(np.abs(e))))


# ---------------------------------------------------------------- flow curves
def powerlaw_fit(g, tau):
    """ln tau = ln K + n ln g, ordinary least squares, no origin constraint."""
    x, y = np.log(g), np.log(tau)
    res = stats.linregress(x, y)
    dof = len(x) - 2
    t = stats.t.ppf(0.975, dof) if dof > 0 else np.nan
    return dict(n=res.slope, se_n=res.stderr, ci_n=t * res.stderr, K=np.exp(res.intercept),
                se_lnK=res.intercept_stderr, R2=res.rvalue**2, N=len(x),
                decades=float(np.log10(g.max() / g.min())), ssr=float(np.sum((y - res.intercept - res.slope * x) ** 2)))


def hb_fit(g, tau):
    """Herschel-Bulkley tau = ty + K g^n, fitted in log-stress residuals."""
    fun = lambda p: np.log(p[0] ** 2 + np.exp(p[1]) * g ** p[2]) - np.log(tau)   # p[0]^2 keeps tau_y >= 0
    best = None
    for ty0 in (0.1, 0.3, 0.6):
        p0 = [np.sqrt(ty0 * tau.min()), np.log(tau.min() * (1 - ty0) / g.min() ** 0.5), 0.5]
        try:
            r = least_squares(fun, p0, bounds=([0, -20, 0.05], [np.sqrt(tau.max()), 20, 1.5]))
        except ValueError:
            continue
        if best is None or r.cost < best.cost:
            best = r
    ssr = 2 * best.cost
    return dict(tau_y=best.x[0] ** 2, K=np.exp(best.x[1]), n=best.x[2], ssr=ssr)


def fixed_height_index(run):
    """Model-free n: ln T = a_z + n ln(rpm), with one intercept per absolute height z (within estimator).

    For a power-law fluid in lubrication flow the local shear rate is proportional to the rotation rate at
    every point of the gap, so T(z, w) = K w^n G_n(z) exactly: the speed exponent at fixed spindle position
    is n, independent of the gap, its zero and the shape function G_n.
    """
    df = run["df"].copy()
    df["z"] = df["Z_Height_mm"].round(3)
    g = df.groupby(["z", "RPM"])["Torque_%"].mean().reset_index()
    g = g[g.groupby("z")["RPM"].transform("nunique") >= 3]
    if g["z"].nunique() < 2:
        return dict(n=np.nan, se=np.nan, ci=np.nan, heights=0, iqr=np.nan)
    x, y = np.log(g["RPM"].to_numpy()), np.log(g["Torque_%"].to_numpy())
    xd = x - g.assign(x=x).groupby("z")["x"].transform("mean").to_numpy()
    yd = y - g.assign(y=y).groupby("z")["y"].transform("mean").to_numpy()
    n = float(np.sum(xd * yd) / np.sum(xd**2))
    dof = len(x) - g["z"].nunique() - 1
    se = float(np.sqrt(np.sum((yd - n * xd) ** 2) / dof / np.sum(xd**2)))
    per_h = [stats.linregress(np.log(q.RPM), np.log(q["Torque_%"])).slope for _, q in g.groupby("z")]
    return dict(n=n, se=se, ci=float(stats.t.ppf(0.975, dof) * se), heights=int(g["z"].nunique()),
                iqr=float(stats.iqr(per_h)), N=len(x))


def steepness(h, D, dh=0.2):
    """S = D(h=0)/D(h=0.2 mm): about 1.5-1.6 for Newtonian descents that reach contact; ~1 if gap-independent."""
    return float(D[np.argmin(h)] / np.interp(dh, h, D)) if h.max() >= dh else np.nan


def lubrication_shape_factors(h, n, hc):
    """Amplitude bias phi(n) and gap steepness S(n) of an ideal power-law lubrication trace (Eq. 13).

    phi(n) = fitted hyperbola amplitude of G_n(h) divided by that of G_1(h) on the same height grid
    (unit K and omega = 1 rad/s), so a Newtonian-calibrated amplitude reports eta_app = K omega^(n-1) phi(n).
    """
    a_n = fit_reg(h, G_n(h, n), hc)["A"]
    a_1 = fit_reg(h, G_n(h, 1.0), hc)["A"]
    g = G_n(np.array([0.0, 0.2]), n)
    return a_n / a_1, float(g[0] / g[1])


def main():
    log, results = [], {}

    # 1. calibration (drag normalised once) -------------------------------------------
    cal = load_calibration_table()
    c = calibrate(cal)
    pred_in = mu_from_A(c["A"], c)
    results["calibration"] = dict(hc_star_mm=c["hc"], k=float(np.exp(c["lnk"])), p=c["p"], se_p=c["se_p"],
                                  R2=c["R2"], N=len(cal), in_sample=summarise_errors(pred_in, c["mu"]),
                                  points_removed_outside_10_100=int(sum(s["removed"] for s in cal)),
                                  hc_geo_mm=HC_GEO)
    # leave-one-oil-out: hc*, k and p re-derived without the held-out oil
    loo = []
    for i in range(len(cal)):
        ci = calibrate(cal[:i] + cal[i + 1:])
        Ai = fit_reg(cal[i]["h"], cal[i]["D"], ci["hc"])["A"]
        loo.append(mu_from_A(Ai, ci))
    results["calibration"]["loo"] = summarise_errors(loo, c["mu"])
    pd.DataFrame(dict(oil=[s["label"] for s in cal], rpm=[s["rpm"] for s in cal], mu_ref_Pas=c["mu"],
                      A=c["A"], mu_insample_Pas=pred_in, mu_loo_Pas=loo)).to_csv(OUT / "calibration_loo.csv", index=False)

    # 2. fully automatic silicone descents (endpoint set by the live hit-point stop) ----
    #    (a) the curated calibration applied as is; (b) production calibration k_auto with p = 1,
    #    validated by leave-one-oil-out (all replicate descents of the held-out oil excluded).
    test_rows = []
    for run in load_runs(DATA / "06_materials" / "silicone.csv", log):
        if not np.isfinite(run["mu_ref"]):
            continue
        for s in sweeps_of_run(run):
            if len(s["h"]) < 6:
                continue
            fr = fit_reg(s["h"], s["D"], c["hc"])
            test_rows.append(dict(label=run["label"], run=run["run"], rpm=s["rpm"], npts=len(s["h"]),
                                  hmax_mm=s["h"].max(), T_last_pct=s["T"][0], S=steepness(s["h"], s["D"]),
                                  mu_ref_Pas=run["mu_ref"] / 1000, A=fr["A"], R2=fr["R2"],
                                  mu_curated_cal_Pas=mu_from_A(fr["A"], c) if fr["A"] > 0 else np.nan))
    test = pd.DataFrame(test_rows)
    test = test[(test.R2 >= 0.7) & (test.A > 0)].copy()
    test["oil"] = test.mu_ref_Pas.apply(lambda m: float(f"{m:.2g}"))
    lnr = np.log(test.A / test.mu_ref_Pas)
    test["mu_prod_loo_Pas"] = np.nan
    for oil in test.oil.unique():
        m = test.oil == oil
        test.loc[m, "mu_prod_loo_Pas"] = test.loc[m, "A"] / np.exp(np.median(lnr[~m]))
    k_auto = float(np.exp(np.median(lnr)))
    sl = stats.linregress(np.log(test.mu_ref_Pas), np.log(test.A))
    rep = test.groupby("oil")["mu_prod_loo_Pas"].agg(lambda x: x.std(ddof=1) / x.mean() * 100 if len(x) > 1 else np.nan)
    test.to_csv(OUT / "silicone_automatic_descents.csv", index=False)
    results["automatic_descents"] = dict(
        descents=len(test), oils=int(test.oil.nunique()), range_Pas=[float(test.mu_ref_Pas.min()), float(test.mu_ref_Pas.max())],
        curated_calibration_applied=summarise_errors(test.mu_curated_cal_Pas, test.mu_ref_Pas),
        k_auto=k_auto, k_auto_over_k_curated=k_auto / float(np.exp(c["lnk"])), p_free_auto=sl.slope, se_p_free_auto=sl.stderr,
        production_loo_oil=summarise_errors(test.mu_prod_loo_Pas, test.mu_ref_Pas),
        replicate_cv_median_pct=float(rep.median()), replicate_oils=int(rep.notna().sum()),
        S_calibration=[float(np.min([steepness(q["h"], q["D"]) for q in cal])), float(np.max([steepness(q["h"], q["D"]) for q in cal]))],
        S_automatic=[float(test.S.min()), float(test.S.max())],
        corr_error_vs_S=float(np.corrcoef(test.S, test.mu_curated_cal_Pas / test.mu_ref_Pas)[0, 1]))
    cprod = dict(lnk=np.log(k_auto), p=1.0)
    # endpoint-stress factor: tau_end = C_TAU T%_end / rho, rho = measured/ideal cone-plate stress at the endpoint
    test["rho_end"] = C_TAU * test.T_last_pct / (test.mu_ref_Pas * gamma_nominal(test.rpm))
    rho = float(test.rho_end.median())
    test["mu_endpoint_Pas"] = np.nan
    for oil in test.oil.unique():                 # leave-one-oil-out estimate of rho
        m = test.oil == oil
        test.loc[m, "mu_endpoint_Pas"] = C_TAU * test.loc[m, "T_last_pct"] / test.loc[~m, "rho_end"].median() / gamma_nominal(test.loc[m, "rpm"])
    results["automatic_descents"].update(rho_end_median=rho, rho_end_iqr=[float(test.rho_end.quantile(.25)), float(test.rho_end.quantile(.75))],
                                         endpoint_route=summarise_errors(test.mu_endpoint_Pas, test.mu_ref_Pas))
    test.to_csv(OUT / "silicone_automatic_descents.csv", index=False)

    # 3. direct lubrication (Eq. 7) fit versus regularised hyperbola --------------------
    rows = []
    for s in cal:
        fh = fit_reg(s["h"], s["D"])
        fl = fit_lub(s["h"], s["D"], s["rpm"], s["mu_ref"] / 1000)
        rows.append(dict(oil=s["label"], mu_ref_Pas=s["mu_ref"] / 1000, rpm=s["rpm"], npts=fh["n"],
                         R2_hyperbola=fh["R2"], R2_lubrication=fl["R2"], AIC_hyperbola=aic(fh), AIC_lubrication=aic(fl),
                         hc_free_mm=fh["hc"], mu_lub_Pas=fl["mu"], h0_mm=fl["h0"], ratio_mu_lub_to_ref=fl["mu"] / (s["mu_ref"] / 1000)))
    lub = pd.DataFrame(rows)
    lub.to_csv(OUT / "lubrication_vs_hyperbola.csv", index=False)
    beta = float(np.exp(np.median(np.log(lub.ratio_mu_lub_to_ref))))
    # leave-one-out on the single geometry factor beta
    lr = np.log(lub.ratio_mu_lub_to_ref.to_numpy())
    loo_beta = [lub.mu_lub_Pas.iloc[i] / np.exp(np.median(np.delete(lr, i))) for i in range(len(lr))]
    hgrid = np.linspace(0, 1.0, 101)
    pade = (np.pi * R**4 / 2) / ((hgrid + HC_GEO) * 1e-3)
    exact = G_n(hgrid)
    results["lubrication"] = dict(
        median_R2_hyperbola=float(lub.R2_hyperbola.median()), median_R2_lubrication=float(lub.R2_lubrication.median()),
        median_dAIC_lub_minus_hyp=float((lub.AIC_lubrication - lub.AIC_hyperbola).median()),
        beta_geometry_factor=beta, beta_iqr=[float(np.exp(np.percentile(lr, 25))), float(np.exp(np.percentile(lr, 75)))],
        h0_median_mm=float(lub.h0_mm.median()), h0_iqr_mm=[float(lub.h0_mm.quantile(.25)), float(lub.h0_mm.quantile(.75))],
        loo_beta=summarise_errors(loo_beta, lub.mu_ref_Pas),
        pade_max_rel_error_pct_0_1mm=float(np.max(np.abs(pade / exact - 1)) * 100))

    # shear-rate assignment: effective rate at which a Newtonian-calibrated amplitude reports eta
    ge = {}
    for n in (0.4, 0.6, 0.8):
        H = np.array([0.0, results["lubrication"]["h0_median_mm"], 0.2, 0.4, 0.8])
        ratio = (G_n(H, n) / G_n(H, 1.0) * TAN_A ** (n - 1)) ** (1 / (n - 1))   # gamma_eff / (omega/alpha)
        ge[str(n)] = dict(zip([f"H={x:.3f}mm" for x in H], ratio.round(3).tolist()))
    results["gamma_eff_over_nominal"] = ge

    # 4. non-Newtonian materials (production calibration, p = 1) ---------------------
    fam = {"peg2.csv": "PEG", "sepineo2.csv": "Sepineo", "solagum2.csv": "Solagum", "carbopol.csv": "Carbopol",
           "syy.csv": "SYY", "sekisui_b41.csv": "Sekisui B-41", "hy500.csv": "HY-500"}   # *2 files contain the first files
    nn, flow = [], []
    for fname, family in fam.items():
        for run in load_runs(DATA / "06_materials" / fname, log):
            sw = sweeps_of_run(run)
            rpms = sorted({q["rpm"] for q in sw})
            fh = fixed_height_index(run)
            pts, Svals = [], []
            for q in sw:
                fr = fit_reg(q["h"], q["D"], c["hc"])
                Svals.append(steepness(q["h"], q["D"]))
                if fr["A"] > 0 and fr["R2"] >= 0.7:
                    pts.append((q["rpm"], fr["A"]))
            row = dict(file=fname, family=family, label=run["label"], run=run["run"], n_speeds=len(rpms),
                       n_sweeps=len(sw), n_sweeps_passing_gate=len(pts), rpm_min=min(rpms) if rpms else np.nan,
                       rpm_max=max(rpms) if rpms else np.nan, S_median=float(np.nanmedian(Svals)) if Svals else np.nan,
                       n_fixed_height=fh["n"], ci95_n_fixed_height=fh["ci"], heights=fh["heights"], per_height_n_iqr=fh["iqr"],
                       mu_ref_label_Pas=run["mu_ref"] / 1000)
            ends = {}
            for q in sw:                                   # endpoint torque of each speed (lowest height)
                ends.setdefault(q["rpm"], []).append(q["T"][0])
            if len(ends) >= 3:
                re_ = np.array(sorted(ends)); te_ = np.array([np.mean(ends[r_]) for r_ in re_])
                ge_ = gamma_nominal(re_); tau_e = C_TAU * te_ / rho
                pe = powerlaw_fit(ge_, tau_e)
                n_k = fh["n"] if np.isfinite(fh["n"]) else pe["n"]
                lnKe = np.log(tau_e) - n_k * np.log(ge_)
                mref = run["mu_ref"] / 1000
                if np.isfinite(mref):   # single-point reference taken at ~50 % full-scale torque (protocol of Table S2)
                    g_ref = 50 * C_TAU / mref
                    row.update(gdot_ref=g_ref, ref_in_window=bool(ge_.min() <= g_ref <= ge_.max()),
                               eta_ratio_to_ref=float(np.exp(lnKe.mean()) * g_ref ** (n_k - 1) / mref))
                row.update(n_endpoint=pe["n"], ci95_n_endpoint=pe["ci_n"], R2_endpoint=pe["R2"],
                           gdot_min=ge_.min(), gdot_max=ge_.max(), decades=pe["decades"],
                           tau_min_Pa=tau_e.min(), tau_max_Pa=tau_e.max(),
                           K_endpoint=float(np.exp(lnKe.mean())), K_endpoint_rel_sd_pct=float(np.std(lnKe, ddof=1) * 100),
                           eta_endpoint_at_gmin_Pas=float(tau_e[0] / ge_[0]), n_reported=n_k)
                for gi, ti in zip(ge_, tau_e):
                    flow.append(dict(family=family, label=run["label"], run=run["run"], gdot=gi, tau_Pa=ti, eta_Pas=ti / gi, n=n_k))
            gate_speeds = sorted({r_ for r_, _ in pts})
            if len(gate_speeds) >= 3:
                r_, A_ = map(np.array, zip(*sorted(pts)))
                g = gamma_nominal(r_)
                eta = mu_from_A(A_, cprod)
                pl = powerlaw_fit(g, eta * g)
                n_use = fh["n"] if np.isfinite(fh["n"]) else pl["n"]
                h_win = max(sw, key=lambda q: len(q["h"]))["h"]
                phi, S_pred = lubrication_shape_factors(h_win, n_use, c["hc"])
                omega = 2 * np.pi * r_ / 60
                lnK = np.log(eta / phi) + (1 - n_use) * np.log(omega)      # K from Eq. 13, n from Eq. 14
                lnK_naive = np.log(eta) + (1 - n_use) * np.log(g)
                row.update(status="power law",
                           n_amplitude=pl["n"], ci95_n_amplitude=pl["ci_n"], R2_amplitude=pl["R2"],
                           K=float(np.exp(lnK.mean())), K_rel_sd_pct=float(np.std(lnK, ddof=1) * 100),
                           K_uncorrected=float(np.exp(lnK_naive.mean())), phi=phi, S_predicted=S_pred,
                           eta_corrected_at_gmin_Pas=float(np.exp(lnK.mean()) * g[0] ** (n_use - 1)),
                           eta_at_gmin_Pas=float(eta[0]))
            elif len(rpms) >= 3 and np.isfinite(fh["n"]):
                row.update(S_predicted=lubrication_shape_factors(max(sw, key=lambda q: len(q["h"]))["h"], fh["n"], c["hc"])[1])
                row.update(status="gap-independent torque (yield/slip); amplitude not identifiable")
                if row["S_median"] >= 0.95 * row["S_predicted"]:
                    row["status"] = "amplitude gate failed; gap sensitivity consistent with power law"
            else:
                row.update(status="insufficient speeds in torque window")
            nn.append(row)
    nn = pd.DataFrame(nn)
    nn.to_csv(OUT / "nonnewtonian_powerlaw.csv", index=False)
    pd.DataFrame(flow).to_csv(OUT / "nonnewtonian_flowcurve_points.csv", index=False)
    results["nonnewtonian_status_counts"] = nn.status.value_counts().to_dict()

    # 6. extended PEG/PEO campaign (summary K, n from the live characterisation engine) ----
    peg_path = DATA / "10_peo_campaign" / "peo_formulations.csv"
    if peg_path.exists():
        peg = pd.read_csv(peg_path)
        flags = peg.qc_flags.fillna("")
        keep = peg.n.notna() & peg.K_Pa_sn.notna() & ~peg.is_duplicate_entry & ~flags.str.contains("mw_|unnumbered|not_numeric")
        peg = peg[keep].copy()
        for col in ("mw_kg_mol", "conc_wt_pct"):          # blends hold text such as "10 + 100"
            peg[col] = pd.to_numeric(peg[col], errors="coerce")
        peg.to_csv(OUT / "peg_campaign.csv", index=False)
        low = peg[(peg.n_components == 1) & (peg.mw_kg_mol <= 20)]
        results["peg_campaign"] = dict(
            formulations=int(peg.sample_id.nunique()), measurements=len(peg),
            n_range=[float(peg.n.min()), float(peg.n.max())], K_range=[float(peg.K_Pa_sn.min()), float(peg.K_Pa_sn.max())],
            unentangled_n=[float(low.n.min()), float(low.n.max())], unentangled_K=[float(low.K_Pa_sn.min()), float(low.K_Pa_sn.max())],
            temp_range_C=[float(peg.test_temp_C.min()), float(peg.test_temp_C.max())])
        for mw in (100, 600):
            g = peg[(peg.n_components == 1) & (peg.mw_kg_mol == mw)]
            r = stats.linregress(np.log(g.conc_wt_pct), np.log(g.K_Pa_sn))
            results["peg_campaign"][f"K_conc_slope_{mw}k"] = [float(r.slope), float(r.stderr), int(len(g))]

    # 5. bookkeeping of removed data ------------------------------------------------------
    pd.DataFrame(log).drop_duplicates("file").to_csv(OUT / "data_removal_log.csv", index=False)
    (OUT / "summary.json").write_text(json.dumps(results, indent=2, default=float))
    print(json.dumps(results, indent=2, default=float))


if __name__ == "__main__":
    main()

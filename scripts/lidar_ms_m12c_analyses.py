"""M12c session A, step 4: analyses from the cached M12a runs and deterministic checks (appendix C §C.4.5).

T1   liquid set, per bin against range: `pvc` (C2) total beta against the `mc` one-event class; `tdts`
     beta_w against the `mc` wide-angle class (>= 2 large-angle events at theta_max = 0.1 rad).
T3   delta of the `mc` wide-angle class; delta of `pvc` and of `pvc+tdts` (default delta_wide) against `mc`.
T4   windowed `tdts` (first cloud top to the last row) against the full profile on those rows; jvp timed at
     window lengths 20, 40, 100, 250 bins.
T7   ice bins: single-scatter delta_j of the class against the `mc` delta of the class, beside C2.
T10a energy fractions E(<= x) of the TAMU bulk tables, of a polydisperse Asm4 fixture (one Gaussian lobe per
     size, Theta_D = lambda/(pi a_D), half the energy, same PSD weights) and of Fraunhofer diffraction of the
     TAMU projected areas (Airy pattern per size, half the energy).
T15  liquid set: accumulated A_s and delta_acc of `mc` from cloud top, against Hu et al. (2006) Eq. 3 and the
     closed form, and against the accumulated output of C1 and C2.

Bins: tau <= 3 (evaluation mask) and converged under the amended rule 1. No new Monte Carlo. Statistics are
reported; nothing here selects a parameter of F(x) [D34].

Usage: python scripts/lidar_ms_m12c_analyses.py [t1 t3 t4 t7 t10a t15]  (default: all)
Writes docs/reports/lidar_ms_m12c_analyses.json and lidar_ms_m12c_<t>.csv.
"""
from __future__ import annotations

import csv
import json
import sys
import time
import warnings
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
import lidar_ms_mcrun as mr  # noqa: E402
import lidar_ms_report as rp  # noqa: E402
import lidar_ms_validation as lv  # noqa: E402

from lidar_ms import RangeGrid, SolverConfig, jvp, simulate  # noqa: E402

OUT = REPO / "docs" / "reports"
TAU_BINS = ((0.0, 0.5), (0.5, 1.0), (1.0, 2.0), (2.0, 3.0))
C2 = SolverConfig(solver="pvc", closure="near_backscatter")
C1 = SolverConfig(solver="pvc", closure="hu")
TDTS = SolverConfig(solver="pvc+tdts", closure="near_backscatter")


def _csv(path, rows):
    if not rows:
        return
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def _ratio_se(num_b, den_b):
    """Ratio of batch means and its SE by the delta method on per-batch values (B, ...)."""
    n, d = num_b.mean(0), den_b.mean(0)
    B = num_b.shape[0]
    with np.errstate(divide="ignore", invalid="ignore"):
        q = n / d
        cov = ((num_b - n) * (den_b - d)).sum(0) / (B - 1)
        var = (num_b.var(0, ddof=1) - 2 * q * cov + q * q * den_b.var(0, ddof=1)) / d ** 2
    return q, np.sqrt(np.maximum(var, 0) / B)


def loaded(sets):
    for name in sets:
        for case in lv.set_cases(name):
            case["meta"].setdefault("set", name)
            f = mr.out_dir("lidar_ms_validation/summary") / f"{case['name']}_{case['key']}.npz"
            if not f.exists():
                continue
            z = np.load(f, allow_pickle=True)
            s = {k: z[k] for k in z.files}
            ev = mr.evaluate(case, mr.summary_runs(s))
            mask = mr.eval_mask(case)
            conv = np.zeros(mask.size, bool)
            conv[mask] = ev["converged_bins"]
            yield case, s, mask & conv


def sim(case, cfg):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return simulate(case["grid"], case["instrument"], case["optics"], cfg, near=case["near"])


def by_tau(rows, key, tau_key="tau", stat=np.median):
    out = {}
    for lo, hi in TAU_BINS:
        v = np.array([r[key] for r in rows if lo < r[tau_key] <= hi and np.isfinite(r[key])])
        out[f"{lo}-{hi}"] = dict(n=int(v.size), median=float(stat(v)) if v.size else np.nan,
                                 p10=float(np.percentile(v, 10)) if v.size else np.nan,
                                 p90=float(np.percentile(v, 90)) if v.size else np.nan)
    return out


# --- T1, T3 ---------------------------------------------------------------------------------------
def t1_t3():
    rows = []
    for case, s, ok in loaded(("liquid", "liquid2")):
        ev = 0.5 * (s["events_0"] + s["events_1"])            # (B, N, J, T, 3, 2)
        one_b = ev[:, :, :, 0, 1].sum(axis=(2, 3))             # (B, N)
        wide_b = ev[:, :, :, 0, 2].sum(axis=(2, 3))
        wco_b, wcx_b = ev[:, :, :, 0, 2, 0].sum(2), ev[:, :, :, 0, 2, 1].sum(2)
        b = 0.5 * (s["batches_0"] + s["batches_1"])           # (B, N, J, 3, 2)
        co_b, cx_b = b[..., 0].sum(axis=(2, 3)), b[..., 1].sum(axis=(2, 3))
        tot_b = co_b + cx_b
        d_mc, d_mc_se = _ratio_se(cx_b, co_b)
        d_w, d_w_se = _ratio_se(wcx_b, wco_b)
        p2, pt = sim(case, C2), sim(case, TDTS)
        inst, r = case["instrument"], case["grid"].r[0]
        a_liq = case["optics"].alpha[0, :, 0]
        for i in np.flatnonzero(ok & (a_liq > 0)):
            one, wide, tot = one_b[:, i].mean(), wide_b[:, i].mean(), tot_b[:, i].mean()
            bw = float(pt.beta_wide[0, i].sum())
            row = dict(case=case["name"], bin=int(i), tau=float(case["tau_mid"][i]), range_m=float(r[i]),
                       range_top_m=float(case["meta"]["range_top_m"]), alpha_km=float(case["meta"]["alpha_km"]),
                       a_um=float(case["meta"]["a_um"]),
                       alpha_R_rho=float(a_liq[i] * r[i] * inst.rho_fov),
                       wide_share=float(wide / tot),
                       bias_pvc_vs_one_pct=float(100 * (p2.total[0, i] / one - 1)),
                       one_se_pct=float(100 * one_b[:, i].std(ddof=1) / np.sqrt(one_b.shape[0]) / one),
                       tdts_over_mc_wide=float(bw / wide) if wide > 0 else np.nan,
                       wide_se_pct=float(100 * wide_b[:, i].std(ddof=1) / np.sqrt(wide_b.shape[0]) / wide)
                       if wide > 0 else np.nan,
                       bias_pvc_vs_total_pct=float(100 * (p2.total[0, i] / tot - 1)),
                       bias_tdts_vs_total_pct=float(100 * (pt.total[0, i] / tot - 1)),
                       delta_mc=float(d_mc[i]), delta_mc_se=float(d_mc_se[i]),
                       delta_mc_wide=float(d_w[i]), delta_mc_wide_se=float(d_w_se[i]),
                       delta_pvc_c2=float(p2.beta_perp[0, i].sum() / p2.beta_par[0, i].sum()),
                       delta_tdts=float(pt.beta_perp[0, i].sum() / pt.beta_par[0, i].sum()))
            row["delta_bias_pvc_c2"] = row["delta_pvc_c2"] - row["delta_mc"]
            row["delta_bias_tdts"] = row["delta_tdts"] - row["delta_mc"]
            rows.append(row)
        print(f"T1/T3 {case['name']}", flush=True)
    _csv(OUT / "lidar_ms_m12c_t1_t3.csv", rows)
    t1 = dict(n_bins=len(rows), n_cases=len({r["case"] for r in rows}), by_range={})
    for R in sorted({r["range_top_m"] for r in rows}):
        rs = [r for r in rows if r["range_top_m"] == R]
        t1["by_range"][f"{R / 1000:.0f} km"] = dict(
            n=len(rs), pvc_vs_one=by_tau(rs, "bias_pvc_vs_one_pct"), tdts_over_wide=by_tau(rs, "tdts_over_mc_wide"),
            wide_share=by_tau(rs, "wide_share"))
    x = np.log([r["alpha_R_rho"] for r in rows])
    yv = np.array([r["tdts_over_mc_wide"] for r in rows])
    good = np.isfinite(yv) & (yv > 0) & np.array([r["wide_se_pct"] < 5 for r in rows])
    slope = np.polyfit(x[good], np.log(yv[good]), 1) if good.sum() > 3 else (np.nan, np.nan)
    t1["log_ratio_vs_log_alphaRrho"] = dict(slope=float(slope[0]), intercept=float(slope[1]), n=int(good.sum()))
    x1 = np.log([r["alpha_R_rho"] for r in rows])
    y1 = np.array([r["bias_pvc_vs_one_pct"] for r in rows])
    t1["pvc_vs_one_vs_log_alphaRrho_slope_pct"] = float(np.polyfit(x1, y1, 1)[0])
    t3 = dict(delta_mc_wide=by_tau(rows, "delta_mc_wide"), delta_mc=by_tau(rows, "delta_mc"),
              bias_pvc_c2=by_tau(rows, "delta_bias_pvc_c2"), bias_tdts=by_tau(rows, "delta_bias_tdts"),
              delta_wide_default=TDTS.delta_wide,
              mean_abs_bias_pvc_c2=float(np.mean([abs(r["delta_bias_pvc_c2"]) for r in rows])),
              mean_abs_bias_tdts=float(np.mean([abs(r["delta_bias_tdts"]) for r in rows])),
              mean_bias_pvc_c2=float(np.mean([r["delta_bias_pvc_c2"] for r in rows])),
              mean_bias_tdts=float(np.mean([r["delta_bias_tdts"] for r in rows])))
    return dict(t1=t1, t3=t3)


# --- T4 -------------------------------------------------------------------------------------------
def _window(g, o, i0):
    sl = lambda a: None if a is None else np.asarray(a)[:, i0:]          # noqa: E731
    return RangeGrid(g.r[:, i0:]), o.replace(alpha=sl(o.alpha), omega=sl(o.omega), g=sl(o.g), a_eq=sl(o.a_eq),
                                             beta=sl(o.beta), delta=sl(o.delta), near_index=sl(o.near_index))


def t4():
    """Window variants: start at the first cloudy bin (as specified) or one bin above it; with the clear-air
    extinction above the window as in the case, or set to zero there (isolates the window boundary)."""
    import lidar_ms_benchmark as bm
    res = dict(exactness=[], timing={})
    cases = [("benchmark_845", *bm.profile(845, 200), bm.HALO, None)]
    for case in lv.set_cases("liquid") + lv.set_cases("layered"):
        cases.append((case["name"], case["grid"], case["optics"], case["instrument"], case["near"]))
    cfg = SolverConfig(solver="pvc+tdts", closure="none")
    for name, g, o0, inst, near in cases:
        part = np.asarray(o0.alpha)[0, :, :-1].sum(-1) > 0
        i0 = int(np.argmax(part))
        row = dict(case=name, first_cloud_bin=i0, n_window=int(g.r.shape[1] - i0))
        try:
            for above in ("as_case", "zero"):
                o = o0
                if above == "zero":
                    a = np.array(o0.alpha)
                    a[0, :i0] = 0.0
                    o = o0.replace(alpha=a, beta=np.where(a > 0, np.asarray(o0.beta), 0.0))
                full = simulate(g, inst, o, cfg, near=near)
                bw_f = full.beta_wide[0, i0:].sum(-1)
                sel = bw_f > 1e-6 * bw_f.max()
                a_tot = np.asarray(o.alpha)[0].sum(-1)
                for m in (0, 1):
                    if i0 - m < 0:
                        continue
                    gw, ow = _window(g, o, i0 - m)
                    win = simulate(gw, inst, ow, cfg, near=near)
                    q = win.beta_wide[0, m:].sum(-1)[sel] / bw_f[sel]
                    tau = float((a_tot[:i0 - m] * g.dr[0, :i0 - m]).sum())
                    row[f"max_rel_above_{above}_margin{m}"] = float(np.max(np.abs(q - 1)))
                    row[f"max_rel_T2corr_above_{above}_margin{m}"] = float(np.max(np.abs(q * np.exp(-2 * tau) - 1)))
                    row[f"tau_above_{above}_margin{m}"] = tau
        except ValueError as e:                             # omega g < 1/2: tdts does not run
            if "omega * g" not in str(e):
                raise
            continue
        res["exactness"].append(row)
        print("T4", {k: (round(v, 6) if isinstance(v, float) else v) for k, v in row.items()}, flush=True)
    _csv(OUT / "lidar_ms_m12c_t4.csv", res["exactness"])
    for n in (20, 40, 100, 250):
        g, o = bm.profile(n, n)
        tg = bm.tangents(o, 300)
        for k in (1, 2):
            c = SolverConfig(solver="pvc+tdts", closure="hu", wide_coarsen=k)
            med, runs = bm.timed(lambda: jvp(g, bm.HALO, o, tg, c), 3)
            res["timing"][f"{n}_bins_coarsen{k}"] = dict(median_s=med, runs=runs)
            print("T4 timing", n, k, med, flush=True)
    return dict(t4=res)


# --- T7 -------------------------------------------------------------------------------------------
def t7():
    rows = []
    for case, s, ok in loaded(("ice_synthetic", "ice_tamu", "layered", "mixed")):
        o = case["optics"]
        mc = rp.mc_reference(s)
        p2 = sim(case, C2)
        for j, kind in enumerate(o.kinds):
            if kind != "ice":
                continue
            for i in np.flatnonzero(ok & (o.alpha[0, :, j] > 0)):
                d_mc = float(mc["delta"][i, j])
                if not np.isfinite(d_mc):
                    continue
                row = dict(case=case["name"], set=case["meta"].get("set"), bin=int(i), tau=float(case["tau_mid"][i]),
                           split=mc["split"], delta_mc=d_mc, delta_mc_se=float(mc["se_delta"][i, j]),
                           delta_mc_one=float(mc["delta_one"][i, j]), delta_ss=float(o.delta[0, i, j]),
                           delta_c2=float(p2.beta_perp[0, i, j] / p2.beta_par[0, i, j]))
                row["bias_ss"] = row["delta_ss"] - d_mc
                row["bias_c2"] = row["delta_c2"] - d_mc
                row["c2_closer"] = abs(row["bias_c2"]) < abs(row["bias_ss"])
                rows.append(row)
        print(f"T7 {case['name']}", flush=True)
    _csv(OUT / "lidar_ms_m12c_t7.csv", rows)
    out = dict(n_bins=len(rows), n_cases=len({r["case"] for r in rows}), by_set={})
    for st in sorted({r["set"] for r in rows}) + ["all"]:
        rs = [r for r in rows if st == "all" or r["set"] == st]
        out["by_set"][st] = dict(
            n=len(rs), mean_abs_bias_ss=float(np.mean([abs(r["bias_ss"]) for r in rs])),
            mean_abs_bias_c2=float(np.mean([abs(r["bias_c2"]) for r in rs])),
            mean_bias_ss=float(np.mean([r["bias_ss"] for r in rs])),
            mean_bias_c2=float(np.mean([r["bias_c2"] for r in rs])),
            max_abs_bias_ss=float(np.max([abs(r["bias_ss"]) for r in rs])),
            max_abs_bias_c2=float(np.max([abs(r["bias_c2"]) for r in rs])),
            frac_c2_closer=float(np.mean([r["c2_closer"] for r in rs])),
            bias_ss_by_tau=by_tau(rs, "bias_ss"), bias_c2_by_tau=by_tau(rs, "bias_c2"))
    return dict(t7=out)


# --- T10a -----------------------------------------------------------------------------------------
def _energy(th, p11, x):
    """E(<= x) = int_0^x P11 sin / int_0^pi P11 sin, P11 linear in theta, sin exact on a refined grid."""
    def part(hi):
        t = np.unique(np.concatenate([th[th < hi], np.linspace(0, hi, 20001)]))
        f = np.interp(t, th, p11)
        return np.trapezoid(f * np.sin(t), t)
    return part(x) / part(np.pi)


def t10a():
    from scipy.special import j0, j1
    import lidar_ms_cases as lc
    from nurture_oe.ssp import tamuice2016 as tamu
    rows = []
    wl = lc.TAMU_WAVELENGTH_UM
    for habit in lc.TAMU_HABITS:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            ds = tamu.read_block(habit, lc.TAMU_ROUGHNESS, wl)
        D, A = ds["dmax"].values, ds["projected_area"].values
        c_sca = ds["qext"].values * A * ds["ssa"].values
        a_D = np.sqrt(A / np.pi)                                    # um
        for a_um in (20.0, 50.0):
            th, mats, _, _ = lc.tamu_bulk(habit, a_um)
            w, _ = lc.exponential_weights(D, A, a_um)
            ws = w * c_sca / (w * c_sca).sum()
            Th = 532e-9 / (np.pi * a_um * 1e-6)                     # the case's lobe width (instrument lambda)
            ThD = wl / (np.pi * a_D)                                 # rad, per size (TAMU lambda)
            kaD = 2 * np.pi * a_D / wl
            row = dict(habit=habit, a_um=a_um, theta_rad=Th,
                       energy_weighted_theta_rad=float(np.sqrt((ws * ThD ** 2).sum())))
            for lab, x in (("theta", Th), ("2theta", 2 * Th), ("0p1", 0.1)):
                row[f"E_tamu_{lab}"] = float(_energy(th, mats["P11"], x))
                iso = (1 - np.cos(x)) / 2
                row[f"E_asm4_mono_{lab}"] = float(0.5 * (1 - np.exp(-(x / Th) ** 2)) + 0.5 * iso)
                row[f"E_asm4_poly_{lab}"] = float((ws * (0.5 * (1 - np.exp(-(x / ThD) ** 2)) + 0.5 * iso)).sum())
                row[f"E_diffraction_{lab}"] = float((ws * 0.5 * (1 - j0(kaD * x) ** 2 - j1(kaD * x) ** 2)).sum())
            rows.append(row)
            print("T10a", habit, a_um, {k: round(v, 3) for k, v in row.items() if k.startswith("E_")}, flush=True)
    _csv(OUT / "lidar_ms_m12c_t10a.csv", rows)
    return dict(t10a=rows)


# --- T15 ------------------------------------------------------------------------------------------
def hu_cubic(d):
    return 0.999 - 3.906 * d + 6.263 * d ** 2 - 3.554 * d ** 3


def closed(d):
    return ((1 - d) / (1 + d)) ** 2


def t15():
    rows = []
    for case, s, ok in loaded(("liquid", "liquid2")):
        b = 0.5 * (s["batches_0"] + s["batches_1"])[:, :, 0]     # (B, N, 3 orders, 2 pol), liquid class
        dr = case["grid"].dr[0]
        liq = case["optics"].alpha[0, :, 0] > 0
        i0 = int(np.argmax(liq))
        acc = lambda x: np.cumsum(x * dr, axis=-1)               # noqa: E731
        I_S = acc(b[:, :, 0, :].sum(-1))                         # (B, N)
        I_T = acc(b.sum(axis=(2, 3)))
        I_par, I_perp = acc(b[..., 0].sum(-1)), acc(b[..., 1].sum(-1))
        As_mc, As_se = _ratio_se(I_S, I_T)
        dacc, dacc_se = _ratio_se(I_perp, I_par)
        out = {}
        for key, cfg in (("c1", C1), ("c2", C2)):
            p = sim(case, cfg)
            par, perp = p.beta_par[0, :, 0], p.beta_perp[0, :, 0]
            out[key] = dict(dacc=np.cumsum(perp * dr) / np.cumsum(par * dr),
                            As=np.cumsum(p.beta_ss[0, :, 0] * dr) / np.cumsum((par + perp)[:par.size] * dr))
        for i in np.flatnonzero(ok & liq):
            d = float(dacc[i])
            row = dict(case=case["name"], bin=int(i), depth_m=float((i - i0 + 0.5) * dr[i]),
                       tau=float(case["tau_mid"][i]), range_top_m=float(case["meta"]["range_top_m"]),
                       alpha_km=float(case["meta"]["alpha_km"]), a_um=float(case["meta"]["a_um"]),
                       As_mc=float(As_mc[i]), As_mc_se=float(As_se[i]), dacc_mc=d, dacc_mc_se=float(dacc_se[i]),
                       As_hu_of_dacc_mc=float(hu_cubic(d)), As_closed_of_dacc_mc=float(closed(d)),
                       As_pvc=float(out["c2"]["As"][i]), dacc_c1=float(out["c1"]["dacc"][i]),
                       dacc_c2=float(out["c2"]["dacc"][i]))
            row["As_mc_minus_hu"] = row["As_mc"] - row["As_hu_of_dacc_mc"]
            row["As_mc_minus_closed"] = row["As_mc"] - row["As_closed_of_dacc_mc"]
            row["dacc_c1_minus_mc"] = row["dacc_c1"] - d
            row["dacc_c2_minus_mc"] = row["dacc_c2"] - d
            row["As_pvc_minus_mc"] = row["As_pvc"] - row["As_mc"]
            rows.append(row)
        print(f"T15 {case['name']}", flush=True)
    _csv(OUT / "lidar_ms_m12c_t15.csv", rows)
    keys = ("As_mc", "dacc_mc", "As_mc_minus_hu", "As_mc_minus_closed", "dacc_c1_minus_mc", "dacc_c2_minus_mc",
            "As_pvc_minus_mc")
    res = dict(n_bins=len(rows), n_cases=len({r["case"] for r in rows}),
               by_tau={k: by_tau(rows, k) for k in keys}, by_range={})
    for R in sorted({r["range_top_m"] for r in rows}):
        rs = [r for r in rows if r["range_top_m"] == R and r["tau"] > 2.0]
        res["by_range"][f"{R / 1000:.0f} km, tau 2-3"] = {k: float(np.median([r[k] for r in rs])) for k in keys}
    res["dacc_mc_max"] = float(np.max([r["dacc_mc"] for r in rows]))
    return dict(t15=res)


def main(argv):
    todo = argv or ["t1", "t3", "t4", "t7", "t10a", "t15"]
    path = OUT / "lidar_ms_m12c_analyses.json"
    js = json.loads(path.read_text()) if path.exists() else {}
    t0 = time.time()
    if "t1" in todo or "t3" in todo:
        js.update(t1_t3())
    for t, fn in (("t4", t4), ("t7", t7), ("t10a", t10a), ("t15", t15)):
        if t in todo:
            js.update(fn())
    path.write_text(json.dumps(js, indent=1, default=float))
    print(f"done in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main(sys.argv[1:])

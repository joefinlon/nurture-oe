"""M12c session A, step 3: the Dep10 gate (appendix C §C.4.5, T8 and T9; §C.2.9 Dep10).

T8  per-bin signed bias of total beta against `mc`, native (T_b before the field-of-view clip, as coded)
    and Dep10-paper (T_b after the clip), in the bins where native is >= 0. Bins: tau <= 3, converged under
    the amended rule 1 (60 m ice blocks, `lidar_ms_mcrun.evaluate`). Cached M12a runs only.
T9  `pvc` on grids of 15, 7.5, 3.75 and 1.875 m (each 15 m bin split into k equal sub-bins with the same
    optics), fine-grid total beta averaged back to the 15 m bins, coded and paper. No Monte Carlo.
T2  (`--t2`) `pvc+tdts` with coded and paper Dep10 against `mc`, beside `pvc`, where `tdts` runs (omega g
    >= 1/2): an analysis through the validation switch `pvc.variants`, whatever T8/T9 decide.

Pass rules, fixed before the numbers were looked at (the brief gives none; stated in the report):
T8  "overshoot" bin: native b_n >= 0 and paper b_p < -b_n - 2 se (paper lands below mc by more than native
    was above it, beyond two MC standard errors). T8 passes if (a) <= 5 % of the pooled native >= 0 bins
    overshoot and (b) in no case the mean of b_p over its native >= 0 bins is below minus the mean of b_n.
T9  per case, over the evaluated particulate bins: (i) the coded-paper gap shrinks with the grid, the max
    relative gap at 1.875 m being <= 1/4 of that at 15 m (first-order bookkeeping lag: 1/8 expected), or
    <= 0.05 % if the 15 m gap is below 0.05 %; and (ii) where the 15 m gap exceeds 0.05 %, the paper form's
    mean |error| at 15 m against the extrapolated limit L is smaller than the coded form's. L is the mean
    of the two Richardson limits 2 f(1.875) - f(3.75).

Writes docs/reports/lidar_ms_m12c_dep10.json and _t8.csv, _t9.csv.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
import lidar_ms_mcrun as mr  # noqa: E402
import lidar_ms_report as rp  # noqa: E402
import lidar_ms_validation as lv  # noqa: E402

from lidar_ms import RangeGrid, SolverConfig, simulate  # noqa: E402
from lidar_ms import pvc as pv  # noqa: E402

SETS = ("liquid", "liquid2", "ice_synthetic", "ice_tamu", "layered", "mixed")
CFG = SolverConfig(solver="pvc", closure="near_backscatter")
SPLITS = (1, 2, 4, 8)                     # 15, 7.5, 3.75, 1.875 m
GAP_FLOOR = 0.05                          # % : below this the coded-paper difference is not judged
OUT = REPO / "docs" / "reports"


def total(case, form, grid=None, optics=None):
    with pv.variants(dep10=form):
        return simulate(grid or case["grid"], case["instrument"], optics or case["optics"], CFG,
                        near=case["near"]).total[0]


def refine(case, k):
    """Grid and optics with each bin split into k equal sub-bins carrying the bin's optics."""
    g, o = case["grid"], case["optics"]
    r, dr = g.r[0], g.dr[0]
    off = (np.arange(k) + 0.5) / k - 0.5
    rf = (r[:, None] + dr[:, None] * off[None, :]).ravel()
    rep = lambda a: None if a is None else np.repeat(np.asarray(a), k, axis=1)   # noqa: E731
    of = o.replace(alpha=rep(o.alpha), omega=rep(o.omega), g=rep(o.g), a_eq=rep(o.a_eq), beta=rep(o.beta),
                   delta=rep(o.delta), near_index=rep(o.near_index))
    return RangeGrid(rf), of


def t9_case(case):
    N = case["grid"].r.shape[1]
    f = {}
    for form in ("coded", "paper"):
        for k in SPLITS:
            if k == 1:
                f[form, k] = total(case, form)
            else:
                gf, of = refine(case, k)
                f[form, k] = total(case, form, gf, of).reshape(N, k).mean(1)
    return f


def judge_t9(case, f, sel):
    rel = lambda a, b: 100 * np.abs(a - b)[sel] / b[sel]                       # noqa: E731
    gaps = {k: float(rel(f["coded", k], f["paper", k]).max()) for k in SPLITS}
    lim = {form: 2 * f[form, 8] - f[form, 4] for form in ("coded", "paper")}
    L = 0.5 * (lim["coded"] + lim["paper"])
    lim_gap = float(rel(lim["coded"], lim["paper"]).max())
    err = {form: rel(f[form, 1], L) for form in ("coded", "paper")}
    small = gaps[1] < GAP_FLOOR
    conv = gaps[8] <= (GAP_FLOOR if small else 0.25 * gaps[1])
    closer = True if small else bool(err["paper"].mean() < err["coded"].mean())
    return dict(case=case["name"], set=case["meta"].get("set"), n_bins=int(sel.sum()),
                gap15=gaps[1], gap7p5=gaps[2], gap3p75=gaps[4], gap1p875=gaps[8], limit_gap=lim_gap,
                err15_coded_mean=float(err["coded"].mean()), err15_paper_mean=float(err["paper"].mean()),
                err15_coded_max=float(err["coded"].max()), err15_paper_max=float(err["paper"].max()),
                paper_closer_bins=float(np.mean(err["paper"] <= err["coded"])),
                converges=bool(conv), paper_closer=bool(closer), passed=bool(conv and closer))


def t8_rows(case, s):
    ev = mr.evaluate(case, mr.summary_runs(s))
    mask = mr.eval_mask(case)
    conv = np.zeros(mask.size, bool)
    conv[mask] = ev["converged_bins"]
    mc = rp.mc_reference(s)
    nat, pap = total(case, "coded"), total(case, "paper")
    part = case["optics"].alpha[0, :, :-1].sum(-1) > 0
    rows = []
    for i in np.flatnonzero(mask & conv & part):
        m, se = mc["total"][i], mc["se_total"][i]
        rows.append(dict(case=case["name"], set=case["meta"].get("set"), bin=int(i), tau=float(case["tau_mid"][i]),
                         mc_se_pct=float(100 * se / m), bias_native_pct=float(100 * (nat[i] / m - 1)),
                         bias_paper_pct=float(100 * (pap[i] / m - 1))))
    return rows, part & mask


def judge_t8(rows):
    pos = [r for r in rows if r["bias_native_pct"] >= 0]
    for r in pos:
        r["overshoot"] = r["bias_paper_pct"] < -r["bias_native_pct"] - 2 * r["mc_se_pct"]
        r["moves_away"] = r["bias_paper_pct"] > r["bias_native_pct"] + 2 * r["mc_se_pct"]
    by_case = {}
    for r in pos:
        by_case.setdefault(r["case"], []).append(r)
    cases = []
    for name, rs in by_case.items():
        bn = np.array([r["bias_native_pct"] for r in rs])
        bp = np.array([r["bias_paper_pct"] for r in rs])
        cases.append(dict(case=name, n=len(rs), mean_native=float(bn.mean()), mean_paper=float(bp.mean()),
                          max_native=float(bn.max()), min_paper=float(bp.min()),
                          overshoot=int(sum(r["overshoot"] for r in rs)),
                          moves_away=int(sum(r["moves_away"] for r in rs)),
                          systematic=bool(bp.mean() < -bn.mean())))
    n_os = sum(r["overshoot"] for r in pos)
    frac = n_os / max(len(pos), 1)
    a, b = frac <= 0.05, not any(c["systematic"] for c in cases)
    neg = [r for r in rows if r["bias_native_pct"] < 0]
    return dict(n_bins=len(rows), n_native_ge0=len(pos), n_overshoot=int(n_os), overshoot_fraction=frac,
                n_moves_away=int(sum(r["moves_away"] for r in pos)),
                mean_native_ge0=float(np.mean([r["bias_native_pct"] for r in pos])) if pos else np.nan,
                mean_paper_on_native_ge0=float(np.mean([r["bias_paper_pct"] for r in pos])) if pos else np.nan,
                mean_native_lt0=float(np.mean([r["bias_native_pct"] for r in neg])) if neg else np.nan,
                mean_paper_on_native_lt0=float(np.mean([r["bias_paper_pct"] for r in neg])) if neg else np.nan,
                mean_abs_native=float(np.mean([abs(r["bias_native_pct"]) for r in rows])),
                mean_abs_paper=float(np.mean([abs(r["bias_paper_pct"]) for r in rows])),
                rule_a=bool(a), rule_b=bool(b), passed=bool(a and b), cases=cases)


def t2_rows(case, s):
    ev = mr.evaluate(case, mr.summary_runs(s))
    mask = mr.eval_mask(case)
    conv = np.zeros(mask.size, bool)
    conv[mask] = ev["converged_bins"]
    mc = rp.mc_reference(s)
    part = case["optics"].alpha[0, :, :-1].sum(-1) > 0
    out = {}
    for form in ("coded", "paper"):
        with pv.variants(dep10=form):
            for solver in ("pvc", "pvc+tdts"):
                try:
                    out[form, solver] = simulate(case["grid"], case["instrument"], case["optics"],
                                                 SolverConfig(solver=solver, closure="near_backscatter"),
                                                 near=case["near"]).total[0]
                except ValueError as e:
                    if "omega * g" not in str(e):
                        raise
                    return []
    rows = []
    for i in np.flatnonzero(mask & conv & part):
        m = mc["total"][i]
        r = dict(case=case["name"], set=case["meta"].get("set"), bin=int(i), tau=float(case["tau_mid"][i]),
                 mc_se_pct=float(100 * mc["se_total"][i] / m))
        for (form, solver), v in out.items():
            r[f"bias_{solver.replace('+', '_')}_{form}_pct"] = float(100 * (v[i] / m - 1))
        rows.append(r)
    return rows


def main_t2():
    rows = []
    for name in SETS:
        for case in lv.set_cases(name):
            case["meta"].setdefault("set", name)
            sf = mr.out_dir("lidar_ms_validation/summary") / f"{case['name']}_{case['key']}.npz"
            if sf.exists():
                z = np.load(sf, allow_pickle=True)
                rows += t2_rows(case, {k: z[k] for k in z.files})
    _csv(OUT / "lidar_ms_m12c_dep10_t2.csv", rows)
    keys = [k for k in rows[0] if k.startswith("bias_")]
    summ = {}
    for st in sorted({r["set"] for r in rows}) + ["all"]:
        rs = [r for r in rows if st == "all" or r["set"] == st]
        summ[st] = dict(n_bins=len(rs), n_cases=len({r["case"] for r in rs}),
                        **{f"mean_abs_{k[5:-4]}": float(np.mean([abs(r[k]) for r in rs])) for k in keys},
                        **{f"mean_{k[5:-4]}": float(np.mean([r[k] for r in rs])) for k in keys})
        inc_c = np.array([r["bias_pvc_tdts_coded_pct"] - r["bias_pvc_coded_pct"] for r in rs])
        inc_p = np.array([r["bias_pvc_tdts_paper_pct"] - r["bias_pvc_paper_pct"] for r in rs])
        summ[st]["tdts_increment_coded_minus_paper_max"] = float(np.max(np.abs(inc_c - inc_p)))
    path = OUT / "lidar_ms_m12c_dep10.json"
    js = json.loads(path.read_text()) if path.exists() else {}
    js["t2"] = summ
    path.write_text(json.dumps(js, indent=1, default=float))
    print(json.dumps(summ, indent=1))


def _csv(path, rows):
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def main():
    t8, t9 = [], []
    for name in SETS:
        for case in lv.set_cases(name):
            case["meta"].setdefault("set", name)
            sf = mr.out_dir("lidar_ms_validation/summary") / f"{case['name']}_{case['key']}.npz"
            if not sf.exists():
                continue
            z = np.load(sf, allow_pickle=True)
            rows, sel = t8_rows(case, {k: z[k] for k in z.files})
            t8 += rows
            r9 = judge_t9(case, t9_case(case), sel)
            t9.append(r9)
            print(f"{case['name']:28s} T8 bins {len(rows):3d}  T9 gap15 {r9['gap15']:.3f} % -> 1.875 m "
                  f"{r9['gap1p875']:.4f} %, limit gap {r9['limit_gap']:.4f} %, err15 coded/paper "
                  f"{r9['err15_coded_mean']:.3f}/{r9['err15_paper_mean']:.3f} %  {'ok' if r9['passed'] else 'FAIL'}",
                  flush=True)
    j8 = judge_t8(t8)
    j9 = dict(n_cases=len(t9), passed=bool(all(r["passed"] for r in t9)),
              failed=[r["case"] for r in t9 if not r["passed"]],
              n_judged=int(sum(r["gap15"] >= GAP_FLOOR for r in t9)))
    _csv(OUT / "lidar_ms_m12c_dep10_t8.csv", t8)
    _csv(OUT / "lidar_ms_m12c_dep10_t9.csv", t9)
    with open(OUT / "lidar_ms_m12c_dep10.json", "w") as f:
        json.dump(dict(t8=j8, t9=j9), f, indent=1, default=float)
    print(json.dumps({k: v for k, v in j8.items() if k != "cases"}, indent=1, default=float))
    print(json.dumps(j9, indent=1))


if __name__ == "__main__":
    main_t2() if "--t2" in sys.argv else main()

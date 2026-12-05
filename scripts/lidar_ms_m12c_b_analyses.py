"""M12c session B analyses of the new Monte Carlo runs (appendix C §C.4.5; runs: `lidar_ms_m12c_b.py`).

All case values are test values [D32]. `pvc` is native (Dep10 as coded, T9 failed in session A; closure C2,
the default). Units are those of the amended rule 1 [D33] (ice 60 m blocks aligned to each layer top, liquid
15 m bins); only converged units enter a statistic. Per-class `mc` values use the backscatter-class split
(every session-B run has it). Nothing here selects a parameter of F(x) [D34]; bit-2 thresholds are test values.

t6    `pvc` and `pvc+tdts` against `mc` by class on units (layered/mixed with TAMU 8_columns ice, and the
      liquid-over-ice extension, tau_liq 0.3/1.05/1.95, synthetic and 8_columns ice).
      T13 decomposition (§C.2.2 mechanism) for every ice unit with liquid on its path or in its bins: `mc`
      light (all classes, last-collision tallies) is split into *narrow-only* (never scattered by liquid before
      the backscattering collision) and *touched* (scattered by liquid at least once). Narrow-only light is,
      to within the cosine of forward-scattering angles, the light of the same profile with liquid replaced by
      a pure absorber, i.e. the liquid-free profile attenuated by exp(-2 tau_liq) (tau_liq: one-way liquid
      optical depth to the apparent range, averaged over the bin). The `pvc` counterpart of narrow-only light
      is therefore pvc(liquid removed) x <exp(-2 tau_liq)>, and of touched light pvc(full) - that. If the
      §C.2.2 reading is right, `pvc` is close to `mc` on narrow-only light (about its single-layer ice bias)
      and far below it on touched light.
      Flag bit 2 (LOBE_SCALE_PATH) at lobe_path_tau_min test values TAU_MIN (report only; threshold [O43]).
      The bit-identity check of the recomputed M12a lay_liq_over_ice levels (T13 tally added).
t9x   T9 (Dep10 Delta-r convergence, rule of session A) on the new layered/mixed cases, report only.
t10b  polydisperse Asm4 fixture against the synthetic (monodisperse) fixture and TAMU 8_columns, same (alpha,
      a): unit bias of total beta (split-independent) and of the ice class. Rule fixed before the numbers:
      per tau cell, x = (poly - synthetic) / (TAMU - synthetic) on the mean total-beta unit bias; the mean of
      x over the cells with all three present (unit-weighted) < 0.5 => "near synthetic: crystal optics";
      >= 0.5 => "near TAMU: dispersion".
t11   TAMU with the backscatter split (8_columns and plate, a = 20 um, alpha = 0.3, 1, 3 km-1; the other 12
      TAMU cases as a supplement): multiple-scattering enhancement of the particulate (ice) and molecular
      classes, eta_p = beta_p / beta_p,ss and eta_m = beta_m / beta_m,ss (attenuated single scattering), per
      60 m block, for `mc` and `pvc`. An HSRL beta_p row is beta_m (S_tot/S_mol - 1), so multiple scattering
      biases it by eta_p/eta_m (single-scatter F) and `pvc` leaves eta_p,pvc/eta_m,pvc / (eta_p/eta_m)_mc - 1
      ([O33]). T7 redone with the backscatter split: single-scatter delta_j and C2 against `mc` delta of the
      ice class, converged bins.

Usage: python scripts/lidar_ms_m12c_b_analyses.py [t6 t9x t10b t11]  (default: all available)
Writes docs/reports/lidar_ms_m12c_b_analyses.json, lidar_ms_m12c_b_<t>.csv, lidar_ms_m12c_b_t6.md.
"""
from __future__ import annotations

import csv
import json
import sys
import warnings
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
import lidar_ms_m12c_b as cb  # noqa: E402
import lidar_ms_mcrun as mr  # noqa: E402
import lidar_ms_report as rp  # noqa: E402

from lidar_ms import SolverConfig, simulate  # noqa: E402

OUT = REPO / "docs" / "reports"
TAU = ((0.0, 0.5), (0.5, 1.0), (1.0, 2.0), (2.0, 3.0))
C2 = SolverConfig(solver="pvc", closure="near_backscatter")
TDTS = SolverConfig(solver="pvc+tdts", closure="near_backscatter")
SINGLE = SolverConfig(solver="single", closure="near_backscatter")
TAU_MIN = (0.01, 0.03, 0.1, 0.3, 1.0)          # lobe_path_tau_min test values (not a proposal) [O43]
BIT2 = 2


def _csv(path, rows):
    if not rows:
        return
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def sim(case, cfg, optics=None):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return simulate(case["grid"], case["instrument"], optics or case["optics"], cfg, near=case["near"])


def try_sim(case, cfg, optics=None):
    try:
        return sim(case, cfg, optics), None
    except ValueError as e:
        return None, str(e)


def loaded(set_names):
    for name in set_names:
        for case in cb.set_cases(name):
            s = cb.summary(case)
            if s is None:
                continue
            ev = mr.evaluate(case, mr.summary_runs(s))
            yield name, case, s, ev


def cell(tau):
    for lo, hi in TAU:
        if lo < tau <= hi:
            return f"{lo}-{hi}"
    return None


def stats(v):
    v = np.asarray([x for x in v if x is not None and np.isfinite(x)], float)
    return dict(n=int(v.size), mean=float(v.mean()) if v.size else None,
                sd=float(v.std(ddof=1)) if v.size > 1 else None)


def grouped(rows, keys, val, extra=()):
    out = {}
    for r in rows:
        if r.get("cell") is None:
            continue
        k = tuple(r[x] for x in keys) + (r["cell"],)
        out.setdefault(k, []).append(r)
    res = []
    for k, rr in out.items():
        d = dict(zip(keys + ("cell",), k), n_units=len(rr), n_cases=len({r["case"] for r in rr}),
                 n_bins=int(sum(r["n_bins"] for r in rr)))
        for v in (val,) + tuple(extra):
            d[v] = stats([r.get(v) for r in rr])
        res.append(d)
    return sorted(res, key=lambda d: tuple(str(d[x]) for x in keys + ("cell",)))


def unit_sum(arr_b, bins, dr):
    """arr_b: (B, N) -> per-batch unit totals (B,) of arr x dr over the unit's bins."""
    return (arr_b[:, bins] * dr[bins]).sum(1)


def liquid_t2(case):
    """Per bin: <exp(-2 tau_liq(r))> over the bin, tau_liq the one-way liquid optical depth along range."""
    o, g = case["optics"], case["grid"]
    al = np.asarray(o.alpha)[0][:, [j for j, k in enumerate(o.kinds) if k == "liquid"]].sum(-1)
    dr = np.asarray(g.dr[0])
    before = np.concatenate([[0.0], np.cumsum(al * dr)[:-1]])
    s = (np.arange(64) + 0.5) / 64
    tau = before[:, None] + al[:, None] * dr[:, None] * s[None, :]
    return np.exp(-2 * tau).mean(1)


def regime(case, kind):
    m = case["meta"]
    ice = "8_columns" if m.get("ice", "synthetic") != "synthetic" else "synthetic"
    nm = case["name"]
    if nm.startswith("mix_"):
        return f"{kind} in mixed bins {m['ratio']}, {ice}"
    if nm.startswith("lay_ice_over_liq"):
        return f"{'ice over liquid' if kind == 'ice' else 'liquid under ice'}, {ice}"
    lt = m.get("liquid_tau")
    return f"{'ice under' if kind == 'ice' else 'liquid over ice,'} liquid tau {lt:.2f}, {ice}" if kind == "ice" \
        else f"liquid (tau {lt:.2f}) over ice, {ice}"


# --- T6 -------------------------------------------------------------------------------------------------
def t6():
    rows, decomp, flags_rows, ident = [], [], [], []
    for name, case, s, ev in loaded(("t6a", "t6b")):
        o = case["optics"]
        dr = np.asarray(case["grid"].dr[0])
        mc = rp.mc_reference(s)
        p2 = sim(case, C2)
        pt, why = try_sim(case, TDTS)
        liq = [j for j, k in enumerate(o.kinds) if k == "liquid"]
        oi = o
        for j in liq:
            a = np.array(oi.alpha)
            b = np.array(oi.beta)
            a[..., j] = 0.0
            b[..., j] = 0.0
            oi = oi.replace(alpha=a, beta=b)
        p2i = sim(case, C2, oi)
        pti, _ = try_sim(case, TDTS, oi)
        t2 = liquid_t2(case)
        fl = {x: (sim(case, SolverConfig(solver="pvc", closure="near_backscatter", lobe_path_tau_min=x)).flags[0]
                  >> BIT2) & 1 for x in TAU_MIN}
        # mc tallies, both runs averaged (as rp.mc_reference)
        last = 0.5 * (s["batches_0"] + s["batches_1"])                      # (B, N, J, 3, 2)
        tch = 0.5 * (s["touched_0"] + s["touched_1"]) if "touched_0" in s else np.zeros_like(last)
        # T13 decomposition on the ice collision class j only: `touched` counts paths scattered by liquid
        # *before* the backscattering collision, so liquid's own backscatter is narrow-only and has no
        # counterpart in pvc(liquid removed)
        for u, conv in zip(ev["units"], ev["unit"]["converged"]):
            j, bins = int(u["cls"]), np.asarray(u["bins"])
            kind = o.kinds[j]
            tau = float(case["tau_mid"][bins].mean())
            m_b = unit_sum(mc["cls_b"][:, :, j], bins, dr)
            m = float(m_b.mean())
            se = float(m_b.std(ddof=1) / np.sqrt(m_b.size))
            v2 = float((p2.total_by_class[0, bins, j] * dr[bins]).sum())
            vt = float((pt.total_by_class[0, bins, j] * dr[bins]).sum()) if pt is not None else np.nan
            row = dict(case=case["name"], key=case["key"], part=case["meta"].get("t6"), ice=case["meta"]["ice"],
                       liquid_tau=case["meta"].get("liquid_tau"), regime=regime(case, kind), cls=j, kind=kind,
                       bins=f"{bins[0]}-{bins[-1]}", n_bins=int(bins.size), tau=tau, cell=cell(tau),
                       converged=bool(conv), mc=m, mc_se_pct=100 * se / m if m > 0 else np.nan,
                       bias_pvc=100 * (v2 / m - 1) if m > 0 else np.nan,
                       bias_tdts=100 * (vt / m - 1) if m > 0 else np.nan, tdts_note=why or "")
            for x in TAU_MIN:
                row[f"bit2_{x:g}"] = bool(fl[x][bins].any())
            # touched share of the class's own (last-collision) light
            own = unit_sum(last[:, :, j].sum(axis=(2, 3)), bins, dr).mean()
            row["touched_share_cls"] = float(unit_sum(tch[:, :, j].sum(axis=(2, 3)), bins, dr).mean() / own) \
                if own > 0 else np.nan
            rows.append(row)
            if kind == "ice" and liq and np.any(np.asarray(o.alpha)[0][: bins[-1] + 1][:, liq] > 0) and conv:
                tl = unit_sum(last[:, :, j].sum(axis=(2, 3)), bins, dr)
                tc = unit_sum(tch[:, :, j].sum(axis=(2, 3)), bins, dr)
                nw = tl - tc
                pf = float((p2.total_by_class[0, bins, j] * dr[bins]).sum())
                pn = float((p2i.total_by_class[0, bins, j] * t2[bins] * dr[bins]).sum())
                # narrow-only ice-collision light has no liquid event, so it sits in the ice backscatter class
                # too; the rest of that class (bk - narrow) is the liquid-touched light whose last large-angle
                # event is ice, the counterpart of pvc's touched ice light (liquid-backscattered light forward-
                # scattered by ice on return is touched in the last-collision split but liquid in both pvc and bk)
                tw = m_b - nw
                d = dict(case=case["name"], ice=case["meta"]["ice"], liquid_tau=case["meta"].get("liquid_tau"),
                         regime=row["regime"], bins=row["bins"], n_bins=row["n_bins"], tau=tau, cell=cell(tau),
                         touched_share=float(tc.mean() / tl.mean()),
                         touched_share_se=float(np.std(tc / tl, ddof=1) / np.sqrt(tl.size)),
                         touched_share_bk=float(tw.mean() / m),
                         bias_bk_pvc=row["bias_pvc"],
                         bias_narrow_pvc=100 * (pn / nw.mean() - 1),
                         narrow_se_pct=100 * float(nw.std(ddof=1) / np.sqrt(nw.size) / nw.mean()),
                         ratio_touched_pvc=(v2 - pn) / tw.mean() if tw.mean() > 0 else np.nan,
                         # additive split of the bias (points of mc, bk split): narrow part + touched part
                         pts_narrow_pvc=100 * (pn - nw.mean()) / m,
                         pts_touched_pvc=100 * ((v2 - pn) - tw.mean()) / m,
                         touched_bk_se_pct=100 * float(tw.std(ddof=1) / np.sqrt(tw.size) / abs(tw.mean())))
                if pt is not None and pti is not None:
                    tn = float((pti.total_by_class[0, bins, j] * t2[bins] * dr[bins]).sum())
                    d.update(bias_bk_tdts=row["bias_tdts"], bias_narrow_tdts=100 * (tn / nw.mean() - 1),
                             ratio_touched_tdts=(vt - tn) / tw.mean() if tw.mean() > 0 else np.nan,
                             pts_narrow_tdts=100 * (tn - nw.mean()) / m,
                             pts_touched_tdts=100 * ((vt - tn) - tw.mean()) / m)
                decomp.append(d)
        for x in TAU_MIN:
            msk = mr.eval_mask(case)
            flags_rows.append(dict(case=case["name"], tau_min=x, frac_eval_bins_flagged=float(fl[x][msk].mean()),
                                   first_flagged_tau=float(case["tau_mid"][np.flatnonzero(fl[x])[0]])
                                   if fl[x].any() else None))
        if case["name"] == "lay_liq_over_ice":
            d = mr.out_dir(f"lidar_ms_validation/runs/{case['name']}_{case['key']}")
            for f in sorted(d.glob("*_x*.npz")):
                z = np.load(f)
                ident.append(dict(file=f.name, identical=bool(int(z["identical_to_cache"])),
                                  differing=str(z["differing_keys"])))
        print(f"T6 {case['name']}: units {int(ev['unit']['converged'].sum())}/{len(ev['units'])}"
              f"{'' if pt is not None else ' (tdts: ' + why + ')'}", flush=True)
    _csv(OUT / "lidar_ms_m12c_b_t6.csv", rows)
    _csv(OUT / "lidar_ms_m12c_b_t6_touched.csv", decomp)
    _csv(OUT / "lidar_ms_m12c_b_t6_bit2.csv", flags_rows)
    conv = [r for r in rows if r["converged"]]
    by = grouped(conv, ("regime",), "bias_pvc", ("bias_tdts", "touched_share_cls"))
    by_dec = grouped(decomp, ("regime",), "bias_narrow_pvc",
                     ("bias_bk_pvc", "ratio_touched_pvc", "touched_share", "touched_share_bk", "bias_narrow_tdts",
                      "ratio_touched_tdts", "bias_bk_tdts", "pts_narrow_pvc", "pts_touched_pvc",
                      "pts_narrow_tdts", "pts_touched_tdts"))
    bit2 = []
    for x in TAU_MIN:
        for reg in sorted({r["regime"] for r in conv}):
            rr = [r for r in conv if r["regime"] == reg]
            f = [r for r in rr if r[f"bit2_{x:g}"]]
            nf = [r for r in rr if not r[f"bit2_{x:g}"]]
            bit2.append(dict(tau_min=x, regime=reg, n_units=len(rr), n_flagged=len(f),
                             bias_flagged=stats([r["bias_pvc"] for r in f]),
                             bias_unflagged=stats([r["bias_pvc"] for r in nf])))
    out = dict(units=len(rows), converged=len(conv), cases=sorted({r["case"] for r in rows}),
               unconverged_by_case={c: sum(1 for r in rows if r["case"] == c and not r["converged"])
                                    for c in sorted({r["case"] for r in rows})},
               by_regime=by, touched=by_dec, bit2=bit2, bit2_cases=flags_rows, bit_identity=ident)
    (OUT / "lidar_ms_m12c_b_t6.md").write_text(t6_markdown(out))
    return dict(t6=out)


def _fmt(st, p=1):
    if not st or st["n"] == 0:
        return "—"
    return f"{st['mean']:+.{p}f}" + (f" ({st['sd']:.{p}f})" if st["sd"] is not None else "")


def t6_markdown(o):
    L = ["# M12c session B — T6 tables", "", "Test values throughout [D32]. `pvc` native (C2, Dep10 coded) and "
         "`pvc+tdts` against `mc` (backscatter-class split) on converged units; mean (s.d.) in %, units / cases.",
         "", "## By class and regime", "", "| Regime | τ cell | units/cases | `pvc` | `pvc+tdts` | touched share of class |",
         "|---|---|---|---|---|---|"]
    for d in o["by_regime"]:
        L.append(f"| {d['regime']} | {d['cell']} | {d['n_units']}/{d['n_cases']} | {_fmt(d['bias_pvc'])} | "
                 f"{_fmt(d['bias_tdts'])} | {_fmt(d['touched_share_cls'], 3)} |")
    L += ["", "## T13 decomposition of ice units (ice collision class)", "",
          "`mc` narrow-only = ice-collision light (last-collision tally) never scattered by liquid before that "
          "collision; it has no liquid event, so it is also part of the ice backscatter class. `mc` touched (bk) = "
          "ice backscatter class − narrow-only: liquid-touched light whose last large-angle event is ice. "
          "(The touched share in the last-collision split is larger: it also holds liquid-backscattered light "
          "forward-scattered by ice on the way back, which `pvc` and the backscatter split book as liquid.) "
          "`pvc` narrow = ice class of `pvc` on the profile with liquid removed × ⟨e^(−2τ_liq)⟩ over the bin; "
          "`pvc` touched = ice class of `pvc` on the full profile − `pvc` narrow. The ice-class bias (bk) splits "
          "additively into a narrow part and a touched part, both in points of `mc` (the CSV also has the narrow "
          "bias relative to narrow-only light and the ratio `pvc` touched / `mc` touched).", "",
          "| Regime | τ cell | units | touched share (last coll.) | touched share (bk) | `pvc` ice bias | "
          "= narrow pts | + touched pts | `tdts` ice bias | = narrow pts | + touched pts |",
          "|---|---|---|---|---|---|---|---|---|---|---|"]
    for d in o["touched"]:
        L.append(f"| {d['regime']} | {d['cell']} | {d['n_units']} | {_fmt(d['touched_share'], 3)} | "
                 f"{_fmt(d['touched_share_bk'], 3)} | {_fmt(d['bias_bk_pvc'])} | {_fmt(d['pts_narrow_pvc'])} | "
                 f"{_fmt(d['pts_touched_pvc'])} | {_fmt(d['bias_bk_tdts'])} | {_fmt(d['pts_narrow_tdts'])} | "
                 f"{_fmt(d['pts_touched_tdts'])} |")
    L += ["", "## Flag bit 2 at test values of `lobe_path_tau_min` (report only, `[O43]`)", "",
          "| τ_min | Regime | flagged / units | bias flagged | bias unflagged |", "|---|---|---|---|---|"]
    for d in o["bit2"]:
        L.append(f"| {d['tau_min']:g} | {d['regime']} | {d['n_flagged']}/{d['n_units']} | "
                 f"{_fmt(d['bias_flagged'])} | {_fmt(d['bias_unflagged'])} |")
    if o["bit_identity"]:
        n = sum(d["identical"] for d in o["bit_identity"])
        L += ["", f"Recomputed M12a `lay_liq_over_ice` levels (T13 tally added): {n}/{len(o['bit_identity'])} "
              "bit-identical in every shared tally."]
    return "\n".join(L) + "\n"


# --- T9 on the new cases ----------------------------------------------------------------------------------
def t9x():
    import lidar_ms_m12c_dep10 as dp
    rows = []
    for name, case, s, ev in loaded(("t6a", "t6b")):
        mask = mr.eval_mask(case)
        sel = np.zeros(mask.size, bool)
        sel[mask] = ev["converged_bins"]
        r = dp.judge_t9(case, dp.t9_case(case), sel)
        r["set"] = name
        rows.append(r)
        print(f"T9x {case['name']}: gap15 {r['gap15']:.3f} -> {r['gap1p875']:.4f} %, err15 coded/paper "
              f"{r['err15_coded_mean']:.3f}/{r['err15_paper_mean']:.3f}  {'ok' if r['passed'] else 'FAIL'}", flush=True)
    _csv(OUT / "lidar_ms_m12c_b_t9x.csv", rows)
    return dict(t9x=dict(n_cases=len(rows), n_judged=int(sum(r["gap15"] >= dp.GAP_FLOOR for r in rows)),
                         failed=[r["case"] for r in rows if not r["passed"]], rows=rows))


# --- T10b -----------------------------------------------------------------------------------------------
def _ice_units(case, s, ev, split_cls=True):
    """Per converged ice unit: tau, bias of `pvc` total beta and of the ice class (split of the summary)."""
    o = case["optics"]
    dr = np.asarray(case["grid"].dr[0])
    mc = rp.mc_reference(s)
    p = sim(case, C2)
    out = []
    for u, conv in zip(ev["units"], ev["unit"]["converged"]):
        j, bins = int(u["cls"]), np.asarray(u["bins"])
        if o.kinds[j] != "ice" or not conv:
            continue
        mt = unit_sum(mc["tot_b"], bins, dr).mean()
        mj = unit_sum(mc["cls_b"][:, :, j], bins, dr).mean()
        tau = float(case["tau_mid"][bins].mean())
        out.append(dict(case=case["name"], tau=tau, cell=cell(tau), n_bins=int(bins.size), split=mc["split"],
                        bias_total=100 * (float((p.total[0, bins] * dr[bins]).sum()) / mt - 1),
                        bias_ice=100 * (float((p.total_by_class[0, bins, j] * dr[bins]).sum()) / mj - 1)))
    return out


def _m12a(case):
    f = mr.out_dir("lidar_ms_validation/summary") / f"{case['name']}_{case['key']}.npz"
    z = np.load(f, allow_pickle=True)
    s = {k: z[k] for k in z.files}
    return s, mr.evaluate(case, mr.summary_runs(s))


def t10b():
    import lidar_ms_cases as lc
    rows = []
    for name, case, s, ev in loaded(("t10b",)):
        al, a = case["meta"]["alpha_km"], case["meta"]["a_um"]
        for src, c in (("poly", case), ("synthetic", lc.ice_case(al, a)), ("tamu_8_columns", lc.ice_case(al, a, "8_columns"))):
            if src == "poly":
                ss, ee = s, ev
            elif src == "tamu_8_columns" and cb.summary(cb.tamu_bk("8_columns", al, a)) is not None:
                cc = cb.tamu_bk("8_columns", al, a)
                ss = cb.summary(cc)
                ee = mr.evaluate(cc, mr.summary_runs(ss))
            else:
                ss, ee = _m12a(c)
            for r in _ice_units(c, ss, ee):
                rows.append(dict(r, source=src, alpha_km=al, a_um=a))
        print(f"T10b {case['name']}", flush=True)
    _csv(OUT / "lidar_ms_m12c_b_t10b.csv", rows)
    tab = grouped(rows, ("a_um", "alpha_km", "source"), "bias_total", ("bias_ice",))
    xs, ws = [], []
    for a in (20, 50):
        for al in (0.3, 1):
            for lo, hi in TAU:
                c = f"{lo}-{hi}"
                g = {d["source"]: d["bias_total"]["mean"] for d in tab if d["a_um"] == a and d["alpha_km"] == al
                     and d["cell"] == c}
                n = [d["n_units"] for d in tab if d["a_um"] == a and d["alpha_km"] == al and d["cell"] == c
                     and d["source"] == "poly"]
                if all(g.get(k) is not None for k in ("poly", "synthetic", "tamu_8_columns")) and \
                        abs(g["tamu_8_columns"] - g["synthetic"]) > 0.5:
                    xs.append((g["poly"] - g["synthetic"]) / (g["tamu_8_columns"] - g["synthetic"]))
                    ws.append(n[0])
    x = float(np.average(xs, weights=ws)) if xs else None
    verdict = None if x is None else ("near synthetic: crystal optics" if x < 0.5 else "near TAMU: dispersion")
    return dict(t10b=dict(table=tab, x_cells=xs, x_weights=ws, x_mean=x, verdict=verdict,
                          rule="x = (poly - synthetic)/(TAMU - synthetic) on mean total-beta unit bias per tau cell "
                               "(cells with |TAMU - synthetic| > 0.5 points), unit-weighted mean; < 0.5 => crystal optics"))


# --- T11 and T7 with the backscatter split ----------------------------------------------------------------
def t11():
    rows, t7 = [], []
    for name, case, s, ev in loaded(("t11", "tamu12")):
        o = case["optics"]
        dr = np.asarray(case["grid"].dr[0])
        mc = rp.mc_reference(s)
        p = sim(case, C2)
        ss = sim(case, SINGLE)
        jm = o.kinds.index("molecular")
        conv_bins = np.zeros(mr.eval_mask(case).size, bool)
        conv_bins[mr.eval_mask(case)] = ev["converged_bins"]
        for u, conv in zip(ev["units"], ev["unit"]["converged"]):
            j, bins = int(u["cls"]), np.asarray(u["bins"])
            if o.kinds[j] != "ice":
                continue
            mp_b = unit_sum(mc["cls_b"][:, :, j], bins, dr)
            mm_b = unit_sum(mc["cls_b"][:, :, jm], bins, dr)
            sp = float((ss.total_by_class[0, bins, j] * dr[bins]).sum())
            sm = float((ss.total_by_class[0, bins, jm] * dr[bins]).sum())
            pp = float((p.total_by_class[0, bins, j] * dr[bins]).sum())
            pm = float((p.total_by_class[0, bins, jm] * dr[bins]).sum())
            r_b = (mp_b / sp) / (mm_b / sm)
            tau = float(case["tau_mid"][bins].mean())
            eta_p, eta_m = float(mp_b.mean() / sp), float(mm_b.mean() / sm)
            r_mc = eta_p / eta_m
            rows.append(dict(case=case["name"], set=name, habit=case["meta"]["table"], alpha_km=case["meta"]["alpha_km"],
                             a_um=case["meta"]["a_um"], bins=f"{bins[0]}-{bins[-1]}", n_bins=int(bins.size), tau=tau,
                             cell=cell(tau), converged=bool(conv), eta_p_mc=eta_p, eta_m_mc=eta_m,
                             ratio_mc=r_mc, ratio_mc_se=float(r_b.std(ddof=1) / np.sqrt(r_b.size)),
                             eta_p_pvc=pp / sp, eta_m_pvc=pm / sm, ratio_pvc=(pp / sp) / (pm / sm),
                             betap_bias_single_pct=100 * (r_mc - 1),
                             betap_bias_pvc_pct=100 * (((pp / sp) / (pm / sm)) / r_mc - 1),
                             ice_bias_pvc_pct=100 * (pp / mp_b.mean() - 1),
                             mol_bias_pvc_pct=100 * (pm / mm_b.mean() - 1)))
        for i in np.flatnonzero(conv_bins & (np.asarray(o.alpha)[0, :, 0] > 0)):
            d_mc = float(mc["delta"][i, 0])
            if not np.isfinite(d_mc):
                continue
            d_ss = float(o.delta[0, i, 0])
            d_c2 = float(p.beta_perp[0, i, 0] / p.beta_par[0, i, 0])
            t7.append(dict(case=case["name"], set=name, habit=case["meta"]["table"], bin=int(i),
                           tau=float(case["tau_mid"][i]), cell=cell(float(case["tau_mid"][i])), delta_mc=d_mc,
                           delta_mc_se=float(mc["se_delta"][i, 0]), delta_ss=d_ss, delta_c2=d_c2,
                           bias_ss=d_ss - d_mc, bias_c2=d_c2 - d_mc, c2_closer=abs(d_c2 - d_mc) < abs(d_ss - d_mc)))
        print(f"T11 {case['name']}", flush=True)
    _csv(OUT / "lidar_ms_m12c_b_t11.csv", rows)
    _csv(OUT / "lidar_ms_m12c_b_t7.csv", t7)
    conv = [r for r in rows if r["converged"]]
    val = ("betap_bias_pvc_pct", ("betap_bias_single_pct", "eta_p_mc", "eta_m_mc", "ice_bias_pvc_pct", "mol_bias_pvc_pct"))
    t7s = {}
    for st in ("t11", "all"):
        rr = [r for r in t7 if st == "all" or r["set"] == st]
        if rr:
            t7s[st] = dict(n=len(rr), n_cases=len({r["case"] for r in rr}),
                           mean_bias_ss=float(np.mean([r["bias_ss"] for r in rr])),
                           mean_bias_c2=float(np.mean([r["bias_c2"] for r in rr])),
                           mean_abs_bias_ss=float(np.mean([abs(r["bias_ss"]) for r in rr])),
                           mean_abs_bias_c2=float(np.mean([abs(r["bias_c2"]) for r in rr])),
                           max_abs_bias_ss=float(np.max([abs(r["bias_ss"]) for r in rr])),
                           max_abs_bias_c2=float(np.max([abs(r["bias_c2"]) for r in rr])),
                           frac_c2_closer=float(np.mean([r["c2_closer"] for r in rr])),
                           by_cell=grouped([dict(r, n_bins=1) for r in rr], (), "bias_ss", ("bias_c2",)))
    return dict(t11=dict(units=len(rows), converged=len(conv),
                         t11_by_habit=grouped([r for r in conv if r["set"] == "t11"], ("habit",), val[0], val[1]),
                         all_by_habit_a=grouped(conv, ("habit", "a_um"), val[0], val[1]),
                         t7=t7s))


FUNCS = dict(t6=t6, t9x=t9x, t10b=t10b, t11=t11)


def main(argv):
    names = argv or list(FUNCS)
    f = OUT / "lidar_ms_m12c_b_analyses.json"
    res = json.loads(f.read_text()) if f.exists() else {}
    for n in names:
        res.update(FUNCS[n]())
        f.write_text(json.dumps(res, indent=1, default=lambda x: x.item() if hasattr(x, "item") else str(x)))
    print("written", f)


if __name__ == "__main__":
    main(sys.argv[1:])

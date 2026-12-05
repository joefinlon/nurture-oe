"""M12c session A, step 6: the S_MS sizing table for beta-hat regenerated on the acceptance units.

Appendix C §C.6.5 (first sizing, provisional) and §C.4.5 session-A task 5. The bias of `pvc` native (Dep10 as
coded: T9 failed, so nothing switched) against `mc`, by class, is taken over the units of the amended rule 1
[D33]: ice classes on 60 m blocks aligned to each layer top, liquid on 15 m bins; unit value = sum over the
unit's bins of beta_class * dr (the two epsilon runs averaged; backscatter-class split where the summary has
it, else the last-collision split, as in M12a); only converged units; tau cell from the mean tau_mid of the
unit's bins. Each cell reports mean (s.d.) over units, and the numbers of units, cases and 15 m bins.

Writes docs/reports/lidar_ms_m12c_sms.{json,csv,md}.

Session B (`--session-b`, M12c B step 4): the same table with the rows the session-B runs add or change, written
to docs/reports/lidar_ms_m12c_sms_b.{json,csv,md}. Changed: the 18 TAMU single-layer ice cases on the
backscatter-class split (re-run, Joe 2026-12-04; A's rows used the last-collision split) and M12a's
lay_liq_over_ice (re-run with the T13 tally; same split). Added: the T6 cases (TAMU 8_columns layered and mixed;
the liquid-over-ice extension at liquid tau 0.3 and 1.95, synthetic and 8_columns ice) and the T10b polydisperse
fixture (a test fixture, listed for T10b, not an M row). Unchanged rows come from the M12a summaries as in A.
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
import lidar_ms_mcrun as mr  # noqa: E402
import lidar_ms_report as rp  # noqa: E402
import lidar_ms_validation as lv  # noqa: E402

from lidar_ms import SolverConfig, simulate  # noqa: E402

OUT = REPO / "docs" / "reports"
TAU = ((0.0, 0.5), (0.5, 1.0), (1.0, 2.0), (2.0, 3.0))
SETS = ("liquid", "liquid2", "ice_synthetic", "ice_tamu", "layered", "mixed")


def regime(case, kind):
    st, nm, meta = case["meta"].get("set"), case["name"], case["meta"]
    if st == "liquid":
        return "Liquid, single layer"
    if st == "ice":
        tab = str(meta.get("table", "synthetic"))
        return "Ice, synthetic (Asm4-conforming)" if "synthetic" in nm else f"Ice, TAMU {tab.replace('tamu_', '')}"
    if nm == "lay_liq_over_ice":
        return "Ice under thin liquid (layered)" if kind == "ice" else "Liquid over ice (layered)"
    if nm == "lay_ice_over_liq":
        return "Liquid under ice (layered)" if kind == "liquid" else "Ice over liquid (layered)"
    if nm == "lay_two_liquid":
        return "Two liquid layers (layered)"
    if st == "mixed":
        return f"{kind.capitalize()} in mixed bins"
    return f"{st} {kind}"


def units_of(case, s, regime_fn=None):
    ev = mr.evaluate(case, mr.summary_runs(s))
    mc = rp.mc_reference(s)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        p = simulate(case["grid"], case["instrument"], case["optics"],
                     SolverConfig(solver="pvc", closure="near_backscatter"), near=case["near"])
    dr = case["grid"].dr[0]
    rows = []
    for u, conv in zip(ev["units"], ev["unit"]["converged"]):
        j, b = int(u["cls"]), np.asarray(u["bins"])
        kind = case["optics"].kinds[j]
        m_b = (mc["cls_b"][:, b, j] * dr[b]).sum(1)
        m = float(m_b.mean())
        v = float((p.total_by_class[0, b, j] * dr[b]).sum())
        rows.append(dict(case=case["name"], set=case["meta"].get("set"), regime=(regime_fn or regime)(case, kind),
                         cls=j, kind=kind,
                         bins=f"{b[0]}-{b[-1]}", n_bins=int(b.size), tau=float(case["tau_mid"][b].mean()),
                         converged=bool(conv), split=mc["split"], mc=m,
                         mc_se_pct=float(100 * m_b.std(ddof=1) / np.sqrt(m_b.size) / m),
                         bias_pct=float(100 * (v / m - 1))))
    return rows


def table(rows):
    out = {}
    for reg in dict.fromkeys(r["regime"] for r in rows):
        rr = [r for r in rows if r["regime"] == reg and r["converged"]]
        cells = {}
        for lo, hi in TAU:
            c = [r for r in rr if lo < r["tau"] <= hi]
            b = np.array([r["bias_pct"] for r in c])
            cells[f"{lo}-{hi}"] = dict(n_units=len(c), n_cases=len({r["case"] for r in c}),
                                       n_bins=int(sum(r["n_bins"] for r in c)),
                                       mean=float(b.mean()) if b.size else None,
                                       sd=float(b.std(ddof=1)) if b.size > 1 else None,
                                       min=float(b.min()) if b.size else None, max=float(b.max()) if b.size else None)
        n_all = sum(1 for r in rows if r["regime"] == reg)
        out[reg] = dict(cells=cells, units_converged=len(rr), units_total=n_all)
    return out


def markdown(tab):
    lines = ["| Regime | τ 0–0.5 | 0.5–1 | 1–2 | 2–3 | converged units |", "|---|---|---|---|---|---|"]
    for reg, d in tab.items():
        cells = []
        for k in ("0.0-0.5", "0.5-1.0", "1.0-2.0", "2.0-3.0"):
            c = d["cells"][k]
            if not c["n_units"]:
                cells.append("—")
            else:
                sd = f" ({c['sd']:.1f})" if c["sd"] is not None else ""
                cells.append(f"{c['mean']:+.1f}{sd}; {c['n_units']} u / {c['n_cases']} c / {c['n_bins']} b")
        lines.append(f"| {reg} | " + " | ".join(cells) + f" | {d['units_converged']}/{d['units_total']} |")
    return "\n".join(lines)


def main():
    rows = []
    for name in SETS:
        for case in lv.set_cases(name):
            case["meta"].setdefault("set", name)
            f = mr.out_dir("lidar_ms_validation/summary") / f"{case['name']}_{case['key']}.npz"
            if not f.exists():
                continue
            z = np.load(f, allow_pickle=True)
            rows += units_of(case, {k: z[k] for k in z.files})
            print(case["name"], flush=True)
    keys = list(rows[0])
    with open(OUT / "lidar_ms_m12c_sms.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    tab = table(rows)
    (OUT / "lidar_ms_m12c_sms.json").write_text(json.dumps(tab, indent=1))
    md = markdown(tab)
    (OUT / "lidar_ms_m12c_sms.md").write_text(
        "# S_MS sizing for β̂ on acceptance units (M12c A, step 6)\n\n`pvc` native (Dep10 as coded) / `mc` − 1 in %, "
        "mean (s.d.) over converged units; u = units (60 m ice blocks, 15 m liquid bins), c = cases, b = 15 m bins. "
        "Script `scripts/lidar_ms_m12c_sms.py`.\n\n" + md + "\n")
    print(md)


def regime_b(case, kind):
    import lidar_ms_m12c_b_analyses as ba
    m, nm = case["meta"], case["name"]
    if m.get("table") == "poly_asm4":
        return "Ice, polydisperse Asm4 fixture (T10b; not an M row)"
    if m.get("set") == "ice":
        return f"Ice, TAMU {m['table']} (backscatter split)"
    return "T6: " + ba.regime(case, kind)


def pooled_regime(r):
    """Pooled M-candidate rows over the session-B regimes (None: not pooled)."""
    reg = r["regime"]
    if r["session"] == "B" and reg.startswith("Ice, TAMU"):
        return "Ice, TAMU, 3 habits x 2 sizes x 3 alpha (backscatter split)"
    if reg.startswith("T6: ice under liquid"):
        return "Ice under liquid, tau_liq 0.30-1.95, synthetic and 8_columns ice (T6)"
    if reg.startswith("T6: liquid (tau"):
        return "Liquid over ice, tau_liq 0.30-1.95 (T6)"
    if reg.startswith("T6: ice in mixed bins"):
        return "Ice in mixed bins, 8_columns, 3 ratios (T6)"
    if reg.startswith("T6: liquid in mixed bins"):
        return "Liquid in mixed bins, 8_columns, 3 ratios (T6)"
    return None


def main_b():
    import lidar_ms_m12c_b as cb
    rows = []
    for name in ("liquid", "liquid2", "ice_synthetic", "layered", "mixed"):
        for case in lv.set_cases(name):
            if case["name"] == "lay_liq_over_ice":
                continue                                   # re-run in session B (t6b)
            case["meta"].setdefault("set", name)
            f = mr.out_dir("lidar_ms_validation/summary") / f"{case['name']}_{case['key']}.npz"
            if not f.exists():
                continue
            z = np.load(f, allow_pickle=True)
            rows += [dict(r, session="A (M12a runs)") for r in units_of(case, {k: z[k] for k in z.files})]
            print(case["name"], flush=True)
    for name in ("t11", "tamu12", "t6a", "t6b", "t10b"):
        for case in cb.set_cases(name):
            s = cb.summary(case)
            if s is None:
                print("missing session-B summary:", case["name"], flush=True)
                continue
            rows += [dict(r, session="B") for r in units_of(case, s, regime_b)]
            print(case["name"], flush=True)
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(OUT / "lidar_ms_m12c_sms_b.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    tab = table(rows)
    ptab = table([dict(r, regime=pr) for r in rows if (pr := pooled_regime(r))])
    (OUT / "lidar_ms_m12c_sms_b.json").write_text(json.dumps(dict(rows=tab, pooled=ptab), indent=1))
    md = ("## Pooled rows (candidates for M; pooling across cases, so the s.d. includes case-to-case spread)\n\n"
          + markdown(ptab) + "\n\n## All rows\n\n" + markdown(tab))
    (OUT / "lidar_ms_m12c_sms_b.md").write_text(
        "# S_MS sizing for β̂ on acceptance units, with session B (M12c B, step 4)\n\n`pvc` native (Dep10 as coded) / "
        "`mc` − 1 in %, mean (s.d.) over converged units; u = units (60 m ice blocks, 15 m liquid bins), c = cases, "
        "b = 15 m bins. Per-class `mc` on the backscatter-class split except the synthetic single-layer ice and "
        "single-layer liquid rows (last-collision, M12a runs). Test values [D32]. Script "
        "`scripts/lidar_ms_m12c_sms.py --session-b`.\n\n" + md + "\n")
    print(md)


if __name__ == "__main__":
    main_b() if "--session-b" in sys.argv else main()

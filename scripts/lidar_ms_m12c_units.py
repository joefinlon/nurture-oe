"""M12c session A, step 2(d)/(e): the cached M12a reference runs judged by the amended acceptance rule.

Rule 1 of appendix C §C.2.7 as amended on 2026-12-02 [D33]: ice classes on 60 m blocks aligned to each layer
top, liquid (and other non-ice particulate classes) on 15 m bins, unit SE from per-batch unit totals, orders
>= 2 populated in every unit. No Monte Carlo: reads `cache_dir/lidar_ms_validation/summary/*.npz` only.

Writes docs/reports/lidar_ms_m12c_units.csv (one row per case) and prints a summary.
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
import lidar_ms_mcrun as mr  # noqa: E402
import lidar_ms_validation as lv  # noqa: E402

SETS = ("liquid", "liquid2", "ice_synthetic", "ice_tamu", "layered", "mixed")


def judge(case):
    f = mr.out_dir("lidar_ms_validation/summary") / f"{case['name']}_{case['key']}.npz"
    if not f.exists():
        return None
    s = np.load(f, allow_pickle=True)
    s = {k: s[k] for k in s.files}
    ev = mr.evaluate(case, mr.summary_runs(s))
    u = ev["unit"]
    cls = np.array([x["cls"] for x in ev["units"]])
    kinds = case["optics"].kinds
    ice = np.array([kinds[c] == "ice" for c in cls], bool) if cls.size else np.zeros(0, bool)
    return dict(name=case["name"], set=case["meta"].get("set", ""), status=str(s["status"]),
                old_bins=f"{int(s['converged'].sum())}/{int(s['mask'].sum())}",
                units=int(cls.size), units_conv=int(u["converged"].sum()),
                ice_units=int(ice.sum()), ice_conv=int(u["converged"][ice].sum()),
                liq_units=int((~ice).sum()), liq_conv=int(u["converged"][~ice].sum()),
                fail_a=int((~u["a"]).sum()), fail_b=int((~u["b"]).sum()), fail_c=int((~u["c"]).sum()),
                fail_orders2=int((~u["orders2"]).sum()), sum_ok=bool(ev["sum_ok"]),
                bins_conv=f"{int(ev['converged_bins'].sum())}/{int(s['mask'].sum())}",
                worst_t=round(float(u["worst"]), 2))


def main():
    rows = []
    for name in SETS:
        for case in lv.set_cases(name):
            case["meta"].setdefault("set", name)
            r = judge(case)
            if r is not None:
                r["set"] = name
                rows.append(r)
                print(f"{r['name']:40s} units {r['units_conv']:3d}/{r['units']:3d} (ice {r['ice_conv']}/"
                      f"{r['ice_units']}) orders2-fail {r['fail_orders2']} sum {r['sum_ok']} bins "
                      f"{r['old_bins']} -> {r['bins_conv']}", flush=True)
    out = REPO / "docs" / "reports" / "lidar_ms_m12c_units.csv"
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    n = len(rows)
    print(f"{n} cases; all units converged in {sum(r['units_conv'] == r['units'] for r in rows)}; orders>=2 "
          f"fail in {sum(r['fail_orders2'] > 0 for r in rows)}; sum check fails in "
          f"{sum(not r['sum_ok'] for r in rows)}")


if __name__ == "__main__":
    main()

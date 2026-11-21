"""Analysis of the M12a reference runs against `pvc` (appendix C §C.4.5, report format of the 2026-11-16
amendments). Deterministic: everything is recomputed from the cached Monte Carlo summaries.

Reference value per bin: the mean of the two runs of the epsilon pair (equal packets), batch by batch, so
the 20 batch means stay independent. Bias statistics use converged evaluated bins only (rule 1).
"""
from __future__ import annotations

import numpy as np

from lidar_ms import SolverConfig, simulate
from lidar_ms import pvc as pv

DELTA_FLAG = 0.01                 # delta yardstick [D33]
WIDE_OFF = 0.02                   # criterion for leaving tdts off at HALO (§C.4.5)


def _batch_ratio(num_b, den_b):
    with np.errstate(divide="ignore", invalid="ignore"):
        r = num_b.mean(0) / den_b.mean(0)
        rb = num_b / den_b
        se = np.nanstd(rb, axis=0, ddof=1) / np.sqrt(rb.shape[0])
    return r, se


def mc_reference(s):
    """Combined Monte Carlo reference from a summary (both epsilon runs).

    Per-class values (by_class, delta, delta_one) use the backscatter-class split (class of the last
    large-angle event, the split `pvc` makes) where the summary has it, else the last-collision split of
    §C.2.7; `split` says which. by_class_last always holds the last-collision split."""
    b = 0.5 * (s["batches_0"] + s["batches_1"])           # (B, N, J, 3, 2)
    ev = 0.5 * (s["events_0"] + s["events_1"])            # (B, N, J, T, 3, 2)
    B = b.shape[0]
    last_b = b.sum(axis=(3, 4))
    if "backscatter_0" in s:
        bk = 0.5 * (s["backscatter_0"] + s["backscatter_1"])   # (B, N, J, 3 event classes, 2)
        split = "backscatter"
        cls_b, pol_b, one = bk.sum(axis=(3, 4)), bk.sum(axis=3), bk[:, :, :, 1]
    else:
        split = "last"
        cls_b, pol_b, one = last_b, b.sum(axis=3), ev[:, :, :, 0, 1]
    tot_b = cls_b.sum(-1)
    out = dict(B=B, by_class=cls_b.mean(0), se_class=cls_b.std(0, ddof=1) / np.sqrt(B), total=tot_b.mean(0),
               se_total=tot_b.std(0, ddof=1) / np.sqrt(B), tot_b=tot_b, cls_b=cls_b, split=split,
               by_class_last=last_b.mean(0))
    out["delta"], out["se_delta"] = _batch_ratio(pol_b[..., 1], pol_b[..., 0])            # (N, J)
    out["delta_one"], out["se_delta_one"] = _batch_ratio(one[..., 1], one[..., 0])        # one-event class
    for t, lab in ((0, "wide"), (1, "wide_0p3")):
        w_b = ev[:, :, :, t, 2].sum(axis=(2, 3))          # (B, N)
        out[lab] = w_b.mean(0)
        out[lab + "_b"] = w_b
    out["one_event_total"] = ev[:, :, :, 0, 1].sum(axis=(2, 3)).mean(0)
    return out


def _with_descriptors(optics, mapping):
    d = tuple(mapping.get(k, desc) for k, desc in zip(optics.kinds, optics.descriptors))
    return optics.replace(descriptors=d)


def pvc_runs(case):
    """pvc native (C2 and, with liquid present, C1), the Dep4/Dep10 variants, alternative near-180
    descriptors, and pvc+tdts. Returns dict of Returns."""
    g, o, inst, near = case["grid"], case["optics"], case["instrument"], case["near"]
    sim = lambda opt=o, **kw: simulate(g, inst, opt, SolverConfig(solver=kw.pop("solver", "pvc"), **kw),  # noqa: E731
                                        near=near)
    out = dict(c2=sim(closure="near_backscatter"))
    if "liquid" in o.kinds:
        out["c1"] = sim(closure="hu")
    with pv.variants(dep4="coded"):
        out["dep4_coded"] = sim(closure="near_backscatter")
    with pv.variants(dep10="paper"):
        out["dep10_paper"] = sim(closure="near_backscatter")
    if "liquid" in o.kinds:
        out["desc_droplet"] = sim(_with_descriptors(o, {"liquid": "droplet"}), closure="none")
    if "ice" in o.kinds:
        out["desc_yang"] = sim(_with_descriptors(o, {"ice": "yang"}), closure="none")
        out["desc_isotropic"] = sim(_with_descriptors(o, {"ice": "isotropic"}), closure="none")
    try:
        out["pvc_tdts"] = sim(closure="near_backscatter", solver="pvc+tdts")
    except ValueError as e:                               # omega g < 1/2 (§C.2.2), e.g. the synthetic ice fixture
        if "omega * g" not in str(e):
            raise
    return out


def class_tops(case):
    """Depth of each bin centre below the top of each particulate class's layer containing it [m] (N, J)."""
    a = case["optics"].alpha[0]
    dr = case["grid"].dr[0]
    N, J = a.shape
    depth = np.full((N, J), np.nan)
    for j in range(J):
        acc = None
        for i in range(N):
            if a[i, j] > 0:
                acc = 0.5 * dr[i] if acc is None else acc + 0.5 * (dr[i - 1] + dr[i])
                depth[i, j] = acc
            else:
                acc = None
    return depth


def analyze(case, s):
    """Rows for the beta, delta and case tables of one case."""
    mc = mc_reference(s)
    pr = pvc_runs(case)
    o = case["optics"]
    tau = case["tau_mid"]
    ev = s["mask"].astype(bool)
    conv = np.zeros_like(ev)
    conv[ev] = s["converged"].astype(bool)
    dr = case["grid"].dr[0]
    depth = class_tops(case)
    meta = case["meta"]
    beta_rows, delta_rows = [], []
    for i in np.flatnonzero(ev):
        for j, (kind, name) in enumerate(zip(o.kinds, o.names)):
            if kind == "molecular" and not np.any(o.alpha[0, i, :-1] > 0):
                continue
            if kind != "molecular" and o.alpha[0, i, j] <= 0:     # delayed light of a class absent here:
                continue                                          # pvc books none (case row: absent_share)
            m, se = mc["by_class"][i, j], mc["se_class"][i, j]
            if m <= 0:
                continue
            row = dict(case=case["name"], set=meta.get("set"), bin=int(i), tau=float(tau[i]),
                       depth_m=float(depth[i, j]) if kind != "molecular" else np.nan, cls=name, kind=kind,
                       converged=bool(conv[i]), split=mc["split"], mc=float(m), mc_se_pct=float(100 * se / m),
                       mc_last=float(mc["by_class_last"][i, j]))
            for key, ret in pr.items():
                if key == "c1":
                    continue
                v = float(ret.total_by_class[0, i, j])
                row[f"bias_{key}_pct"] = 100 * (v / m - 1)
            beta_rows.append(row)
        m, se = mc["total"][i], mc["se_total"][i]
        row = dict(case=case["name"], set=meta.get("set"), bin=int(i), tau=float(tau[i]), depth_m=np.nan,
                   cls="total", kind="total", converged=bool(conv[i]), mc=float(m), mc_se_pct=float(100 * se / m),
                   flags=int(pr["c2"].flags[0, i]))
        for key, ret in pr.items():
            if key != "c1":
                row[f"bias_{key}_pct"] = 100 * (float(ret.total[0, i]) / m - 1)
        beta_rows.append(row)
        for j, kind in enumerate(o.kinds):
            if kind == "molecular" or o.alpha[0, i, j] <= 0:
                continue
            row = dict(case=case["name"], set=meta.get("set"), bin=int(i), tau=float(tau[i]),
                       depth_m=float(depth[i, j]), cls=o.names[j], kind=kind, converged=bool(conv[i]),
                       split=mc["split"],
                       first_bin=bool(depth[i, j] < dr[i]), mc_delta=float(mc["delta"][i, j]),
                       mc_delta_se=float(mc["se_delta"][i, j]), mc_delta_one_event=float(mc["delta_one"][i, j]))
            for key in ("c1", "c2"):
                if key in pr:
                    r = pr[key]
                    d = float(r.beta_perp[0, i, j] / r.beta_par[0, i, j])
                    row[f"{key}_delta"] = d
                    row[f"{key}_bias"] = d - row["mc_delta"]
                    row[f"{key}_flags"] = int(r.flags[0, i])
            row["c2_minus_one_event"] = row["c2_delta"] - row["mc_delta_one_event"]
            delta_rows.append(row)
    w = mc["wide"][ev].sum() / mc["total"][ev].sum()
    w3 = mc["wide_0p3"][ev].sum() / mc["total"][ev].sum()
    with np.errstate(divide="ignore", invalid="ignore"):
        wb = (mc["wide"] / mc["total"])[ev]
        tdts = ((pr["pvc_tdts"].total[0] / pr["c2"].total[0] - 1)[ev] if "pvc_tdts" in pr
                else np.full(int(ev.sum()), np.nan))
    case_row = dict(case=case["name"], set=meta.get("set"), status=str(s["status"]), n_eval=int(ev.sum()),
                    n_converged=int(conv.sum()), packets_per_run=float(s["n_packets"]),
                    seconds_eps025=float(s["seconds"][0]), seconds_eps05=float(s["seconds"][1]),
                    wide_share_0p1=float(w), wide_share_0p3=float(w3), wide_share_max_bin=float(np.nanmax(wb)),
                    tdts_over_pvc_max_pct=float(100 * np.nanmax(np.abs(tdts))) if np.isfinite(tdts).any() else np.nan,
                    unconverged_bins=";".join(str(int(i)) for i in np.flatnonzero(ev & ~conv)))
    absent = (o.alpha[0] <= 0) & np.array([k != "molecular" for k in o.kinds])
    with np.errstate(divide="ignore", invalid="ignore"):
        sh = (mc["by_class"] * absent).sum(1) / mc["total"]
    case_row["absent_share_max_bin"] = float(np.nanmax(sh[ev])) if ev.any() else np.nan
    for k in ("alpha_km", "a_um", "range_top_m", "table", "ratio"):
        if k in meta:
            case_row[k] = meta[k]
    return beta_rows, delta_rows, case_row, mc, pr


def blocks(case, s, mc, pr, size=4):
    """Supplementary 60 m blocks (Joe, 2026-11-20): sums over `size` consecutive evaluated bins of each
    particulate class; converged if the block SE is <= 1 % (beta) on both runs combined."""
    ev = np.flatnonzero(s["mask"].astype(bool))
    o = case["optics"]
    dr = case["grid"].dr[0]
    rows = []
    for k in range(0, ev.size - size + 1, size):
        idx = ev[k:k + size]
        if np.any(np.diff(idx) != 1):
            continue
        for j, kind in enumerate(o.kinds):
            if kind == "molecular" or not np.all(o.alpha[0, idx, j] > 0):
                continue
            vb = (mc["cls_b"][:, idx, j] * dr[idx]).sum(1)
            m, se = vb.mean(), vb.std(ddof=1) / np.sqrt(vb.size)
            p = float((pr["c2"].total_by_class[0, idx, j] * dr[idx]).sum())
            rows.append(dict(case=case["name"], cls=o.names[j], bins=f"{idx[0]}-{idx[-1]}",
                             tau_mid=float(case["tau_mid"][idx].mean()), mc=float(m), mc_se_pct=float(100 * se / m),
                             converged=bool(se <= 0.01 * m), bias_pvc_pct=100 * (p / m - 1)))
    return rows

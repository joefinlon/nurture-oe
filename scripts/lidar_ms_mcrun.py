"""Monte Carlo reference runs for the M12a campaign: cached levels, pooling, and the acceptance rules of
appendix C §C.2.7 [DECISION D33].

A *level* is one `run_profile` call (n packets, one seed); it is saved as `.npz` under
`<cache_dir>/lidar_ms_validation/runs/<case>/` and never recomputed. Packet counts "double" by adding a new
level of the size already pooled (fresh seed), and pooling combines levels batch by batch, weighted by
packets: no packet is thrown away, and the pooled set still has 20 independent batches.

Evaluated bins: in-cloud bins with one-way tau <= 3 at the bin centre (rule 1; clear-air bins carry no
multiple-scattering question, see the pilot report).
"""
from __future__ import annotations

import time
import zlib

import numpy as np

from lidar_ms import McConfig
from lidar_ms.mc import driver as dv
from lidar_ms_cases import out_dir
from mc_cases import family_limit

SE_BETA = 0.01            # rule 1(a): standard error <= 1 % of the bin total
SE_DELTA = 0.003          # rule 1(a): standard error of delta <= 0.003
SPIKE = 0.01              # rule 1(b): no single contribution above 1 % of the bin total
CAP_PACKETS = 2_000_000_000
CAP_SECONDS = 1800.0
KEYS = ("batches", "events_batches", "peak_raw", "total_raw", "thresholds")
BK_SETS = ("layered", "mixed")    # sets run with the backscatter-class tally (Joe, 2026-11-20)


def seed_of(*parts):
    return zlib.crc32("|".join(str(p) for p in parts).encode())


def level_path(case, eps, n, seed, polarized):
    d = out_dir(f"lidar_ms_validation/runs/{case['name']}" + (f"_{case['key']}" if "key" in case else ""))
    return d / f"eps{eps:g}_n{n}_seed{seed}_{'pol' if polarized else 'sca'}.npz"


def backscatter_tally(case):
    return case["meta"].get("set") in BK_SETS


def run_level(case, eps, n, seed, workers, polarized=True, chunk=100_000, force=False):
    """One cached level: dict with the arrays of KEYS plus n, seconds, eps, seed (and backscatter_batches for
    the sets of BK_SETS)."""
    f = level_path(case, eps, n, seed, polarized)
    if f.exists() and not force:
        z = np.load(f)
        return {k: z[k] for k in z.files} | dict(n=int(z["n"]), seconds=float(z["seconds"]))
    g, o = case["grid"], case["optics"]
    bk = backscatter_tally(case)
    mc = McConfig(n_photons=int(n), chunk=chunk, epsilon_ddis=eps, workers=workers, polarized=polarized,
                  seed=int(seed), backscatter_class=bk)
    t0 = time.perf_counter()
    run = dv.run_profile(g.r[0], o.alpha[0], o.omega[0], o.a_eq[0], o.kinds, case["phase"], case["instrument"],
                         mc, 0.1)
    dt = time.perf_counter() - t0
    out = {k: run[k] for k in KEYS + (("backscatter_batches",) if bk else ())} | dict(
        n=int(n), seconds=dt, eps=eps, seed=int(seed), workers=workers)
    np.savez(f, **out)
    return out


def pool(levels):
    """Pool levels (same case and eps): batch-wise packet-weighted means; spike from raw peaks and totals."""
    n = np.array([lv["n"] for lv in levels], float)
    w = n / n.sum()
    batches = sum(wi * lv["batches"] for wi, lv in zip(w, levels))
    ev = sum(wi * lv["events_batches"] for wi, lv in zip(w, levels))
    total = sum(lv["total_raw"] for lv in levels)
    peak = np.max([lv["peak_raw"] for lv in levels], axis=0)
    with np.errstate(divide="ignore", invalid="ignore"):
        spike = np.where(total > 0, peak / total, 0.0)
    out = dict(batches=batches, events_batches=ev, spike=spike, n=int(n.sum()),
               seconds=float(sum(lv["seconds"] for lv in levels)), thresholds=levels[0]["thresholds"])
    if all("backscatter_batches" in lv for lv in levels):
        out["backscatter_batches"] = sum(wi * lv["backscatter_batches"] for wi, lv in zip(w, levels))
    return out


def stats(p, kinds):
    """Per-bin statistics of a pooled run: beta (N,), its SE, delta of the particulate classes and its SE,
    by-class totals (N, J) and SEs, spike (N,)."""
    b = p["batches"]                                       # (B, N, J, 3 orders, 2 pol)
    B = b.shape[0]
    tot_b = b.sum(axis=(2, 3, 4))                          # (B, N)
    part = np.array([k != "molecular" for k in kinds])
    pol = b[:, :, part].sum(axis=3)                        # (B, N, J_part, 2); boolean index kept in place
    co_b = pol[..., 0].sum(axis=2)
    cx_b = pol[..., 1].sum(axis=2)
    with np.errstate(divide="ignore", invalid="ignore"):
        d_b = cx_b / co_b
        delta = cx_b.mean(0) / co_b.mean(0)
    cls_b = b.sum(axis=(3, 4))                             # (B, N, J)
    return dict(beta=tot_b.mean(0), se=tot_b.std(0, ddof=1) / np.sqrt(B), delta=delta,
                se_delta=np.nanstd(d_b, axis=0, ddof=1) / np.sqrt(B), by_class=cls_b.mean(0),
                se_class=cls_b.std(0, ddof=1) / np.sqrt(B), spike=p["spike"], tot_b=tot_b, d_b=d_b, B=B)


def eval_mask(case):
    return case["cloud"] & (case["tau_mid"] <= 3.0)


def rule1ab(st, mask, polarized=True):
    """Per evaluated bin: (a) SE criteria, (b) spike criterion; returns boolean arrays over `mask` bins."""
    with np.errstate(divide="ignore", invalid="ignore"):
        rel = st["se"][mask] / st["beta"][mask]
    a = rel <= SE_BETA
    if polarized:
        a = a & (st["se_delta"][mask] <= SE_DELTA)
    return a, st["spike"][mask] <= SPIKE


def rule1c(st1, st2, mask, polarized=True):
    """Rule 1(c) with rule 3: per-bin agreement of beta (and delta) of two runs within t*(n) combined SE,
    and the sum over the evaluated bins within 3 SE. Returns (per-bin ok over mask, sum ok, worst ratio)."""
    n = int(mask.sum())
    ts = family_limit(n, st1["B"])
    d = (st1["beta"] - st2["beta"])[mask]
    s = np.hypot(st1["se"], st2["se"])[mask]
    ok = np.abs(d) <= ts * s
    worst = float(np.max(np.abs(d) / s)) if n else 0.0
    if polarized:
        dd = (st1["delta"] - st2["delta"])[mask]
        sd = np.hypot(st1["se_delta"], st2["se_delta"])[mask]
        ok = ok & (np.abs(dd) <= ts * sd)
        worst = max(worst, float(np.nanmax(np.abs(dd) / sd)) if n else 0.0)
    s1 = st1["tot_b"][:, mask].sum(1)
    s2 = st2["tot_b"][:, mask].sum(1)
    se_sum = np.hypot(s1.std(ddof=1), s2.std(ddof=1)) / np.sqrt(st1["B"])
    sum_ok = abs(s1.mean() - s2.mean()) <= 3 * se_sum
    return ok, bool(sum_ok), worst / ts if n else 0.0


def packets_needed(st, mask, n, polarized=True):
    """Packets for rule 1(a) by 1/sqrt(N) scaling of the worst evaluated bin (an estimate: batch SEs
    understate heavy-tailed errors at small N, §C.6.2)."""
    with np.errstate(divide="ignore", invalid="ignore"):
        f = np.nanmax((st["se"][mask] / st["beta"][mask] / SE_BETA) ** 2)
        if polarized:
            f = max(f, np.nanmax((st["se_delta"][mask] / SE_DELTA) ** 2))
    return float(n * f)


def run_case(case, eps_pair, workers, n_start=16_000_000, log=print):
    """Doubling ladder for one case at the two epsilon values (rule 1, rule 4). Levels are cached; the
    pooled result and the convergence mask are saved as `<cache>/lidar_ms_validation/summary/<case>.npz`.

    Returns the summary dict.
    """
    sfile = out_dir("lidar_ms_validation/summary") / f"{case['name']}_{case['key']}.npz"
    if sfile.exists():
        z = np.load(sfile, allow_pickle=True)
        return {k: z[k] for k in z.files}
    mask = eval_mask(case)
    pol = True
    levels = {e: [] for e in eps_pair}
    size, k = n_start, 0
    while True:
        for e in eps_pair:
            levels[e].append(run_level(case, e, size, seed_of("campaign", case["key"], e, k), workers))
        pooled = {e: pool(levels[e]) for e in eps_pair}
        st = {e: stats(pooled[e], case["optics"].kinds) for e in eps_pair}
        ab = [rule1ab(st[e], mask, pol) for e in eps_pair]
        c_ok, sum_ok, worst = rule1c(st[eps_pair[0]], st[eps_pair[1]], mask, pol)
        conv = ab[0][0] & ab[0][1] & ab[1][0] & ab[1][1] & c_ok
        n_pooled = pooled[eps_pair[0]]["n"]
        secs = max(p["seconds"] for p in pooled.values())
        log(f"  {case['name']}: level {k} pooled {n_pooled:.2e} per run, {secs:.0f} s; converged "
            f"{int(conv.sum())}/{int(mask.sum())}; sum agreement {sum_ok}; worst/t* {worst:.2f}")
        if conv.all() and sum_ok:
            status = "converged"
            break
        spp = secs / n_pooled
        room = min(CAP_PACKETS - n_pooled, (CAP_SECONDS - secs) / spp)
        if room < 0.25 * n_pooled:                         # the next doubling would mostly exceed the cap
            status = "cap"
            break
        size, k = int(min(n_pooled, room)), k + 1
    out = dict(name=case["name"], key=case["key"], status=status, eps=np.array(eps_pair), mask=mask,
               converged=conv, sum_ok=sum_ok, n_packets=n_pooled, seconds=np.array([pooled[e]["seconds"] for e in eps_pair]),
               thresholds=pooled[eps_pair[0]]["thresholds"])
    for i, e in enumerate(eps_pair):
        out[f"batches_{i}"] = pooled[e]["batches"]
        out[f"events_{i}"] = pooled[e]["events_batches"]
        out[f"spike_{i}"] = pooled[e]["spike"]
        if "backscatter_batches" in pooled[e]:
            out[f"backscatter_{i}"] = pooled[e]["backscatter_batches"]
    np.savez(sfile, **out)
    return out

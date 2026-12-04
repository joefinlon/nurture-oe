"""Monte Carlo reference runs for the M12a campaign: cached levels, pooling, and the acceptance rules of
appendix C §C.2.7 [DECISION D33].

A *level* is one `run_profile` call (n packets, one seed); it is saved as `.npz` under
`<cache_dir>/lidar_ms_validation/runs/<case>/` and never recomputed. Packet counts "double" by adding a new
level of the size already pooled (fresh seed), and pooling combines levels batch by batch, weighted by
packets: no packet is thrown away, and the pooled set still has 20 independent batches.

Evaluated bins: in-cloud bins with one-way tau <= 3 at the bin centre (rule 1; clear-air bins carry no
multiple-scattering question, see the pilot report).

Acceptance units (rule 1 and the packet stop rule of rule 4, amended 2026-12-02 [D33]; M12c session A):
liquid (and "other") classes are judged per 15 m bin; ice classes per 60 m block of four bins aligned to
each layer top of that class (a remainder of one to three evaluated bins at the bottom joins the last full
block of the layer, or stands alone if the layer has none). A unit's value is the class's tally summed over
its bins (backscatter-class split where the run has it, else the last-collision split), and its standard
error comes from the per-batch unit totals, never from bin errors added in quadrature. A unit also needs
orders >= 2 populated in both runs (§C.2.7 amendment (b): a degenerate table, in which every packet dies at
its first collision, otherwise passes rule 1 on order 1 alone).

M12a (2026-11-20/21) judged rule 1 on the total of every 15 m bin; its supplementary 60 m blocks
(`lidar_ms_report.blocks`) already used per-batch block totals, but of consecutive evaluated bins counted
from the first cloud top (not each layer top), rule 1(a) on beta only, on the mean of the two runs.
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
BLOCK_BINS = 4                    # 60 m ice blocks on 15 m bins (rule 1, amended 2026-12-02)
BLOCK_KINDS = ("ice",)


def seed_of(*parts):
    return zlib.crc32("|".join(str(p) for p in parts).encode())


def level_path(case, eps, n, seed, polarized):
    d = out_dir(f"lidar_ms_validation/runs/{case['name']}" + (f"_{case['key']}" if "key" in case else ""))
    return d / f"eps{eps:g}_n{n}_seed{seed}_{'pol' if polarized else 'sca'}.npz"


def backscatter_tally(case):
    """Backscatter-class tally for a case: case["meta"]["backscatter_class"] if set (session B), else the sets
    of BK_SETS (M12a)."""
    return bool(case["meta"].get("backscatter_class", case["meta"].get("set") in BK_SETS))


def wide_tally(case):
    """Class indices of the T13 tally (McConfig.wide_classes) for a case: case["meta"]["wide_classes"], set by
    whoever builds the case (session B); () = off."""
    return tuple(int(j) for j in case["meta"].get("wide_classes", ()))


def run_level(case, eps, n, seed, workers, polarized=True, chunk=100_000, force=False):
    """One cached level: dict with the arrays of KEYS plus n, seconds, eps, seed (and backscatter_batches for
    the sets of BK_SETS, touched_batches if the case names wide classes).

    A cached level that lacks a requested tally (backscatter_batches or touched_batches; M12c session B) is
    recomputed with the same seed and packets into a separate file `<level>_x<tags>.npz`, so the M12a file is
    never overwritten; the tallies the two share must come out bit-identical (the extra tallies draw no random
    numbers), which is checked and stored as `identical_to_cache` (1/0) with the list of differing keys."""
    f = level_path(case, eps, n, seed, polarized)
    wide = wide_tally(case)
    bk = backscatter_tally(case)
    need = (("backscatter_batches",) if bk else ()) + (("touched_batches",) if wide else ())
    tags = "".join(t for t, on in (("bk", bk), ("t13", bool(wide))) if on)
    fx = f.with_name(f.stem + f"_x{tags}.npz")
    base = None
    for ff in (f, fx):
        if ff.exists() and not force:
            z = np.load(ff)
            if all(k in z.files for k in need):
                return {k: z[k] for k in z.files} | dict(n=int(z["n"]), seconds=float(z["seconds"]))
            if ff is f:
                base = {k: z[k] for k in z.files}
    g, o = case["grid"], case["optics"]
    mc = McConfig(n_photons=int(n), chunk=chunk, epsilon_ddis=eps, workers=workers, polarized=polarized,
                  seed=int(seed), backscatter_class=bk, wide_classes=wide)
    t0 = time.perf_counter()
    run = dv.run_profile(g.r[0], o.alpha[0], o.omega[0], o.a_eq[0], o.kinds, case["phase"], case["instrument"],
                         mc, 0.1)
    dt = time.perf_counter() - t0
    out = {k: run[k] for k in KEYS + (("backscatter_batches",) if bk else ()) + (("touched_batches",) if wide
                                                                                 else ())} | dict(
        n=int(n), seconds=dt, eps=eps, seed=int(seed), workers=workers)
    if wide:
        out["wide_classes"] = np.array(wide)
    if base is not None:
        shared = [k for k in KEYS + ("backscatter_batches", "touched_batches") if k in base and k in out]
        diff = [k for k in shared if not np.array_equal(np.asarray(base[k]), np.asarray(out[k]))]
        out["identical_to_cache"] = np.int64(not diff)
        out["differing_keys"] = np.array(",".join(diff))
        print(f"  recomputed {f.name} with {tags}: shared tallies {'bit-identical' if not diff else 'DIFFER: ' + ','.join(diff)}",
              flush=True)
        f = fx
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
    for k in ("backscatter_batches", "touched_batches"):
        if all(k in lv for lv in levels):
            out[k] = sum(wi * lv[k] for wi, lv in zip(w, levels))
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


# --- acceptance units (rule 1 on 15 m liquid bins and 60 m ice blocks; orders >= 2 populated) ---------------
def acceptance_units(case):
    """Units of rule 1: list of dict(cls, kind, bins). See the module docstring."""
    o = case["optics"]
    a = np.asarray(o.alpha)[0]
    mask = eval_mask(case)
    units = []
    for j, kind in enumerate(o.kinds):
        if kind == "molecular":
            continue
        present = a[:, j] > 0
        if kind not in BLOCK_KINDS:
            units += [dict(cls=j, kind=kind, bins=np.array([i])) for i in np.flatnonzero(present & mask)]
            continue
        idx = np.flatnonzero(present)
        for seg in (np.split(idx, np.flatnonzero(np.diff(idx) != 1) + 1) if idx.size else []):
            b = seg[mask[seg]]
            if not b.size:
                continue
            if b[0] != seg[0]:                            # the layer top itself is not evaluated: align anyway
                b = seg[(seg >= b[0]) & mask[seg]]
            blocks = [b[k:k + BLOCK_BINS] for k in range(0, b.size, BLOCK_BINS)]
            if len(blocks) > 1 and blocks[-1].size < BLOCK_BINS:
                tail = blocks.pop()
                blocks[-1] = np.concatenate([blocks[-1], tail])
            units += [dict(cls=j, kind=kind, bins=blk) for blk in blocks]
    return units


def run_view(p):
    """Arrays of one run (pooled levels or a summary half): batches (B, N, J, 3, 2), class-polarization
    tallies (B, N, J, 2) in the split used for per-class values, spike (N,)."""
    if "backscatter_batches" in p:
        cp, split = p["backscatter_batches"].sum(axis=3), "backscatter"
    else:
        cp, split = p["batches"].sum(axis=3), "last"
    return dict(batches=p["batches"], cp=cp, split=split, spike=p["spike"])


def summary_runs(s):
    """The two runs of a saved summary as run views."""
    out = []
    for i in (0, 1):
        p = dict(batches=s[f"batches_{i}"], spike=s[f"spike_{i}"])
        if f"backscatter_{i}" in s:
            p["backscatter_batches"] = s[f"backscatter_{i}"]
        out.append(run_view(p))
    return out


def unit_stats(rv, units, dr):
    """Per unit: value (class tally x dr summed over the bins, batch mean), SE from per-batch unit totals,
    delta and its SE, spike (largest single contribution in the unit over the class's unit total; the
    contribution counts all classes, so this is conservative), orders >= 2 populated (class j,
    last-collision tallies), and the per-batch totals vb (B,)."""
    cp, b = rv["cp"], rv["batches"]
    B = cp.shape[0]
    tot_bin = b.sum(axis=(2, 3, 4)).mean(0)               # (N,) all classes
    out = []
    for u in units:
        k, j = u["bins"], u["cls"]
        v = (cp[:, k, j, :] * dr[k][None, :, None]).sum(axis=1)       # (B, 2)
        vb = v.sum(axis=1)
        m = float(vb.mean())
        with np.errstate(divide="ignore", invalid="ignore"):
            d_b = v[:, 1] / v[:, 0]
            delta = float(v[:, 1].mean() / v[:, 0].mean())
            tk = tot_bin[k] * dr[k]
            spike = float(np.max(rv["spike"][k] * tk) / m) if m > 0 else np.inf
        out.append(dict(value=m, se=float(vb.std(ddof=1) / np.sqrt(B)), delta=delta,
                        se_delta=float(np.nanstd(d_b, ddof=1) / np.sqrt(B)), spike=spike,
                        orders2=bool(b[:, k, j, 1:, :].sum() > 0), vb=vb, B=B))
    return out


def _zscore(diff, se, scale):
    """|diff| / se; 0 if both vanish (to rounding), inf if only se does; NaN counts as failing."""
    if not np.isfinite(diff) or not np.isfinite(se):
        return np.inf
    if se > 0:
        return abs(diff) / se
    return 0.0 if abs(diff) <= 1e-12 * abs(scale) else np.inf


def rule1_units(st1, st2, polarized=True):
    """Rule 1 per unit for the two runs of the epsilon pair: (a) SE criteria, (b) spike, orders >= 2 in
    both runs, (c) agreement within t*(n units) combined SE (rule 3). Returns a dict of boolean arrays
    (a, b, orders2, c, converged) and the worst |difference| / (t* SE)."""
    n = len(st1)
    if not n:
        z = np.zeros(0, bool)
        return dict(a=z, b=z, orders2=z, c=z, converged=z, worst=0.0)
    B = st1[0]["B"]
    ts = family_limit(n, B)
    a, bb, o2, c, worst = [], [], [], [], 0.0
    for u1, u2 in zip(st1, st2):
        ok_a = all(u["se"] <= SE_BETA * u["value"] and (not polarized or u["se_delta"] <= SE_DELTA)
                   for u in (u1, u2))
        ok_b = all(u["spike"] <= SPIKE for u in (u1, u2))
        r = _zscore(u1["value"] - u2["value"], np.hypot(u1["se"], u2["se"]), u1["value"])
        if polarized:
            r = max(r, _zscore(u1["delta"] - u2["delta"], np.hypot(u1["se_delta"], u2["se_delta"]), 1.0))
        a.append(ok_a)
        bb.append(ok_b)
        o2.append(u1["orders2"] and u2["orders2"])
        c.append(r <= ts)
        worst = max(worst, r / ts)
    a, bb, o2, c = (np.array(x, bool) for x in (a, bb, o2, c))
    return dict(a=a, b=bb, orders2=o2, c=c, converged=a & bb & o2 & c, worst=float(worst))


def bins_converged(units, conv, mask):
    """Per evaluated bin (over `mask`): every unit that covers the bin is converged (bins covered by no
    unit, e.g. clear-air bins inside the mask, count as converged only if no class is present)."""
    ok = np.ones(mask.size, bool)
    for u, cv in zip(units, conv):
        ok[u["bins"]] &= bool(cv)
    return ok[mask]


def evaluate(case, runs, dr=None, polarized=True):
    """Rule 1 on units for two run views (the epsilon pair), plus the tau <= 3 sum check (rule 3).
    Returns dict(units, unit (per-unit results of rule1_units), stats (per run), sum_ok, converged_bins)."""
    units = acceptance_units(case)
    dr = np.asarray(case["grid"].dr[0]) if dr is None else dr
    st = [unit_stats(rv, units, dr) for rv in runs]
    res = rule1_units(st[0], st[1], polarized)
    mask = eval_mask(case)
    tb = [rv["batches"].sum(axis=(2, 3, 4)) for rv in runs]           # (B, N)
    s1, s2 = tb[0][:, mask].sum(1), tb[1][:, mask].sum(1)
    se_sum = np.hypot(s1.std(ddof=1), s2.std(ddof=1)) / np.sqrt(tb[0].shape[0])
    sum_ok = bool(abs(s1.mean() - s2.mean()) <= 3 * se_sum)
    return dict(units=units, unit=res, stats=st, sum_ok=sum_ok,
                converged_bins=bins_converged(units, res["converged"], mask))


def packets_needed(st, mask, n, polarized=True):
    """Packets for rule 1(a) by 1/sqrt(N) scaling of the worst evaluated bin (an estimate: batch SEs
    understate heavy-tailed errors at small N, §C.6.2)."""
    with np.errstate(divide="ignore", invalid="ignore"):
        f = np.nanmax((st["se"][mask] / st["beta"][mask] / SE_BETA) ** 2)
        if polarized:
            f = max(f, np.nanmax((st["se_delta"][mask] / SE_DELTA) ** 2))
    return float(n * f)


def run_case(case, eps_pair, workers, n_start=16_000_000, log=print, summary_sub="lidar_ms_validation/summary"):
    """Doubling ladder for one case at the two epsilon values (rule 1, rule 4). Levels are cached; the
    pooled result and the convergence mask are saved as `<cache>/<summary_sub>/<case>.npz` (session B uses
    `lidar_ms_validation/summary_b`, so the M12a summaries stay as they were). A cached summary is reused only
    if it was judged on units and holds every tally the case asks for.

    Returns the summary dict.
    """
    sfile = out_dir(summary_sub) / f"{case['name']}_{case['key']}.npz"
    if sfile.exists():
        z = np.load(sfile, allow_pickle=True)
        ok = "rule" in z.files and (not backscatter_tally(case) or "backscatter_0" in z.files) and (
            not wide_tally(case) or "touched_0" in z.files)
        if ok:
            return {k: z[k] for k in z.files}
    mask = eval_mask(case)
    pol = True
    levels = {e: [] for e in eps_pair}
    size, k = n_start, 0
    while True:
        for e in eps_pair:
            levels[e].append(run_level(case, e, size, seed_of("campaign", case["key"], e, k), workers))
        pooled = {e: pool(levels[e]) for e in eps_pair}
        ev = evaluate(case, [run_view(pooled[e]) for e in eps_pair], polarized=pol)
        uconv, sum_ok, worst = ev["unit"]["converged"], ev["sum_ok"], ev["unit"]["worst"]
        conv = ev["converged_bins"]
        n_pooled = pooled[eps_pair[0]]["n"]
        secs = max(p["seconds"] for p in pooled.values())
        log(f"  {case['name']}: level {k} pooled {n_pooled:.2e} per run, {secs:.0f} s; units converged "
            f"{int(uconv.sum())}/{uconv.size} (bins {int(conv.sum())}/{int(mask.sum())}); sum agreement "
            f"{sum_ok}; worst/t* {worst:.2f}")
        if uconv.all() and sum_ok:
            status = "converged"
            break
        spp = secs / n_pooled
        room = min(CAP_PACKETS - n_pooled, (CAP_SECONDS - secs) / spp)
        if room < 0.25 * n_pooled:                         # the next doubling would mostly exceed the cap
            status = "cap"
            break
        size, k = int(min(n_pooled, room)), k + 1
    out = dict(name=case["name"], key=case["key"], status=status, eps=np.array(eps_pair), mask=mask,
               converged=conv, sum_ok=sum_ok, unit_converged=uconv, rule="units-2026-12-02",
               unit_cls=np.array([u["cls"] for u in ev["units"]]),
               unit_bins=np.array([",".join(map(str, u["bins"])) for u in ev["units"]]), n_packets=n_pooled, seconds=np.array([pooled[e]["seconds"] for e in eps_pair]),
               thresholds=pooled[eps_pair[0]]["thresholds"])
    for i, e in enumerate(eps_pair):
        out[f"batches_{i}"] = pooled[e]["batches"]
        out[f"events_{i}"] = pooled[e]["events_batches"]
        out[f"spike_{i}"] = pooled[e]["spike"]
        if "backscatter_batches" in pooled[e]:
            out[f"backscatter_{i}"] = pooled[e]["backscatter_batches"]
        if "touched_batches" in pooled[e]:
            out[f"touched_{i}"] = pooled[e]["touched_batches"]
    if wide_tally(case):
        out["wide_classes"] = np.array(wide_tally(case))
    np.savez(sfile, **out)
    return out

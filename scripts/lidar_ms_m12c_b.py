"""M12c session B (appendix C §C.4.5): cases and Monte Carlo runs for T6, T10b and T11.

All cloud values here are **test values** [DECISION D32] (M12a's layered/mixed values, the T6 extension of the
session-B prompt); the HALO geometry is the one of CLAUDE.md [GAP G25]. Runs follow the amended [D33]:
epsilon pair 0.25/0.5, rule 1 and the stop rule on units (60 m ice blocks aligned to layer tops, 15 m liquid),
orders >= 2 populated, backscatter_class on in every set, the T13 tally (McConfig.wide_classes) on the liquid
class wherever liquid is present (Joe, 2026-12-04). Seeds and level caching as in M12a
(`lidar_ms_mcrun.run_case`); session-B summaries go to `<cache>/lidar_ms_validation/summary_b/`.

Sets
  t6a     M12a layered and mixed cases with TAMU 8_columns ice (a = 50 um) in place of the synthetic ice:
          lay_ice_over_liq, lay_liq_over_ice (= the extension's tau 1.05 case), mix_10to1, mix_1to1, mix_1to10.
  t6b     extension: liquid (8 um, 10 km-1) of 2 and 13 bins (tau 0.3, 1.95) directly over ice (1 km-1,
          a = 50 um) to tau >= 4, synthetic and 8_columns ice; plus M12a's lay_liq_over_ice (synthetic, tau
          1.05) recomputed with the T13 tally (shared tallies checked bit-identical against the M12a levels).
  t10b    polydisperse Asm4 fixture (one Gaussian lobe per TAMU 8_columns size node, Theta_D = lambda/(pi a_D),
          half the energy, exponential-PSD weights N(D) C_sca), a = 20, 50 um x alpha = 0.3, 1 km-1.
  t11     TAMU 8_columns and plate, a = 20 um, alpha = 0.3, 1, 3 km-1 (M12a cases, backscatter_class on).
  tamu12  the other 12 TAMU single-layer cases of M12a with backscatter_class on (Joe, 2026-12-04), so that
          every TAMU S_MS row is on the backscatter split.

Usage: python scripts/lidar_ms_m12c_b.py run <set> [--workers 12]
       python scripts/lidar_ms_m12c_b.py list
"""
from __future__ import annotations

import argparse
import sys
import time
from functools import lru_cache
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
import lidar_ms_cases as lc  # noqa: E402

EPS_PAIR = (0.25, 0.5)
SUMMARY_B = "lidar_ms_validation/summary_b"
LIQ = 0                     # the liquid class is listed first in every session-B case with liquid
ICE_A_UM = 50.0             # T6 ice: a = 50 um (test value, as M12a)
ICE_ALPHA = 1e-3            # T6 ice: 1 km-1 (test value)
LIQ_A_UM = 8.0              # T6 liquid: 8 um (test value)
LIQ_ALPHA = 0.01            # T6 extension liquid: 10 km-1 (test value)
EXT_BINS = (2, 7, 13)       # liquid tau 0.3, 1.05, 1.95 on 15 m bins
POLY_WEIGHT_TAIL = 1e-8     # T10b: size nodes whose weight is below this fraction of the largest are dropped


def _ice(kind):
    return lc.ice_synthetic_class(ICE_A_UM) if kind == "synthetic" else lc.tamu_ice_class(kind, ICE_A_UM)


def _tag(kind):
    return "" if kind == "synthetic" else "_8col"


def _meta(set_, **kw):
    return dict(set=set_, backscatter_class=True, wide_classes=(LIQ,), test_values=True, **kw)


def layered_b(kind):
    """M12a `layered_cases` (1) and (2) with ice `kind` ("synthetic" or a TAMU habit)."""
    drop, ice = lc.droplet_class(LIQ_A_UM), _ice(kind)
    n_ice = int(2000 / lc.DR)
    out = [lc.build_case("lay_ice_over_liq" + _tag(kind), [drop, ice],
                         [(1, 0, n_ice, ICE_ALPHA), (0, n_ice, lc.n_to_tau(0.03, 2.0), 0.03)],
                         meta=_meta("layered", ice=kind, t6="a"))]
    out.append(liq_over_ice(7, kind))
    return out


def liq_over_ice(n_l, kind):
    """Liquid (8 um, 10 km-1) of n_l bins directly over ice (1 km-1, a = 50 um) to one-way tau >= 4; range to
    cloud top 9 km. n_l = 7 is M12a's lay_liq_over_ice (same name, so the synthetic case reuses its levels)."""
    drop, ice = lc.droplet_class(LIQ_A_UM), _ice(kind)
    name = "lay_liq_over_ice" if n_l == 7 else f"lay_liq{n_l * lc.DR * LIQ_ALPHA:.2f}_over_ice"
    return lc.build_case(name + _tag(kind), [drop, ice],
                         [(0, 0, n_l, LIQ_ALPHA),
                          (1, n_l, lc.n_to_tau(ICE_ALPHA, lc.TAU_DEPTH - n_l * lc.DR * LIQ_ALPHA), ICE_ALPHA)],
                         meta=_meta("layered", ice=kind, t6="b" if n_l != 7 else "a+b",
                                    liquid_tau=n_l * lc.DR * LIQ_ALPHA))


def mixed_b(kind, total_km=10.0):
    drop, ice = lc.droplet_class(LIQ_A_UM), _ice(kind)
    al = total_km * 1e-3
    out = []
    for rl, ri in ((10, 1), (1, 1), (1, 10)):
        fl = rl / (rl + ri)
        n = lc.n_to_tau(al)
        out.append(lc.build_case(f"mix_{rl}to{ri}" + _tag(kind), [drop, ice],
                                 [(0, 0, n, al * fl), (1, 0, n, al * (1 - fl))],
                                 meta=_meta("mixed", ice=kind, ratio=f"{rl}:{ri}", t6="a")))
    return out


@lru_cache(maxsize=None)
def poly_tables(a_um, habit="8_columns", delta=lc.DELTA_ICE_SYNTH):
    """T10b polydisperse Asm4 fixture: sum over the TAMU size nodes of Gaussian lobes of 1/e half-width
    Theta_D = lambda/(pi a_D), a_D = sqrt(A_D/pi), each holding half the energy (the rest isotropic), weights
    N(D) C_sca of the exponential PSD whose sqrt(<A>/pi) = a (the T10a construction), delta_pi as the synthetic
    fixture. Returns (theta, mats, meta)."""
    import warnings
    from lidar_ms.mc import fixtures as fx
    from nurture_oe.ssp import tamuice2016 as tamu
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ds = tamu.read_block(habit, lc.TAMU_ROUGHNESS, lc.TAMU_WAVELENGTH_UM)
    D, A = ds["dmax"].values, ds["projected_area"].values
    c_sca = ds["qext"].values * A * ds["ssa"].values
    w, lam = lc.exponential_weights(D, A, a_um)
    ws = w * c_sca
    keep = ws >= POLY_WEIGHT_TAIL * ws.max()
    dropped = float(ws[~keep].sum() / ws.sum())
    ws = ws[keep] / ws[keep].sum()
    a_D = np.sqrt(A[keep] / np.pi) * 1e-6
    th_D = lc.HALO.wavelength / (np.pi * a_D)
    th = fx.angle_grid(th_D.min() / 20)
    lobe = sum(wi * fx.gaussian_lobe(th, t, 0.5, 0.0)["P11"] for wi, t in zip(ws, th_D))
    mats = fx.scalar_matrix(th, lobe, delta)
    meta = dict(fixture="polydisperse Asm4 (T10b)", habit_of_weights=habit, n_sizes=int(keep.sum()),
                weight_dropped=dropped, theta_min_rad=float(th_D.min()), theta_max_rad=float(th_D.max()),
                theta_energy_rms_rad=float(np.sqrt((ws * th_D ** 2).sum())), lam_per_um=lam, delta_pi=delta)
    return th, mats, meta


def poly_case(alpha_km, a_um):
    th, mats, meta = poly_tables(a_um)
    c = lc.Cls("ice_poly", "ice", th, mats, a_um * 1e-6, lc.near_from_matrices(th, mats), meta=meta)
    al = alpha_km * 1e-3
    n = min(lc.n_to_tau(al), int(lc.ICE_MAX_DEPTH / lc.DR))
    return lc.build_case(f"ice_poly8col_a{alpha_km:g}_r{a_um:g}", [c], [(0, 0, n, al)],
                         meta=dict(set="ice", table="poly_asm4", alpha_km=alpha_km, a_um=a_um,
                                   backscatter_class=True, test_values=True))


T11 = (("8_columns", 0.3, 20), ("8_columns", 1, 20), ("8_columns", 3, 20),
       ("plate", 0.3, 20), ("plate", 1, 20), ("plate", 3, 20))


def tamu_bk(habit, alpha_km, a_um):
    c = lc.ice_case(alpha_km, a_um, habit)
    c["meta"].update(backscatter_class=True, test_values=True)
    return c


def set_cases(name):
    if name == "t6a":
        return layered_b("8_columns") + mixed_b("8_columns")
    if name == "t6b":
        return [liq_over_ice(n, k) for k in ("synthetic", "8_columns") for n in EXT_BINS
                if not (k == "8_columns" and n == 7)]
    if name == "t10b":
        return [poly_case(al, a) for a in (20, 50) for al in (0.3, 1)]
    if name == "t11":
        return [tamu_bk(*t) for t in T11]
    if name == "tamu12":
        return [tamu_bk(h, al, a) for h in lc.TAMU_HABITS for al in (0.3, 1, 3) for a in (20, 50)
                if (h, al, a) not in T11]
    raise ValueError(name)


SETS = ("t6a", "t6b", "t10b", "t11", "tamu12")


def summary(case):
    """Cached session-B summary of a case (dict) or None."""
    import lidar_ms_mcrun as mr
    f = mr.out_dir(SUMMARY_B) / f"{case['name']}_{case['key']}.npz"
    if not f.exists():
        return None
    z = np.load(f, allow_pickle=True)
    return {k: z[k] for k in z.files}


def run_set(name, workers):
    import lidar_ms_mcrun as mr
    t0 = time.time()
    for case in set_cases(name):
        t = time.time()
        s = mr.run_case(case, EPS_PAIR, workers, log=lambda m: print(m, flush=True), summary_sub=SUMMARY_B)
        print(f"{case['name']} [{case['key']}]: {s['status']}, units {int(s['unit_converged'].sum())}/"
              f"{s['unit_converged'].size}, bins {int(s['converged'].sum())}/{int(s['mask'].sum())}, "
              f"{float(s['n_packets']):.2e} packets per run, {time.time() - t:.0f} s", flush=True)
    print(f"set {name} done in {(time.time() - t0) / 60:.1f} min", flush=True)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)
    r = sp.add_parser("run")
    r.add_argument("sets", nargs="+", choices=SETS)
    r.add_argument("--workers", type=int, default=12)
    sp.add_parser("list")
    args = ap.parse_args(argv)
    if args.cmd == "list":
        import lidar_ms_mcrun as mr
        for name in SETS:
            for c in set_cases(name):
                o = c["optics"]
                print(f"{name:7s} {c['name']:30s} {c['key']} N={o.alpha.shape[1]} eval={int(mr.eval_mask(c).sum())} "
                      f"units={len(mr.acceptance_units(c))} bk={mr.backscatter_tally(c)} wide={mr.wide_tally(c)} "
                      f"g={np.round(o.g[0, 0], 3).tolist()} omega={np.round(o.omega[0, 0], 4).tolist()}")
        return
    for name in args.sets:
        run_set(name, args.workers)


if __name__ == "__main__":
    main()

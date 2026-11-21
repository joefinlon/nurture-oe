"""M13: performance gates of `lidar_ms` (appendix C §C.4.4), timed on this machine.

| Gate  | Case                                                        | Limit              |
| Gate1 | `jvp` with `pvc`, 200 cloudy bins, 300 tangents             | 0.5 s per profile  |
| Gate2 | `simulate` with `pvc`, curtain of 3,600 x 845               | 5 s                |
| Gate3 | `jvp` with `pvc+tdts`, 200 bins, 300 tangents, wide_coarsen <= 4 | 0.5 s per profile |
| Gate4 | `mc`, 1e7 packets, polarized, all cores                     | 2 h                |

Profiles: HALO geometry [GAP G25], 15 m bins, four classes as in the `halo_*` fixtures (liquid "droplet",
ice "yang", other "isotropic", molecular); cloud values are test values. Gate1 and Gate3 are timed on a
profile of 200 bins, all cloudy (the literal case), and on 845 bins of which 200 are cloudy. Tangents are
random directions in alpha, a_eq, beta and delta of every class. Timings: median of repeats after one
warm-up. The Gate3 verdict is provisional until M12b judges the accuracy of `wide_coarsen`.

Writes docs/reports/lidar_ms_benchmark.{md,json}.
"""
from __future__ import annotations

import json
import os
import platform
import statistics
import sys
import time
from pathlib import Path

import numpy as np
import scipy

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))

from lidar_ms import (Instrument, OpticalProfile, OpticalTangent, RangeGrid, SolverConfig, __version__,  # noqa: E402
                      jvp, simulate)

HALO = Instrument.from_full_angles(532e-9, 0.8e-3, 1.0e-3)
LIMITS = dict(Gate1=0.5, Gate2=5.0, Gate3=0.5, Gate4=7200.0)
REPORTS = REPO / "docs" / "reports"


def profile(n_bins, n_cloud, P=1, seed=0, r0=9000.0):
    """P profiles of n_bins 15 m bins; n_cloud cloudy bins: ice (1 km-1, a 50 um) over liquid (20 km-1, 8 um),
    with a thin 'other' layer and molecular air everywhere; small random perturbations per profile."""
    rng = np.random.default_rng(seed)
    J = 4
    a = np.zeros((P, n_bins, J))
    i0 = (n_bins - n_cloud) // 2
    n_ice = n_cloud // 2
    a[:, i0:i0 + n_ice, 1] = 1e-3
    a[:, i0 + n_ice:i0 + n_cloud, 0] = 2e-2
    a[:, i0:i0 + 10, 2] = 1e-4
    a[..., 3] = 1e-5
    a[..., :3] *= 1 + 0.1 * rng.standard_normal((P, 1, 3))
    a = np.abs(a)
    ae = np.zeros_like(a)
    ae[..., 0], ae[..., 1], ae[..., 2] = 8e-6, 50e-6, 1e-6
    S = np.array([18.8, 30.0, 40.0, 8 * np.pi / 3])
    d = np.zeros_like(a)
    d[..., 1] = 0.4
    opt = OpticalProfile(kinds=("liquid", "ice", "other", "molecular"),
                         descriptors=("droplet", "yang", "isotropic", "isotropic"),
                         names=("droplet", "ice", "other", "air"), alpha=a, omega=np.ones_like(a),
                         g=np.broadcast_to([0.85, 0.75, 0.7, 0.0], a.shape).copy(), a_eq=ae, beta=a / S, delta=d)
    return RangeGrid(r0 + 15.0 * np.arange(n_bins)), opt


def tangents(opt, K, seed=1):
    rng = np.random.default_rng(seed)
    P, N, J = opt.shape
    kw = {}
    for nm in ("alpha", "a_eq", "beta", "delta"):
        base = getattr(opt, nm)
        kw[nm] = rng.standard_normal((P, K, N, J)) * 0.01 * np.abs(base)[:, None]
    return OpticalTangent(**kw)


def timed(fn, repeats):
    fn()                                                  # warm-up
    t = []
    for _ in range(repeats):
        t0 = time.perf_counter()
        fn()
        t.append(time.perf_counter() - t0)
    return statistics.median(t), t


def gate1_3(solver, coarsen=1, n_bins=200, n_cloud=200, repeats=5):
    g, o = profile(n_bins, n_cloud)
    tg = tangents(o, 300)
    cfg = SolverConfig(solver=solver, closure="hu", wide_coarsen=coarsen)
    return timed(lambda: jvp(g, HALO, o, tg, cfg), repeats)


def gate2(repeats=3):
    g, o = profile(845, 200, P=3600)
    cfg = SolverConfig(solver="pvc", closure="hu")
    return timed(lambda: simulate(g, HALO, o, cfg), repeats)


def gate4(workers):
    from lidar_ms import McConfig
    from lidar_ms_cases import layered_cases, liquid_case
    out = {}
    for case in (liquid_case(30, 8), layered_cases()[0]):
        cfg = SolverConfig(solver="mc", mc=McConfig(n_photons=10_000_000, chunk=200_000, polarized=True,
                                                     epsilon_ddis=0.25, workers=workers))
        t0 = time.perf_counter()
        simulate(case["grid"], case["instrument"], case["optics"], cfg, phase=case["phase"])
        out[case["name"]] = time.perf_counter() - t0
    return out


def main():
    res = dict(machine=dict(platform=platform.platform(), processor=platform.processor(), cpu_count=os.cpu_count(),
                            python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                            lidar_ms=__version__), date=time.strftime("%Y-%m-%d"))
    g1 = gate1_3("pvc")
    g1b = gate1_3("pvc", n_bins=845)
    res["Gate1"] = dict(median_s=g1[0], runs=g1[1], median_s_845_bins=g1b[0])
    print("Gate1", res["Gate1"], flush=True)
    g2 = gate2()
    res["Gate2"] = dict(median_s=g2[0], runs=g2[1])
    print("Gate2", res["Gate2"], flush=True)
    res["Gate3"] = {}
    for c in (1, 2, 4):
        g3 = gate1_3("pvc+tdts", coarsen=c, repeats=3)
        g3b = gate1_3("pvc+tdts", coarsen=c, n_bins=845, repeats=3)
        res["Gate3"][c] = dict(median_s=g3[0], runs=g3[1], median_s_845_bins=g3b[0])
        print("Gate3", c, res["Gate3"][c], flush=True)
    w = os.cpu_count() or 1
    res["Gate4"] = dict(workers=w, seconds=gate4(w))
    print("Gate4", res["Gate4"], flush=True)
    REPORTS.mkdir(parents=True, exist_ok=True)
    (REPORTS / "lidar_ms_benchmark.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()

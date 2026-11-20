"""Cases, tables and helpers for the `lidar_ms` validation campaign M12a (appendix C §C.4.5).

Shared by `scripts/lidar_ms_validation.py` and `scripts/lidar_ms_benchmark.py`. Everything here is test
configuration, not a retrieval design: cloud properties, fixtures and refractive indices are labelled test
values [DECISION D32]; the HALO geometry is the one of `CLAUDE.md` [GAP G25].

The test-only Lorenz-Mie routine and the frozen `multiscatter` inputs live under `tests/lidar_ms/`; this
module puts that directory on `sys.path` (scripts may import it; `lidar_ms` itself never does).
"""
from __future__ import annotations

import sys
from functools import lru_cache
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
TESTS = REPO / "tests" / "lidar_ms"
if str(TESTS) not in sys.path:
    sys.path.insert(0, str(TESTS))

import mie_fixture as mf  # noqa: E402
from lidar_ms import Instrument, NearBackscatter, SolverConfig, simulate  # noqa: E402
from lidar_ms.anisotropy import p_yang  # noqa: E402
from lidar_ms.compat import read_ms_input  # noqa: E402
from msref import REF_DIR  # noqa: E402

HALO = Instrument.from_full_angles(532e-9, 0.8e-3, 1.0e-3)
MIE_DX = 0.02                     # size-parameter step of the droplet tables (§C.4.5)
V_EFF = 0.1                       # Hansen-Travis effective variance of the droplet fixture (§C.6.2)
X_ICE = np.linspace(0.0, 0.5, 501)


def out_dir(sub="lidar_ms_validation"):
    """Campaign cache under `cache_dir` (never in a data store)."""
    from nurture_oe.config import cache_dir
    d = cache_dir() / sub
    d.mkdir(parents=True, exist_ok=True)
    return d


@lru_cache(maxsize=None)
def droplets(a_eq):
    """Mie droplet optics (dict of `mie_fixture.droplet_optics`) at size-parameter step 0.02, cached on disk."""
    f = out_dir("lidar_ms_validation/mie") / f"droplets_a{a_eq * 1e6:.2f}um_v{V_EFF}_dx{MIE_DX}.npz"
    if f.exists():
        z = np.load(f)
        return {k: (z[k].item() if z[k].ndim == 0 else z[k]) for k in z.files}
    d = mf.droplet_optics(a_eq=a_eq, v_eff=V_EFF, dx=MIE_DX)
    np.savez(f, **{k: np.asarray(v) for k, v in d.items()})
    return d


def droplet_near(a_eq):
    return mf.near_backscatter_table(droplets(a_eq))


def ice_yang_table(delta):
    """Yang-shaped near-180 table with constant c_perp / p = delta / (1 + delta) (the K3-K5 ice table)."""
    c0 = delta / (1 + delta)
    p = p_yang(X_ICE)
    return NearBackscatter("gamma", X_ICE, (1 - c0) * p, c0 * p)


def ref_case(name):
    return read_ms_input(REF_DIR / f"{name}.in")


def without_class(optics, j):
    a, b = np.array(optics.alpha), np.array(optics.beta)
    a[..., j] = 0.0
    b[..., j] = 0.0
    return optics.replace(alpha=a, beta=b)


def closure_deltas(grid, instrument, optics, near, j=0):
    """delta_j = beta_perp / beta_par of class j under C1 (`hu`) and C2 (`near_backscatter`), `pvc` native,
    in the bins where class j is present; with depth below the class's top [m]."""
    sel = np.flatnonzero(optics.alpha[0, :, j] > 0)
    out = {}
    for name, closure, nb in (("c1", "hu", None), ("c2", "near_backscatter", near)):
        o = simulate(grid, instrument, optics, SolverConfig(solver="pvc", closure=closure), near=nb)
        out[name] = o.beta_perp[0, sel, j] / o.beta_par[0, sel, j]
        out[name + "_flags"] = o.flags[0, sel]
    dr = grid.dr[0, sel]
    return np.cumsum(dr) - 0.5 * dr, out


def asm8_size(d, theta_max=0.1):
    """Lobe-weighted mean of 1 - P33/P11 for a droplet table: weight P11 sin(theta) over theta <= theta_max
    (the forward function that Asm8 replaces, (P22 + P33)/2 -> P11, differs by (P11 - P33)/2 for spheres)."""
    th, p11, p33 = d["theta"], d["P11"], d["P33"]
    m = th <= theta_max
    w = p11[m] * np.sin(th[m])
    return float(np.trapezoid(w * (1 - p33[m] / p11[m]), th[m]) / np.trapezoid(w, th[m]))

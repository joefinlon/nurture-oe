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


# --- campaign cases ---------------------------------------------------------------------------------------
DR = 15.0                         # bin width [m], as in the HALO `.in` fixtures
N_ABOVE = 2                       # clear (molecular-only) bins above the first cloud top
N_BELOW = 2                       # molecular-only bins below the deepest cloud bin
TAU_DEPTH = 4.0                   # clouds extend to one-way optical depth >= 4 (evaluation stops at 3)
ICE_MAX_DEPTH = 3000.0            # geometric cap on single-layer ice depth [m] (test value)
ALPHA_MOL = 1.04e-5               # molecular extinction [m-1] at 532 nm near 9 km in `halo_liquid_30` (test value)
ANGLE_TOL = 1e-9                  # rad; merged angle nodes closer than this are one node
DELTA_ICE_SYNTH = 0.4             # single-scatter delta of the synthetic ice fixture (test value)
RANGE_TOP = 9000.0                # range to the first cloud top [m] unless a case says otherwise


class Cls:
    """One particle class of a campaign case: tables (theta, mats), near-180 table, descriptor."""

    def __init__(self, name, kind, theta, mats, a_eq, near, descriptor="table", omega=1.0, meta=None):
        self.name, self.kind, self.theta, self.mats, self.a_eq = name, kind, theta, mats, a_eq
        self.near, self.descriptor, self.omega, self.meta = near, descriptor, omega, dict(meta or {})


def near_from_matrices(theta, mats, x_max=0.5, n=501):
    """NearBackscatter in gamma [rad] from a phase matrix, Eq. (C.7)."""
    x = np.linspace(0.0, x_max, n)
    th = np.pi - x
    f = {k: np.interp(th, theta, mats[k]) for k in ("P11", "P22", "P33")}
    p0 = np.interp(np.pi, theta, mats["P11"])
    return NearBackscatter("gamma", x, (2 * f["P11"] + f["P22"] - f["P33"]) / (4 * p0),
                           (2 * f["P11"] - f["P22"] + f["P33"]) / (4 * p0))


def droplet_class(a_um, name="droplet"):
    d = droplets(a_um * 1e-6)
    mats = {k: d[k] for k in ("P11", "P12", "P22", "P33", "P34", "P44")}
    return Cls(name, "liquid", d["theta"], mats, a_um * 1e-6, mf.near_backscatter_table(d))


def ice_synthetic_class(a_um, delta=DELTA_ICE_SYNTH, name="ice_synth"):
    """Synthetic depolarizing ice: Gaussian forward lobe of width lambda/(pi a) holding half the scattered
    energy, the rest isotropic, polarization elements from `fixtures.scalar_matrix` with delta_pi = delta."""
    from lidar_ms.mc import fixtures as fx
    lobe = HALO.wavelength / (np.pi * a_um * 1e-6)
    th = fx.angle_grid(lobe / 20)
    mats = fx.gaussian_lobe(th, lobe, lobe_fraction=0.5, delta_pi=delta)
    return Cls(name, "ice", th, mats, a_um * 1e-6, near_from_matrices(th, mats))


def molecular_class():
    from lidar_ms.mc import fixtures as fx
    th = np.linspace(0.0, np.pi, 1801)
    return Cls("air", "molecular", th, fx.rayleigh(th), 0.0, None, descriptor="isotropic")


def merge_angles(*grids, tol=ANGLE_TOL):
    """Sorted union of angle grids [rad], dropping a node within `tol` of the node before it. Grids that
    hold the same angle computed two ways (e.g. deg2rad of a native node and a refined node) would
    otherwise leave intervals of ~1e-18 rad, which the table refinement of `mc` turns into zero widths."""
    t = np.unique(np.concatenate(grids))
    return t[np.concatenate([[True], np.diff(t) > tol])]


def build_case(name, classes, layers, range_top=RANGE_TOP, n_bins=None, meta=None):
    """Campaign case on 15 m bins with molecular extinction everywhere.

    classes : list of Cls (particulate); the molecular class is appended.
    layers : list of (class index, first cloud bin counted from the first cloud top, n bins, alpha [m-1]).
    Returns dict(grid, optics, phase, near, tau_mid, cloud, name, instrument, meta).
    """
    from lidar_ms import OpticalProfile, PhaseTables, RangeGrid
    from lidar_ms.mc import fixtures as fx
    from lidar_ms.mc import tables as tb
    cls = list(classes) + [molecular_class()]
    J = len(cls)
    last = max(i0 + n for _, i0, n, _ in layers)
    N = n_bins or (N_ABOVE + last + N_BELOW)
    r = range_top - N_ABOVE * DR + DR * (np.arange(N) + 0.5)
    a = np.zeros((N, J))
    for j, i0, n, al in layers:
        a[N_ABOVE + i0:N_ABOVE + i0 + n, j] += al
    a[:, -1] = ALPHA_MOL
    theta = merge_angles(*[c.theta for c in cls])
    # 4x nodes through the forward region: the piecewise-linear tables are unchanged, but the trapezoid check
    # of PhaseTables then agrees with the closed-form integral that the Monte Carlo samples (< 1e-3)
    theta = merge_angles(tb.refine(theta[theta <= 0.35], 4), theta)
    mats = []
    for c in cls:
        m = {k: np.interp(theta, c.theta, v) for k, v in c.mats.items()}
        sc = 2.0 / fx.sphere_integral(theta, m["P11"])
        mats.append({k: v * sc for k, v in m.items()})
    ph = PhaseTables(theta=theta, type_index=np.tile(np.arange(J), (N, 1)), **fx.stack(*mats))
    sh = (1, N, J)
    ae = np.broadcast_to(np.array([c.a_eq for c in cls]), sh).copy()
    g = np.broadcast_to(np.array([fx.asymmetry(theta, m["P11"]) for m in mats]), sh).copy()
    dpi = np.array([(m["P11"][-1] - m["P22"][-1]) / (m["P11"][-1] + m["P22"][-1]) for m in mats])
    dpi[-1] = 0.0
    om = np.broadcast_to(np.array([c.omega for c in cls]), sh).copy()
    opt = OpticalProfile(kinds=tuple(c.kind for c in cls), descriptors=tuple(c.descriptor for c in cls),
                         names=tuple(c.name for c in cls), alpha=a[None], omega=om, g=g, a_eq=ae,
                         beta=np.zeros(sh), delta=np.broadcast_to(dpi, sh).copy(),
                         near_index=np.zeros(sh, np.int64))
    opt = opt.replace(beta=tb.backscatter_from_tables(a, om[0], ph)[None])
    at = a.sum(-1)
    tau = np.cumsum(at * DR) - 0.5 * at * DR
    near = {c.name: c.near for c in cls if c.near is not None}
    import hashlib
    h = hashlib.sha1()
    for arr in (r, opt.alpha, opt.beta, opt.omega, opt.a_eq, ph.theta, ph.P11, ph.P22, ph.P33, ph.P34, ph.P44):
        h.update(np.ascontiguousarray(arr, dtype=float).tobytes())
    return dict(grid=RangeGrid(r), optics=opt, phase=ph, near=near, tau_mid=tau, cloud=a[:, :-1].sum(-1) > 0,
                key=h.hexdigest()[:10],
                name=name, instrument=HALO,
                meta=dict(meta or {}, range_top_m=range_top, classes={c.name: c.meta for c in cls if c.meta}))


def n_to_tau(alpha, tau=TAU_DEPTH):
    return int(np.ceil(tau / (alpha * DR) - 1e-9))


def liquid_case(alpha_km, a_um, range_top_m=RANGE_TOP):
    """Liquid set (§C.4.5): Mie droplets from cloud top to one-way tau >= 4."""
    al = alpha_km * 1e-3
    return build_case(f"liq_a{alpha_km:g}_r{a_um:g}_R{range_top_m / 1e3:g}km", [droplet_class(a_um)],
                      [(0, 0, n_to_tau(al), al)], range_top=range_top_m,
                      meta=dict(set="liquid", alpha_km=alpha_km, a_um=a_um))


def ice_case(alpha_km, a_um, table="synthetic"):
    """Ice set (§C.4.5): one ice layer to one-way tau >= 4 or 3 km deep, whichever is shallower.
    table: "synthetic" or a TAMUice2016 habit (Rough050, exponential PSD in D_max)."""
    al = alpha_km * 1e-3
    n = min(n_to_tau(al), int(ICE_MAX_DEPTH / DR))
    c = ice_synthetic_class(a_um) if table == "synthetic" else tamu_ice_class(table, a_um)
    return build_case(f"ice_{table}_a{alpha_km:g}_r{a_um:g}", [c], [(0, 0, n, al)],
                      meta=dict(set="ice", table=table, alpha_km=alpha_km, a_um=a_um))


# --- TAMUice2016 bulk tables (test configuration, not the S1 LUT design) ---------------------------------
TAMU_WAVELENGTH_UM = 0.532        # requested; the reader uses the native 0.53 um [GAP G20]
TAMU_ROUGHNESS = "Rough050"
TAMU_HABITS = ("8_columns", "single_column", "plate")


def exponential_weights(dmax, area, a_um):
    """Quadrature weights of N(D) ~ exp(-lam D) on the native D_max nodes (trapezoid in D), with lam such
    that sqrt(<A>/pi) = a (area-equivalent radius of the PSD-mean projected area, the a_eq definition of the
    droplet fixture). Returns (weights, lam [1/um])."""
    from scipy.optimize import brentq
    dw = np.gradient(dmax)                                 # trapezoid-like node weights on the irregular grid

    def resid(loglam):
        n = np.exp(-np.exp(loglam) * dmax) * dw
        return np.sqrt((n * area).sum() / n.sum() / np.pi) - a_um
    loglam = brentq(resid, np.log(1e-5), np.log(5.0))
    lam = float(np.exp(loglam))
    return np.exp(-lam * dmax) * dw, lam


@lru_cache(maxsize=None)
def tamu_bulk(habit, a_um, roughness=TAMU_ROUGHNESS):
    """PSD-averaged TAMUice2016 phase matrix at 0.53 um: weights N(D) C_sca(D); P11 renormalized to
    int P11 sin = 2 on the native grid (factor reported). Returns (theta [rad], mats, omega, meta)."""
    from lidar_ms.mc import fixtures as fx
    from nurture_oe.ssp import tamuice2016 as tamu
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ds = tamu.read_block(habit, roughness, TAMU_WAVELENGTH_UM)
    m = tamu.mueller_elements(ds)
    D, A = ds["dmax"].values, ds["projected_area"].values
    w, lam = exponential_weights(D, A, a_um)
    c_ext = ds["qext"].values * A
    c_sca = c_ext * ds["ssa"].values
    ws = w * c_sca
    th = np.deg2rad(ds["angle"].values)
    mats = {k: (ws[:, None] * v).sum(0) / ws.sum() for k, v in m.items()}
    norm = float(fx.sphere_integral(th, mats["P11"]))
    mats = {k: v * 2.0 / norm for k, v in mats.items()}
    omega = float((w * c_sca).sum() / (w * c_ext).sum())
    d_pi = float((mats["P11"][-1] - mats["P22"][-1]) / (mats["P11"][-1] + mats["P22"][-1]))
    meta = dict(habit=habit, roughness=roughness, wavelength_um=float(ds.attrs["wavelength_um"]), lam_per_um=lam,
                mean_dmax_um=float((w * D).sum() / w.sum()), p11_norm_before=norm / 2.0, omega=omega, delta_pi=d_pi,
                lidar_ratio_sr=float(4 * np.pi / (omega * mats["P11"][-1])), psd="exponential in D_max (gamma mu = 0)")
    return th, mats, omega, meta


def tamu_ice_class(habit, a_um, name=None):
    th, mats, omega, meta = tamu_bulk(habit, a_um)
    return Cls(name or f"ice_{habit}", "ice", th, mats, a_um * 1e-6, near_from_matrices(th, mats), omega=omega,
               meta=meta)


def layered_cases():
    """Layered set (§C.4.5), test values: (1) ice (1 km-1, a 50 um, 2 km, tau 2) over liquid (30 km-1, 8 um,
    to tau >= 4 below the ice), as `halo_ice_over_liquid`; (2) liquid (10 km-1, 8 um, 105 m, tau 1.05) over
    the same ice to tau >= 4; (3) two liquid layers (30 km-1, 8 um), the first 45 m (tau 1.35), the second
    300 m (20 bins) below its base, to tau >= 4."""
    drop, ice = droplet_class(8), ice_synthetic_class(50)
    n_ice = int(2000 / DR)
    out = [build_case("lay_ice_over_liq", [drop, ice], [(1, 0, n_ice, 1e-3), (0, n_ice, n_to_tau(0.03, 2.0), 0.03)],
                      meta=dict(set="layered"))]
    n_l = 7
    out.append(build_case("lay_liq_over_ice", [drop, ice],
                          [(0, 0, n_l, 0.01), (1, n_l, n_to_tau(1e-3, TAU_DEPTH - n_l * DR * 0.01), 1e-3)],
                          meta=dict(set="layered")))
    out.append(build_case("lay_two_liquid", [drop], [(0, 0, 3, 0.03), (0, 23, n_to_tau(0.03, TAU_DEPTH - 1.35), 0.03)],
                          meta=dict(set="layered")))
    return out


def mixed_cases(total_km=10.0):
    """Mixed set (§C.4.5): every cloud bin holds liquid (8 um) and ice (50 um) at extinction ratios 10:1,
    1:1, 1:10, total 10 km-1, to tau >= 4."""
    drop, ice = droplet_class(8), ice_synthetic_class(50)
    al = total_km * 1e-3
    out = []
    for rl, ri in ((10, 1), (1, 1), (1, 10)):
        fl = rl / (rl + ri)
        n = n_to_tau(al)
        out.append(build_case(f"mix_{rl}to{ri}", [drop, ice], [(0, 0, n, al * fl), (1, 0, n, al * (1 - fl))],
                              meta=dict(set="mixed", ratio=f"{rl}:{ri}")))
    return out


def stage1_liquid_cases():
    cases = [liquid_case(a, r) for a in (5, 10, 30, 60) for r in (5, 8, 12)]
    cases += [liquid_case(a, 8, R) for a in (10, 30) for R in (3000.0, 6000.0, 12000.0)]
    return cases

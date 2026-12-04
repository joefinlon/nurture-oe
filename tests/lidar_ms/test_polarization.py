"""Depolarization closures: K1-K6 and J4 (appendix C §C.4.3). K5 uses the Mie fixture (milestone M9)."""
import numpy as np
import pytest

from lidar_ms import (Instrument, NearBackscatter, OpticalProfile, OpticalTangent, RangeGrid, SolverConfig,
                      check_jvp, simulate)
from lidar_ms.anisotropy import class_factor, p_droplet, p_yang, table_factor
from lidar_ms.compat import read_ms_input
from lidar_ms.constants import FLAG_BITS
from msref import FROZEN_DIR, REF_DIR

HALO = Instrument.from_full_angles(532e-9, 0.8e-3, 1.0e-3)
PVC = SolverConfig(solver="pvc")                            # default closure: C2 (from 2026-12-02, [D26])
C1 = SolverConfig(solver="pvc", closure="hu")
AUTO = SolverConfig(solver="pvc", closure="auto")
X_DROP = 10.0 * (np.arange(301) / 300.0) ** 2              # gamma / Theta
SPHERE = NearBackscatter("gamma_over_theta", X_DROP, p_droplet(X_DROP), np.zeros(X_DROP.size))
X_ICE = np.linspace(0.0, 0.5, 501)                          # gamma, rad


def ice_table(delta):
    c0 = delta / (1 + delta)
    p = p_yang(X_ICE)
    return NearBackscatter("gamma", X_ICE, (1 - c0) * p, c0 * p)


def case(name):
    return read_ms_input(REF_DIR / f"{name}.in")


def ice_over_liquid(delta_ice=0.4):
    """`halo_ice_over_liquid`: the ice layer is the file's isotropic ('other') particulate class."""
    c = case("halo_ice_over_liquid")
    d = np.array(c.optics.delta)
    d[..., 2] = delta_ice
    return c, c.optics.replace(delta=d)


def delta_acc(out, j=0):
    dr = np.diff(out.r[0]).mean()
    ip = np.cumsum(out.beta_perp[0, :, j]) * dr
    ia = np.cumsum(out.beta_par[0, :, j]) * dr
    with np.errstate(invalid="ignore", divide="ignore"):
        return ip / ia


# --- K1, K2 ---------------------------------------------------------------------------------------
def test_k1_c1_identity():
    c = case("halo_liquid_30")
    out = simulate(c.grid, c.instrument, c.optics, SolverConfig(solver="pvc", closure="hu"))
    cl = c.optics.alpha[0, :, 0] > 0
    a_s = out.a_s[0, cl]
    np.testing.assert_allclose(delta_acc(out)[cl], (1 - np.sqrt(a_s)) / (1 + np.sqrt(a_s)), rtol=1e-12)


def test_k2_c1_halo_liquid_30():
    """K2 freezes C1 (now a diagnostic, selected explicitly); unchanged by the C2 default."""
    c = case("halo_liquid_30")
    out = simulate(c.grid, c.instrument, c.optics, C1)
    assert list(out.closure_used) == ["hu"]
    cl = np.flatnonzero(c.optics.alpha[0, :, 0] > 0)
    with np.errstate(invalid="ignore"):
        d = out.beta_perp[0, :, 0] / out.beta_par[0, :, 0]
    assert out.a_s[0, cl[-1]] == pytest.approx(0.635, abs=0.005)
    depth = 1500.0 - c.z + 7.5
    for dep, val in {7.5: 0.034, 37.5: 0.180, 67.5: 0.293, 97.5: 0.360}.items():
        assert d[np.isclose(depth, dep)][0] == pytest.approx(val, abs=0.005)
    fz = np.loadtxt(FROZEN_DIR / "halo_liquid_30_c1_native.csv", delimiter=",")
    gate = fz[:, 0].astype(int)
    np.testing.assert_allclose(d[gate], fz[:, 2], rtol=1e-10)
    np.testing.assert_allclose(out.a_s[0, gate], fz[:, 3], rtol=1e-10)


# --- K3 ----------------------------------------------------------------------------------------------
def test_k3_c1_under_ice():
    c, opt = ice_over_liquid()
    out = simulate(c.grid, c.instrument, opt, SolverConfig(solver="pvc", closure="hu"))
    liq = np.flatnonzero(opt.alpha[0, :, 0] > 0)
    bit3 = 1 << FLAG_BITS["C1_UNDER_OTHER_LOBE"]
    assert np.all(out.flags[0, liq] & bit3)
    assert not np.any(out.flags[0, opt.alpha[0, :, 0] == 0] & bit3)
    assert delta_acc(out)[liq[0]] == pytest.approx(0.33, abs=0.01)


def test_k3_auto_selection():
    """The v1.14 rule, kept as closure="auto" (not the default since 2026-12-02)."""
    c, opt = ice_over_liquid()
    tables = {"droplet": SPHERE, "isotropic": ice_table(0.4)}
    with_t = simulate(c.grid, c.instrument, opt, AUTO, near=tables)
    without = simulate(c.grid, c.instrument, opt, AUTO)
    assert list(with_t.closure_used) == ["near_backscatter"]
    assert list(without.closure_used) == ["hu"]
    liq = opt.alpha[0, :, 0] > 0
    assert np.all(without.flags[0, liq] & (1 << FLAG_BITS["C1_UNDER_OTHER_LOBE"]))
    assert not np.any(with_t.flags[0] & (1 << FLAG_BITS["C1_UNDER_OTHER_LOBE"]))
    # liquid only -> C1; no liquid and no tables -> single-scatter split
    assert list(simulate(*case_parts("halo_liquid_30"), AUTO).closure_used) == ["hu"]
    noliq = opt.replace(alpha=opt.alpha * np.array([0, 1, 1, 1]), beta=opt.beta * np.array([0, 1, 1, 1]))
    assert list(simulate(c.grid, c.instrument, noliq, AUTO).closure_used) == ["none"]
    assert list(simulate(c.grid, c.instrument, noliq, AUTO, near={"isotropic": ice_table(0.4)}).closure_used) \
        == ["near_backscatter"]


def test_default_closure_is_c2():
    """[D26] amended 2026-12-02: C2 for every profile type; without any near-180 table the split is the
    single-scatter one and closure_used says "none" (C1 is never substituted)."""
    assert SolverConfig().closure == "near_backscatter"
    c, opt = ice_over_liquid()
    tables = {"droplet": SPHERE, "isotropic": ice_table(0.4)}
    explicit = simulate(c.grid, c.instrument, opt, SolverConfig(solver="pvc", closure="near_backscatter"), near=tables)
    default = simulate(c.grid, c.instrument, opt, PVC, near=tables)
    assert list(default.closure_used) == ["near_backscatter"]
    np.testing.assert_array_equal(default.beta_perp, explicit.beta_perp)
    liq_only = simulate(*case_parts("halo_liquid_30"), PVC, near={"droplet": SPHERE})
    assert list(liq_only.closure_used) == ["near_backscatter"]
    bare = simulate(*case_parts("halo_liquid_30"), PVC)
    assert list(bare.closure_used) == ["none"]
    np.testing.assert_allclose(bare.beta_perp[0, :, 0], 0.0, atol=0.0)       # droplets: delta_j = 0
    assert not bare.flags.any()


def case_parts(name):
    c = case(name)
    return c.grid, c.instrument, c.optics


# --- K4 ----------------------------------------------------------------------------------------------
def test_k4_components_sum_to_total():
    tab = ice_table(0.4)
    g2 = np.logspace(-8, -1, 30)
    tot, _ = class_factor("table", "ice", g2, 1.0, tab, None, "total")
    par, _ = class_factor("table", "ice", g2, 1.0, tab, None, "par")
    perp, _ = class_factor("table", "ice", g2, 1.0, tab, None, "perp")
    np.testing.assert_allclose(par + perp, tot, rtol=1e-10)


def test_k4_vanishing_ms_returns_single_scatter_delta():
    c, opt = ice_over_liquid(0.4)
    tiny = Instrument(532e-9, 1e-9, 1e-9)
    out = simulate(c.grid, tiny, opt, SolverConfig(solver="pvc", closure="near_backscatter"),
                   near={"droplet": SPHERE, "isotropic": ice_table(0.4)})
    ice = opt.alpha[0, :, 2] > 0
    tb = out.total_by_class[0, ice, 2]
    np.testing.assert_allclose(out.beta_perp[0, ice, 2] / tb, 0.4 / 1.4, rtol=1e-10)
    liq = opt.alpha[0, :, 0] > 0
    np.testing.assert_allclose(out.beta_perp[0, liq, 0], 0.0, atol=1e-10 * tb.max())


def test_k4_sphere_zero_cross_pol_in_single_scattering():
    c, opt = ice_over_liquid(0.4)
    out = simulate(c.grid, c.instrument, opt, SolverConfig(solver="single", closure="near_backscatter"),
                   near={"droplet": SPHERE, "isotropic": ice_table(0.4)})
    assert np.all(out.beta_perp[0, :, 0] == 0)


def test_k4_rayleigh_table():
    g = np.linspace(0.0, 0.3, 3001)
    cg = np.cos(g)
    c_par = (2.25 * (1 + cg ** 2) + 1.5 * cg) / 6.0         # (C.7) with Rayleigh P11, P22, P33 at pi - gamma
    c_perp = (1 - cg) ** 2 / 8.0
    NearBackscatter("gamma", g, c_par, c_perp)
    g2 = np.logspace(-8, -3, 40)
    F, _ = table_factor(g2, g, np.broadcast_to(c_perp, (g2.size, g.size)))
    assert np.all(F <= 1e-6)


# --- K5 ----------------------------------------------------------------------------------------------
K5_DEPTHS = (7.5, 22.5, 37.5, 52.5)                         # m below liquid top: the first four liquid bins
K5_FROZEN = (0.067, 0.19, 0.29, 0.36)                       # C2 under ice, appendix C §C.4.3 (2026-11-16)


def k5_profiles(with_ice=True):
    """delta_liq per liquid bin of `halo_ice_over_liquid` under C2 (Mie droplet table) and C1, with the ice
    layer present or removed (K5b). Returns (depth below liquid top [m], {"c2": ..., "c1": ...})."""
    import mie_fixture as mf
    c, opt = ice_over_liquid(0.4)
    if not with_ice:
        a = np.array(opt.alpha)
        a[..., 2] = 0.0
        b = np.array(opt.beta)
        b[..., 2] = 0.0
        opt = opt.replace(alpha=a, beta=b)
    liq = np.flatnonzero(opt.alpha[0, :, 0] > 0)
    drop = mf.near_backscatter_table(mf.droplet_optics(a_eq=float(opt.a_eq[0, liq[0], 0])))
    out = {}
    for name, closure, near in (("c2", "near_backscatter", {"droplet": drop, "isotropic": ice_table(0.4)}),
                                ("c1", "hu", None)):
        o = simulate(c.grid, c.instrument, opt, SolverConfig(solver="pvc", closure=closure), near=near)
        out[name] = o.beta_perp[0, liq, 0] / o.beta_par[0, liq, 0]
    dr = c.grid.dr[0, liq]
    return np.cumsum(dr) - 0.5 * dr, out


def test_k5_c2_under_ice_frozen():
    """K5 (redefined 2026-11-16): regression on the frozen C2 values under ice, 0.005 abs."""
    depth, d = k5_profiles()
    np.testing.assert_allclose(depth[:4], K5_DEPTHS)
    np.testing.assert_allclose(d["c2"][:4], K5_FROZEN, atol=0.005)
    assert d["c1"][0] == pytest.approx(0.3265, abs=1e-3)       # the C1 value it was compared with


def test_k5b_ice_induced_increment_reported():
    """K5b (reported, no tolerance): C2 under ice minus C2 on the same liquid alone, at the same depths.
    The values are printed (pytest -s) and tabulated by `scripts/lidar_ms_validation.py kickoff`."""
    depth, ice = k5_profiles(with_ice=True)
    _, alone = k5_profiles(with_ice=False)
    inc = ice["c2"] - alone["c2"]
    assert np.all(np.isfinite(inc))
    print("\nK5b: depth [m], C2 under ice, C2 liquid alone, increment")
    for row in zip(depth[:6], ice["c2"][:6], alone["c2"][:6], inc[:6]):
        print("  %6.1f  %.4f  %.4f  %+.4f" % row)


# --- K6 ----------------------------------------------------------------------------------------------
def _liquid(segs, n=200, r0=9000.0, desc=("droplet",), a_eq=8e-6, extra=None):
    J = len(desc) + 1
    sh = (1, n, J)
    a = np.zeros(sh)
    for j, (i0, i1, al) in segs:
        a[0, i0:i1, j] = al
    a[0, :, -1] = 1e-5
    b = a / 18.8
    b[..., -1] = 1e-5 * 3 / (8 * np.pi)
    kinds = tuple(extra or ["liquid"] * len(desc)) + ("molecular",)
    ae = np.full(sh, a_eq) if np.isscalar(a_eq) else np.broadcast_to(np.asarray(a_eq), sh).copy()
    d = np.zeros(sh)
    return RangeGrid(r0 + 15.0 * np.arange(n)), OpticalProfile(
        kinds=kinds, descriptors=tuple(desc) + ("isotropic",), names=tuple(f"c{j}" for j in range(J)),
        alpha=a, omega=np.ones(sh), g=np.full(sh, 0.85), a_eq=ae, beta=b, delta=d)


PATH = SolverConfig(solver="pvc", closure="none", lobe_path_tau_min=0.1)   # 0.1: a test value, not a default


def _flags(grid, opt, config=PVC, near=None, inst=HALO):
    return int(np.bitwise_or.reduce(simulate(grid, inst, opt, config, near=near).flags[0]))


def _k6_cases():
    rise = NearBackscatter("gamma", np.array([0, 1e-3, 1.0]), np.array([1.0, 8, 8]), np.zeros(3))
    spike = NearBackscatter("gamma", np.array([0, 1e-4, 1.0]), np.array([1.0, 0, 0]), np.zeros(3))
    short = NearBackscatter("gamma", np.linspace(0, 0.005, 11), 0.7 * p_yang(np.linspace(0, 0.005, 11)),
                            0.3 * p_yang(np.linspace(0, 0.005, 11)))
    none = SolverConfig(solver="pvc", closure="none")
    del spike                                     # bit 2 was C1_NEGATIVE until 2026-12-02 ([O41] closed)
    return {
        # p > 1 away from pi drives A_s below 0.144 (not reachable with closed-form descriptors)
        # C1 bits (0, 1, 3) are diagnostics from 2026-12-02: raised where C1 is selected or diagnosed
        "C1_DELTA_RANGE": lambda: _flags(*_liquid([(0, (20, 40, 0.03))], desc=("table",)), config=C1,
                                         near={"c0": rise}),
        "C1_SMALL_FOOTPRINT": lambda: _flags(*_liquid([(0, (20, 40, 0.03))], r0=1700.0), config=C1),
        # liquid (8 um, Theta 21 mrad) above ice (100 um, 1.7 mrad), never in one bin (so not bit 4);
        # both above tau_min = 0.1 on the path to the ice bins
        "LOBE_SCALE_PATH": lambda: _flags(*_liquid([(0, (20, 40, 0.005)), (1, (40, 60, 0.001))],
                                                   desc=("droplet", "isotropic"), extra=["liquid", "ice"],
                                                   a_eq=np.array([8e-6, 100e-6, 1e-5])), config=PATH),
        "C1_UNDER_OTHER_LOBE": lambda: _flags(*_liquid([(0, (40, 60, 0.03)), (1, (10, 30, 0.001))],
                                                       desc=("droplet", "isotropic"), extra=["liquid", "ice"],
                                                       a_eq=np.array([8e-6, 50e-6, 1e-5])), config=C1),
        "LOBE_MIXTURE": lambda: _flags(*_liquid([(0, (20, 40, 0.005)), (1, (20, 40, 0.001))],
                                                desc=("droplet", "isotropic"), extra=["liquid", "ice"],
                                                a_eq=np.array([8e-6, 100e-6, 1e-5])), config=none),
        "TABLE_EXTRAPOLATED": lambda: _flags(*_liquid([(0, (20, 60, 0.002))], desc=("table",), extra=["ice"],
                                                      a_eq=50e-6), config=none, near={"c0": short}),
        "EXTINGUISHED": lambda: _flags(*_liquid([(0, (20, 120, 0.02))], desc=("isotropic",), extra=["ice"],
                                                a_eq=50e-6), config=none),
    }


@pytest.mark.parametrize("name", list(_k6_cases()))
def test_k6_each_flag_alone(name):
    assert _k6_cases()[name]() == 1 << FLAG_BITS[name]


def test_k6_clean_case_raises_nothing():
    c = case("halo_liquid_30")
    assert not simulate(c.grid, c.instrument, c.optics, PVC).flags.any()
    assert not simulate(c.grid, c.instrument, c.optics, PATH).flags.any()


def _two_layers(top, bottom, a_top, a_bottom, n=200):
    """Class 0 in bins `top`, class 1 in bins `bottom` (each (i0, i1, alpha)), liquid/ice kinds."""
    return _liquid([(0, top), (1, bottom)], n=n, desc=("droplet", "isotropic"), extra=["liquid", "ice"],
                   a_eq=np.array([a_top, a_bottom, 1e-5]))


def test_k6_lobe_scale_path_details():
    """Bit 2: raised from the first bin where both classes exceed tau_min on the path (bin included) to the
    end of the profile, in either order; not raised without a threshold (no default value, [O43]), when one
    class stays below it, or when the lobe widths differ by a factor of 3 or less."""
    bit2 = 1 << FLAG_BITS["LOBE_SCALE_PATH"]
    g, o = _two_layers((20, 40, 0.005), (40, 60, 0.001), 8e-6, 100e-6)
    f = simulate(g, HALO, o, PATH).flags[0] & bit2
    first = np.flatnonzero(f)[0]
    assert first > 40 and np.all(f[first:]) and not np.any(f[:first])
    tau_ice = np.cumsum(o.alpha[0, :, 1] * 15.0)
    assert tau_ice[first] > 0.1 >= tau_ice[first - 1]
    assert not np.any(simulate(g, HALO, o, PVC).flags[0] & bit2)                     # None: off
    strict = SolverConfig(solver="pvc", closure="none", lobe_path_tau_min=0.5)        # ice tau 0.3 < 0.5
    assert not np.any(simulate(g, HALO, o, strict).flags[0] & bit2)
    g2, o2 = _two_layers((20, 40, 0.001), (40, 60, 0.005), 100e-6, 8e-6)              # ice above liquid
    f2 = simulate(g2, HALO, o2, PATH).flags[0] & bit2
    assert np.flatnonzero(f2)[0] > 40 and not np.any(f2[:41])
    g3, o3 = _two_layers((20, 40, 0.005), (40, 60, 0.005), 8e-6, 20e-6)               # ratio 2.5
    assert not np.any(simulate(g3, HALO, o3, PATH).flags[0] & bit2)
    with pytest.raises(ValueError):
        SolverConfig(lobe_path_tau_min=-1.0)


def test_k6_diagnose_closures_returns_c1_bits():
    c, opt = ice_over_liquid()
    tables = {"droplet": SPHERE, "isotropic": ice_table(0.4)}
    bit3 = 1 << FLAG_BITS["C1_UNDER_OTHER_LOBE"]
    plain = simulate(c.grid, c.instrument, opt, PVC, near=tables)
    diag = simulate(c.grid, c.instrument, opt, SolverConfig(solver="pvc", diagnose_closures=True), near=tables)
    liq = opt.alpha[0, :, 0] > 0
    assert not np.any(plain.flags[0] & bit3) and np.all(diag.flags[0, liq] & bit3)
    np.testing.assert_array_equal(plain.beta_perp, diag.beta_perp)


# --- J4 ----------------------------------------------------------------------------------------------
def _tangents(opt, K=3, seed=0):
    rng = np.random.default_rng(seed)
    P, N, J = opt.shape
    return OpticalTangent(alpha=np.real(opt.alpha)[:, None] * rng.standard_normal((P, K, N, J)),
                          a_eq=np.real(opt.a_eq)[:, None] * rng.standard_normal((P, K, N, J)),
                          beta=np.real(opt.beta)[:, None] * rng.standard_normal((P, K, N, J)),
                          delta=0.05 * rng.standard_normal((P, K, N, J)) * (np.real(opt.delta)[:, None] > 0))


def test_j4_through_c1():
    c = case("halo_liquid_30")
    err = check_jvp(c.grid, c.instrument, c.optics, _tangents(c.optics), SolverConfig(solver="pvc", closure="hu"))
    assert err <= 1e-6, err


def test_j4_through_c2():
    c, opt = ice_over_liquid(0.4)
    err = check_jvp(c.grid, c.instrument, opt, _tangents(opt), SolverConfig(solver="pvc", closure="near_backscatter"),
                    near={"droplet": SPHERE, "isotropic": ice_table(0.4)})
    assert err <= 1e-6, err


def test_diagnose_closures_returns_the_other_split():
    c, opt = ice_over_liquid(0.4)
    tables = {"droplet": SPHERE, "isotropic": ice_table(0.4)}
    out = simulate(c.grid, c.instrument, opt, SolverConfig(solver="pvc", diagnose_closures=True), near=tables)
    hu = simulate(c.grid, c.instrument, opt, SolverConfig(solver="pvc", closure="hu"), near=tables)
    assert list(out.closure_used) == ["near_backscatter"] and list(out.diagnostic["closure"]) == ["hu"]
    np.testing.assert_allclose(out.diagnostic["beta_perp"], hu.beta_perp, rtol=1e-14)

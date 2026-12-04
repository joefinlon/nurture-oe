"""Solver `mc`: T13 tally of paths touched by a wide-lobe class (McConfig.wide_classes; M12c A step 2(f)).

The packet carries St, the part of its Stokes vector (scalar: the intensity share) carried by paths that were
scattered at least once by a class in `wide_classes`. At each collision the untouched part scattered by a
wide class becomes touched (its share of the mixture matrix at the realised angle); the local estimate books
the contribution made with St in place of S as `touched`. No random numbers are drawn.
"""
import numpy as np
import pytest

from lidar_ms import McConfig
from lidar_ms.mc import driver as dv
from mc_cases import lobe_case


def _run(wide, polarized, n=40_000, case="halo_liquid_30_iso", backscatter_class=False):
    grid, inst, opt, ph, _ = lobe_case(case)
    mc = McConfig(n_photons=n, n_batches=4, chunk=10_000, polarized=polarized, epsilon_ddis=0.25,
                  wide_classes=wide, backscatter_class=backscatter_class)
    return dv.run_profile(grid.r[0], opt.alpha[0], opt.omega[0], opt.a_eq[0], opt.kinds, ph, inst, mc, 0.1)


@pytest.mark.parametrize("polarized", [False, True])
def test_tally_leaves_other_tallies_bit_identical(polarized):
    a = _run((), polarized, backscatter_class=True)
    b = _run((3,), polarized, backscatter_class=True)
    for k in ("beta", "batches", "events", "events_batches", "peak_raw", "total_raw", "backscatter",
              "backscatter_batches"):
        np.testing.assert_array_equal(a[k], b[k], err_msg=k)
    assert "touched" not in a and b["touched"].shape == b["beta"].shape
    assert b["touched_batches"].shape == b["batches"].shape


@pytest.mark.parametrize("polarized", [False, True])
def test_order1_untouched_and_touched_within_total(polarized):
    """Order 1 has no earlier collision; the touched intensity lies in [0, total] per bin, class and order
    (air, Rayleigh, as the wide class of a particulate cloud in class 2: a small but non-zero part)."""
    b = _run((3,), polarized)
    t, s = b["touched"].sum(-1), b["beta"].sum(-1)
    scale = s.max()
    assert np.all(t[:, :, 0] == 0)
    assert np.all(t >= -1e-12 * scale) and np.all(t <= s + 1e-12 * scale)
    frac = t[:, :, 1:].sum() / s[:, :, 1:].sum()
    assert 0 < frac < 0.5, frac


@pytest.mark.parametrize("polarized", [False, True])
def test_all_classes_wide_touch_every_multiple_scatter(polarized):
    """If every class is wide, every path with an earlier collision is touched: touched = beta for orders
    >= 2, per batch, and 0 for order 1."""
    b = _run((0, 1, 2, 3), polarized)
    scale = b["beta"].max()
    np.testing.assert_allclose(b["touched_batches"][:, :, :, 1:], b["batches"][:, :, :, 1:], rtol=0,
                               atol=1e-12 * scale)
    assert np.all(b["touched"][:, :, 0] == 0)


def test_empty_wide_class_touches_nothing():
    """A wide class with no extinction anywhere (class 0 is unused in this case) touches no path."""
    grid, inst, opt, ph, _ = lobe_case("halo_liquid_30_iso")
    assert not np.any(opt.alpha[0, :, 0] > 0)
    b = _run((0,), True)
    assert np.all(b["touched"] == 0)


def test_config_validation():
    with pytest.raises(ValueError):
        McConfig(wide_classes=(-1,))
    with pytest.raises(ValueError):
        McConfig(wide_classes=(1, 1))
    assert McConfig().wide_classes == ()
    grid, inst, opt, ph, _ = lobe_case("halo_liquid_30_iso")
    with pytest.raises(ValueError, match="wide_classes"):
        dv.run_profile(grid.r[0], opt.alpha[0], opt.omega[0], opt.a_eq[0], opt.kinds, ph, inst,
                       McConfig(n_photons=100, n_batches=2, wide_classes=(4,)), 0.1)

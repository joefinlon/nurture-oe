"""Solver `mc`: tally by backscatter class (McConfig.backscatter_class; Joe, 2026-11-20).

The local estimate of §C.2.7 books a contribution under the class of the last collision; `pvc` (and an HSRL)
books it under the class of the near-180 event. The extra tally books it under the class of the last
large-angle event (angle > theta_max), carried in the packet as a Stokes vector split by class.
"""
import os

import numpy as np
import pytest

from lidar_ms import McConfig
from lidar_ms.mc import driver as dv
from lidar_ms.mc import fixtures as fx
from lidar_ms.mc import tables as tb
from mc_cases import assert_family, consistent_beta, lobe_case, phase, tau_mid

WORKERS = min(8, os.cpu_count() or 1)


def _run(flag, polarized, n=40_000, case="halo_liquid_30_iso", workers=1, batches=4):
    grid, inst, opt, ph, _ = lobe_case(case)
    mc = McConfig(n_photons=n, n_batches=batches, chunk=10_000, polarized=polarized, epsilon_ddis=0.25,
                  workers=workers, backscatter_class=flag)
    return dv.run_profile(grid.r[0], opt.alpha[0], opt.omega[0], opt.a_eq[0], opt.kinds, ph, inst, mc, 0.1), (grid, opt)


@pytest.mark.parametrize("polarized", [False, True])
def test_flag_leaves_other_tallies_bit_identical(polarized):
    """No random numbers are drawn for the split, so every existing tally is unchanged."""
    a, _ = _run(False, polarized)
    b, _ = _run(True, polarized)
    for k in ("beta", "batches", "events", "events_batches", "peak_raw", "total_raw"):
        np.testing.assert_array_equal(a[k], b[k], err_msg=k)
    assert "backscatter" not in a and b["backscatter"].shape == b["beta"].shape


@pytest.mark.parametrize("polarized", [False, True])
def test_split_sums_to_total_and_to_event_classes(polarized):
    """Summed over classes, the backscatter-class tally equals the last-collision tally, per bin, event
    class (at theta_max) and polarization; per batch too."""
    b, _ = _run(True, polarized)
    scale = b["beta"].sum(axis=(1, 2, 3)).max()
    np.testing.assert_allclose(b["backscatter"].sum(axis=1), b["events"][:, :, 0].sum(axis=1), rtol=0,
                               atol=1e-12 * scale)
    np.testing.assert_allclose(b["backscatter_batches"].sum(axis=(2, 3)), b["batches"].sum(axis=(2, 3)), rtol=0,
                               atol=1e-12 * scale)
    if not polarized:
        assert np.all(b["backscatter"][..., 1] == 0)


def test_one_class_medium_equals_last_collision_split():
    """With a single scattering class the two splits coincide."""
    grid, inst, opt, ph, _ = lobe_case("halo_liquid_30_iso")
    a = np.array(opt.alpha)
    a[..., 3] = 0.0                                   # remove air
    opt = opt.replace(alpha=a, beta=tb.backscatter_from_tables(a[0], opt.omega[0], ph)[None])
    mc = McConfig(n_photons=40_000, n_batches=4, chunk=10_000, polarized=True, epsilon_ddis=0.25,
                  backscatter_class=True)
    b = dv.run_profile(grid.r[0], opt.alpha[0], opt.omega[0], opt.a_eq[0], opt.kinds, ph, inst, mc, 0.1)
    scale = b["beta"].sum(axis=(1, 2, 3)).max()
    np.testing.assert_allclose(b["backscatter"], b["events"][:, :, 0], rtol=0, atol=1e-12 * scale)


def test_needs_thresholds():
    grid, inst, opt, ph, _ = lobe_case("halo_liquid_30_iso")
    med = tb.build_medium(np.concatenate([[grid.r[0, 0] - 7.5], grid.r[0] + 7.5]), opt.alpha[0], opt.omega[0],
                          ph.type_index)
    tabs = dv.build_tables(ph, [0, 1])
    N, J = med.sigma.shape[0] - 1, med.sigma.shape[1]
    with pytest.raises(ValueError, match="thresholds"):
        dv.run_chunk(10, med, tabs, inst, McConfig(polarized=False), np.random.default_rng(0),
                     np.zeros((N, J, 3, 2)), np.zeros(N), backscatter=np.zeros((N, J, 1, 3, 2)))


@pytest.mark.slow
def test_flat_backscatterers_share_one_enhancement():
    """Liquid on the lobe fixture (half isotropic, so flat near 180 deg) with its air class given an isotropic
    table too: both classes backscatter alike, so for one-event light (the class `pvc` models) their
    enhancement over order 1 by backscatter class must agree in every bin (scalar mode; family-wise rule,
    tau <= 3, with a floor of 1e-4 of the enhancement). Light with two or more large-angle events is
    excluded: it is made mostly by the liquid's isotropic half, so its last large-angle event is liquid
    more often. The last-collision split fails the
    same check: air light forward-scattered by the cloud on the way back is booked as liquid. (With Rayleigh
    air the agreement is 0.06 %, the size of 1 - P11(pi - psi)/P11(pi) = psi^2/2 at the coangles of the lobe.
    With isotropic air a residual of <= 1e-5 of the enhancement remains, 4-5 batch SE because both classes
    ride the same paths; the floor covers it.)"""
    grid, inst, opt, ph, lobe = lobe_case("halo_liquid_10")
    th = ph.theta
    ph = phase(th, [fx.gaussian_lobe(th, lobe), fx.scalar_matrix(th, np.ones_like(th))], ph.type_index)
    opt = consistent_beta(opt, ph)
    mc = McConfig(n_photons=4_000_000, chunk=50_000, polarized=False, epsilon_ddis=0.25, workers=WORKERS,
                  backscatter_class=True)
    b = dv.run_profile(grid.r[0], opt.alpha[0], opt.omega[0], opt.a_eq[0], opt.kinds, ph, inst, mc, 0.1)
    m = (opt.alpha[0, :, 0] > 0) & (tau_mid(grid, opt) <= 3.0)
    o1 = b["batches"][:, :, :, 0].sum(-1)                   # (B, N, J) order 1
    bk = b["backscatter_batches"][:, :, :, 1].sum(-1)       # one-event class
    last = b["events_batches"][:, :, :, 0, 1].sum(-1)
    for split, ok in ((bk, True), (last, False)):
        with np.errstate(divide="ignore", invalid="ignore"):
            d = split[:, :, 3] / o1[:, :, 3] - split[:, :, 0] / o1[:, :, 0]   # (B, N) air minus liquid
        dev, se = d.mean(0)[m], d.std(0, ddof=1)[m] / np.sqrt(d.shape[0])
        if ok:
            enh = split[:, :, 0].mean(0)[m] / o1[:, :, 0].mean(0)[m]
            assert_family(dev, se, floor=1e-4 * enh, label="backscatter class")
        else:
            assert np.max(np.abs(dev) / se) > 20

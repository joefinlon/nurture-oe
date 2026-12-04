"""Acceptance units of the reference runs (appendix C §C.2.7 rule 1, amended 2026-12-02 [D33]; M12c A).

Ice classes are judged on 60 m blocks (four 15 m bins) aligned to each layer top, liquid on 15 m bins; unit
standard errors come from per-batch unit totals; a unit needs orders >= 2 populated. Synthetic arrays only:
no data store, no Monte Carlo.
"""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import lidar_ms_mcrun as mr  # noqa: E402

from lidar_ms import OpticalProfile, RangeGrid  # noqa: E402


def _case(layers, n=60, kinds=("liquid", "ice")):
    """layers: list of (class, i0, i1, alpha [m-1]); molecular class appended."""
    J = len(kinds) + 1
    a = np.zeros((1, n, J))
    for j, i0, i1, al in layers:
        a[0, i0:i1, j] = al
    a[0, :, -1] = 1e-5
    sh = (1, n, J)
    opt = OpticalProfile(kinds=tuple(kinds) + ("molecular",), descriptors=("isotropic",) * J,
                         names=tuple(f"c{j}" for j in range(J)), alpha=a, omega=np.ones(sh), g=np.zeros(sh),
                         a_eq=np.full(sh, 1e-5), beta=a / 20.0, delta=np.zeros(sh))
    dr = 15.0
    at = a[0].sum(-1)
    tau = np.cumsum(at * dr) - 0.5 * at * dr
    return dict(optics=opt, grid=RangeGrid(1000.0 + dr * np.arange(n)), cloud=a[0, :, :-1].sum(-1) > 0,
                tau_mid=tau, name="t", key="0")


def test_units_blocks_aligned_to_each_layer_top_and_remainder_merged():
    # liquid 10-14; ice 20-31 (12 bins -> 3 blocks) and a second ice layer 40-49 (10 bins -> 4 + 6)
    c = _case([(0, 10, 14, 1e-3), (1, 20, 32, 1e-4), (1, 40, 50, 1e-4)])
    u = mr.acceptance_units(c)
    liq = [x["bins"].tolist() for x in u if x["cls"] == 0]
    ice = [x["bins"].tolist() for x in u if x["cls"] == 1]
    assert liq == [[10], [11], [12], [13]]
    assert ice == [list(range(20, 24)), list(range(24, 28)), list(range(28, 32)), list(range(40, 44)),
                   list(range(44, 50))]


def test_units_stop_at_tau_3_and_short_layer_stands_alone():
    c = _case([(0, 10, 13, 1e-4), (0, 20, 59, 0.02)], kinds=("ice",))     # 3-bin layer; then tau passes 3
    u = mr.acceptance_units(c)
    ice = [x["bins"] for x in u]
    assert ice[0].tolist() == [10, 11, 12]
    last = np.concatenate(ice)
    assert np.all(c["tau_mid"][last] <= 3.0) and not np.any(c["tau_mid"][last[-1] + 1:59] <= 3.0)
    assert all(4 <= b.size <= 7 for b in ice[1:])


def _runs(c, B=20, seed=0, rel=0.002, kill_orders=None, correlated=False):
    """Two synthetic runs: class tallies with relative batch noise `rel` (independent per bin, order and
    polarization, or one factor per batch if `correlated`); order >= 2 tallies zeroed for class
    `kill_orders` (a degenerate table)."""
    rng = np.random.default_rng(seed)
    a = np.asarray(c["optics"].alpha)[0]
    N, J = a.shape
    out = []
    for k in range(2):
        mean = np.zeros((N, J, 3, 2))
        mean[..., 0, 0] = a * 1.0
        mean[..., 1, 0] = a * 0.3
        mean[..., 2, 0] = a * 0.1
        mean[..., :, 1] = 0.2 * mean[..., :, 0]
        shape = (B, 1, 1, 1, 1) if correlated else (B, N, J, 3, 2)
        b = mean[None] * (1 + rel * rng.standard_normal(shape))
        if kill_orders is not None:
            b[:, :, kill_orders, 1:] = 0.0
        out.append(mr.run_view(dict(batches=b, spike=np.full(N, 1e-4))))
    return out


def test_unit_se_from_per_batch_totals_not_quadrature():
    """Fully correlated bins: the block SE is the SE of the block totals, i.e. the sum of the bin SEs, not
    their quadrature sum."""
    c = _case([(0, 20, 24, 1e-3)], kinds=("ice",))
    runs = _runs(c, rel=0.01, correlated=True)
    st = mr.unit_stats(runs[0], mr.acceptance_units(c), np.full(60, 15.0))
    b = runs[0]["cp"][:, 20:24, 0].sum(-1) * 15.0                         # (B, 4)
    se_bins = b.std(0, ddof=1) / np.sqrt(b.shape[0])
    assert st[0]["se"] == pytest.approx(se_bins.sum(), rel=1e-12)
    assert st[0]["se"] > 1.5 * np.sqrt((se_bins ** 2).sum())


def test_rule1_on_units_converges_and_degenerate_table_fails():
    c = _case([(0, 10, 14, 1e-3), (1, 20, 32, 1e-4)])
    ev = mr.evaluate(c, _runs(c), dr=np.full(60, 15.0))
    assert ev["unit"]["converged"].all() and ev["sum_ok"] and ev["converged_bins"].all()
    bad = mr.evaluate(c, _runs(c, kill_orders=1), dr=np.full(60, 15.0))
    ice = np.array([u["cls"] == 1 for u in bad["units"]])
    assert not bad["unit"]["orders2"][ice].any() and bad["unit"]["orders2"][~ice].all()
    assert not bad["unit"]["converged"][ice].any()
    noisy = mr.evaluate(c, _runs(c, rel=0.2), dr=np.full(60, 15.0))
    assert not noisy["unit"]["a"].all()


def test_ice_block_converges_where_its_bins_do_not():
    """Independent per-bin batch noise of 5 % gives a bin SE of about 1.1 % (fails rule 1(a)); the four-bin
    block SE is about half of that, so the block passes."""
    c = _case([(0, 20, 24, 1e-4)], kinds=("ice",))
    rng = np.random.default_rng(3)
    runs = []
    for _ in range(2):
        b = np.zeros((20, 60, 2, 3, 2))
        b[:, 20:24, 0, 0, 0] = 1e-4 * (1 + 0.05 * rng.standard_normal((20, 4)))
        b[:, 20:24, 0, 1, 0] = 1e-5
        b[:, 20:24, 0, 0, 1] = 2e-5
        runs.append(mr.run_view(dict(batches=b, spike=np.full(60, 1e-4))))
    st = mr.unit_stats(runs[0], mr.acceptance_units(c), np.full(60, 15.0))
    per_bin = runs[0]["cp"][:, 20:24, 0].sum(-1)
    assert np.any(per_bin.std(0, ddof=1) / np.sqrt(20) > 0.01 * per_bin.mean(0))
    assert st[0]["se"] <= 0.01 * st[0]["value"]

"""TAMUice2016 reader (`nurture_oe.ssp.tamuice2016`): block selection, line-indexed access, normalization,
README/file conflict warning, and the P43 sign convention against Lorenz-Mie.

Reads isca.dat (7 MB) and one 189-row block per P-file, so not `slow`. Skipped if the data store is absent.
"""
import numpy as np
import pytest

from nurture_oe.config import load_paths
from nurture_oe.ssp import tamuice2016 as tamu

pytestmark = pytest.mark.skipif(not load_paths()["tamuice2016"].is_dir(), reason="TAMUice2016 data store absent")


@pytest.fixture(scope="module")
def block():
    with pytest.warns(UserWarning) as rec:
        ds = tamu.read_block("droxtal", "Rough000", 0.532, use_cache=False)
    msgs = " ".join(str(w.message) for w in rec)
    assert "0.53 um" in msgs and "P43" in msgs
    return ds


def test_block_shape_and_native_wavelength(block):
    assert block["P11"].shape == (tamu.N_SIZES, tamu.N_ANGLES)
    assert block.attrs["wavelength_um"] == 0.53 and block.attrs["wavelength_requested_um"] == 0.532
    assert block["dmax"].values[0] == 2.0 and block["dmax"].values[-1] == 10000.0
    assert block["angle"].values[0] == 0.0 and block["angle"].values[-1] == 180.0
    assert set(tamu.ELEMENT_FILES) <= set(block.data_vars) and "P34" not in block.data_vars


def test_seek_matches_sequential_read(block):
    """The fixed-width seek returns the same numbers as reading the file line by line."""
    d = tamu.case_dir("droxtal", "Rough000")
    i_wl, _ = tamu.native_wavelength(tamu.read_isca("droxtal", "Rough000"), 0.532)
    target = {1 + i_wl * tamu.N_SIZES, 1 + i_wl * tamu.N_SIZES + 188}
    rows = {}
    with open(d / "P22.dat") as f:
        for k, line in enumerate(f):
            if k in target:
                rows[k] = np.array(line.split(), float)
            if k > max(target):
                break
    np.testing.assert_array_equal(block["P22"].values[0], rows[min(target)])
    np.testing.assert_array_equal(block["P22"].values[-1], rows[max(target)])


def test_isca_block_matches(block):
    isca = tamu.read_isca("droxtal", "Rough000")
    np.testing.assert_array_equal(block["qext"].values, isca["qext"].sel(wavelength=0.53).values)


def test_p11_normalization_small_sizes(block):
    """int P11 sin = 2 where the 0.01 deg grid resolves the forward peak (D <= 100 um): 0.1 %."""
    th = np.deg2rad(block["angle"].values)
    n = np.trapezoid(block["P11"].values * np.sin(th), th, axis=1)
    small = block["dmax"].values <= 100
    assert np.all(np.abs(n[small] - 2) <= 2e-3), n[small]


def test_rows_aligned_with_isca(block):
    """M12c T12: g of isca.dat equals <cos theta> of the P11 row of the same size (D <= 100 um) to 5e-4, and
    a one-row shift is worse by an order of magnitude (P-file rows and isca rows are aligned)."""
    th = np.deg2rad(block["angle"].values)
    p = block["P11"].values
    g_tab = np.trapezoid(p * np.cos(th) * np.sin(th), th, axis=1) / np.trapezoid(p * np.sin(th), th, axis=1)
    g = block["asymmetry"].values
    sel = np.flatnonzero(block["dmax"].values <= 100)[1:-1]
    err0 = np.abs(g_tab[sel] - g[sel])
    assert err0.max() <= 5e-4, err0.max()
    for s in (-1, 1):
        assert np.mean(np.abs(g_tab[sel + s] - g[sel])) > 10 * err0.mean()


def test_denormalize_and_mueller(block):
    m = tamu.mueller_elements(block)
    np.testing.assert_allclose(m["P22"], block["P22"].values * block["P11"].values)
    np.testing.assert_allclose(m["P34"], -block["P43"].values * block["P11"].values)


def test_p43_sign_against_mie(block):
    """Near-spherical droxtals (D = 2-4 um) against size-averaged Mie spheres of equal volume (m = 1.31, a
    test value): the file's P43/P11 anti-correlates with Mie's P34/P11 = Im(S2 S1*)/P11, so P43 = -P34."""
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).parent / "lidar_ms"))
    import mie_fixture as mf
    th = np.deg2rad(block["angle"].values)
    m = (th > np.deg2rad(20)) & (th < np.deg2rad(160))
    for k in range(3):
        r = (3 * float(block["volume"][k]) / (4 * np.pi)) ** (1 / 3)
        p11 = p34 = 0.0
        for rr in np.linspace(0.9 * r, 1.1 * r, 21):
            o = mf.single(1.31 + 0j, 2 * np.pi * rr / 0.53, th)
            p11 = p11 + 0.5 * (abs(o["S1"]) ** 2 + abs(o["S2"]) ** 2)
            p34 = p34 + np.imag(o["S2"] * np.conj(o["S1"]))
        corr = np.corrcoef(block["P43"].values[k][m], (p34 / p11)[m])[0, 1]
        assert corr < -0.5, (k, corr)


def test_cache_round_trip(tmp_path, monkeypatch, block):
    monkeypatch.setattr(tamu, "cache_dir", lambda: tmp_path)
    with pytest.warns(UserWarning):
        a = tamu.read_block("droxtal", "Rough000", 0.532)
    with pytest.warns(UserWarning):
        b = tamu.read_block("droxtal", "Rough000", 0.532)
    assert (tmp_path / "tamuice2016" / "droxtal_Rough000_530nm.nc").exists()
    np.testing.assert_array_equal(a["P11"].values, b["P11"].values)
    assert "tamuice2016" in b.attrs["code_version"] and b.attrs["source_files"].startswith("isca.dat")


def test_bad_inputs():
    with pytest.raises(ValueError):
        tamu.case_dir("needle", "Rough000")
    with pytest.raises(ValueError):
        tamu.native_wavelength(tamu.read_isca("droxtal", "Rough000"), 20.0)

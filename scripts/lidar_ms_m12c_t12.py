"""M12c session A, step 1 — T12: verification of the TAMUice2016 reader, independent of its code (appendix C §C.4.5).

(a) spot values of P11, P22, P33, P43, C_sca, projected area and g read from the raw ``.dat`` files with plain
    sequential line iteration (no seek, no shared code), against ``nurture_oe.ssp.tamuice2016.read_block``;
    internal consistency: g of isca.dat against <cos theta> of the raw P11 row (row alignment), ratio bounds.
(b) per-size forward-peak half-width (HWHM) and forward value P11(0) against Fraunhofer diffraction of a disk
    of the same projected area (a = sqrt(A/pi)): HWHM_Airy = 1.6163/(k a), P11_diff(0) = k^2 A^2/(pi C_sca).
(c) the bulk tables of the campaign (exponential PSD in D_max, a = sqrt(<A>/pi), weights N(D) C_sca) recomputed
    here with trapezoid weights and bisection; a, g, omega, delta_pi, S, E(<= x) compared with
    ``scripts/lidar_ms_cases.tamu_bulk`` and with the tables of the cached M12a runs (case keys).
(d) the reader against `legacy/parse_yang_db.ipynb`: the legacy selection rule (isclose to 0.532 um, atol 5e-3)
    and de-normalization reproduced on the raw rows; the code diff is summarized in the report.

Writes docs/reports/lidar_ms_m12c_t12.{md,json}. Reads ~6 x 45 MB of text per habit; no Monte Carlo.
"""
from __future__ import annotations

import json
import sys
import warnings
from itertools import islice
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
OUT = REPO / "docs" / "reports"

HABITS = ("8_columns", "single_column", "plate")
ROUGH = "Rough050"
WL_REQ = 0.532
A_UM = (20.0, 50.0)
ELEM = ("P11", "P12", "P22", "P33", "P43", "P44")
SPOT_SIZES = (0, 20, 40, 60, 80, 100, 120, 140, 160, 188)
SPOT_ANGLES = (0, 1, 10, 50, 100, 200, 300, 400, 450, 497)


# ---------------------------------------------------------------- raw access (shares nothing with the reader)
def raw_isca(d):
    rows = [list(map(float, ln.split())) for ln in open(d / "isca.dat") if ln.strip()]
    return np.array(rows)


def raw_rows(f, first, n):
    """Header angles and data rows first..first+n-1 (0-based after the header), by sequential iteration."""
    with open(f) as fh:
        ang = np.array(fh.readline().split(), float)
        rows = [np.array(ln.split(), float) for ln in islice(fh, first, first + n)]
    return ang, np.array(rows)


def legacy_mask(isca):
    """The legacy notebook's selection: np.isclose(wavelength, 0.532, atol=5e-3)."""
    return np.isclose(isca[:, 0], WL_REQ, atol=5e-3)


def trap_w(x):
    """Trapezoid weights on an irregular grid."""
    w = np.zeros_like(x)
    dx = np.diff(x)
    w[:-1] += dx / 2
    w[1:] += dx / 2
    return w


def sin_int(th, f, upto=None):
    """int f sin(theta) dtheta, trapezoid on the native grid (f sin sampled at nodes), optionally to `upto`."""
    if upto is not None:                      # 1-D only
        m = th <= upto
        thx = np.append(th[m], upto)
        fx = np.append(f[m], np.interp(upto, th, f))
        return np.trapezoid(fx * np.sin(thx), thx)
    return np.trapezoid(f * np.sin(th), th, axis=-1)


def bisect(fun, lo, hi, n=200):
    flo = fun(lo)
    for _ in range(n):
        mid = 0.5 * (lo + hi)
        fm = fun(mid)
        if np.sign(fm) == np.sign(flo):
            lo, flo = mid, fm
        else:
            hi = mid
    return 0.5 * (lo + hi)


# ---------------------------------------------------------------- per habit
def habit_block(habit, root):
    d = root / habit / ROUGH
    isca = raw_isca(d)
    assert isca.shape == (396 * 189, 7), isca.shape
    m = legacy_mask(isca)
    idx = np.flatnonzero(m)
    assert idx.size == 189 and np.all(np.diff(idx) == 1), idx.size
    blk = isca[idx]
    raw = {}
    ang = None
    for e in ELEM:
        a, r = raw_rows(d / f"{e}.dat", int(idx[0]), 189)
        ang = a if ang is None else ang
        assert np.array_equal(a, ang)
        raw[e] = r
    return dict(isca=blk, angle=ang, raw=raw, wl=float(blk[0, 0]), first_row=int(idx[0]))


def part_a(habit, hb, ds):
    out = dict(habit=habit, native_wavelength_um=hb["wl"], first_data_row=hb["first_row"])
    blk = hb["isca"]
    # reader vs raw, whole block
    same = {e: bool(np.array_equal(ds[e].values, hb["raw"][e])) for e in ELEM}
    isca_same = dict(dmax=bool(np.array_equal(ds["dmax"].values, blk[:, 1])),
                     volume=bool(np.array_equal(ds["volume"].values, blk[:, 2])),
                     projected_area=bool(np.array_equal(ds["projected_area"].values, blk[:, 3])),
                     qext=bool(np.array_equal(ds["qext"].values, blk[:, 4])),
                     ssa=bool(np.array_equal(ds["ssa"].values, blk[:, 5])),
                     asymmetry=bool(np.array_equal(ds["asymmetry"].values, blk[:, 6])))
    out["reader_equals_raw"] = dict(elements=same, isca=isca_same,
                                    angle=bool(np.array_equal(ds["angle"].values, hb["angle"])))
    th = np.deg2rad(hb["angle"])
    p11 = hb["raw"]["P11"]
    D, A, Q, w0, g = blk[:, 1], blk[:, 3], blk[:, 4], blk[:, 5], blk[:, 6]
    csca = Q * A * w0
    norm = sin_int(th, p11)
    g_tab = sin_int(th, p11 * np.cos(th)) / norm
    # spot table
    spots = []
    for i in SPOT_SIZES:
        for k in SPOT_ANGLES:
            r = {e: float(hb["raw"][e][i, k]) for e in ("P11", "P22", "P33", "P43")}
            spots.append(dict(dmax_um=float(D[i]), angle_deg=float(hb["angle"][k]), **r,
                              P22_phys=r["P11"] * r["P22"], P33_phys=r["P11"] * r["P33"],
                              P43_phys=r["P11"] * r["P43"]))
    sizes = [dict(dmax_um=float(D[i]), area_um2=float(A[i]), volume_um3=float(blk[i, 2]), qext=float(Q[i]),
                  ssa=float(w0[i]), csca_um2=float(csca[i]), g_isca=float(g[i]), g_from_p11=float(g_tab[i]),
                  int_p11_sin=float(norm[i]),
                  area_over_disk_dmax=float(A[i] / (np.pi * D[i] ** 2 / 4))) for i in SPOT_SIZES]
    resolved = D <= 100
    out["spot_sizes"] = sizes
    out["spot_values"] = spots
    out["g_isca_vs_p11"] = dict(max_abs_diff_D_le_100um=float(np.max(np.abs(g_tab - g)[resolved])),
                                max_abs_diff_all=float(np.max(np.abs(g_tab - g))))
    # shifted-row test: g of the next/previous row would match worse if rows were misaligned by one
    sel = np.flatnonzero(resolved)[1:-1]
    out["g_row_shift_test_D_le_100um"] = {s: float(np.mean(np.abs(g_tab[sel + s] - g[sel]))) for s in (-1, 0, 1)}
    p22, p44 = hb["raw"]["P22"][:, -1], hb["raw"]["P44"][:, -1]
    ident = np.abs(p44 + 2 * p22 - 1)
    out["p44_identity_180_by_size"] = dict(max_D_le_100um=float(ident[resolved].max()),
                                           max_D_gt_100um=float(ident[~resolved].max()),
                                           D_of_max_um=float(D[np.argmax(ident)]))
    rat = {e: (float(np.nanmin(hb["raw"][e])), float(np.nanmax(hb["raw"][e]))) for e in ELEM[1:]}
    out["ratio_ranges"] = rat
    out["p11_min"] = float(p11.min())
    # sanity identities at 0 and 180 deg for random orientation: P22/P11 = 1 at 0; P33 = -P22 ... at 180
    out["at_180"] = dict(p33_plus_p22_max=float(np.max(np.abs(hb["raw"]["P33"][:, -1] + hb["raw"]["P22"][:, -1]))),
                         p44_plus_2p22_minus_1_max=float(np.max(np.abs(hb["raw"]["P44"][:, -1]
                                                                       + 2 * hb["raw"]["P22"][:, -1] - 1))))
    out["at_0"] = dict(p22_minus_1_max=float(np.max(np.abs(hb["raw"]["P22"][:, 0] - 1))),
                       p33_minus_p44_max=float(np.max(np.abs(hb["raw"]["P33"][:, 0] - hb["raw"]["P44"][:, 0]))))
    return out


def part_b(hb):
    th = np.deg2rad(hb["angle"])
    blk = hb["isca"]
    D, A, Q, w0 = blk[:, 1], blk[:, 3], blk[:, 4], blk[:, 5]
    k = 2 * np.pi / hb["wl"]
    a = np.sqrt(A / np.pi)
    rows = []
    for i in range(189):
        p = hb["raw"]["P11"][i]
        half = 0.5 * p[0]
        j = int(np.argmax(p < half))
        if j == 0:
            continue
        hw = th[j - 1] + (half - p[j - 1]) * (th[j] - th[j - 1]) / (p[j] - p[j - 1])
        hw_airy = 1.6163 / (k * a[i])
        csca = Q[i] * A[i] * w0[i]
        p0_diff = k ** 2 * A[i] ** 2 / (np.pi * csca)
        steps = hw / np.deg2rad(0.01)
        rows.append(dict(dmax_um=float(D[i]), a_um=float(a[i]), hwhm_mrad=float(hw * 1e3),
                         hwhm_airy_mrad=float(hw_airy * 1e3), hwhm_ratio=float(hw / hw_airy),
                         p11_0=float(p[0]), p11_0_diffraction=float(p0_diff), p0_ratio=float(p[0] / p0_diff),
                         hwhm_native_steps=float(steps)))
    return rows


def bulk_independent(hb, a_um):
    th = np.deg2rad(hb["angle"])
    blk = hb["isca"]
    D, A, Q, w0, gi = blk[:, 1], blk[:, 3], blk[:, 4], blk[:, 5], blk[:, 6]
    csca, cext = Q * A * w0, Q * A
    wt = trap_w(D)

    def a_of(lam, w):
        n = np.exp(-lam * D) * w
        return np.sqrt((n * A).sum() / n.sum() / np.pi)

    res = {}
    for label, w in (("trapezoid", wt), ("gradient", np.gradient(D))):
        lam = np.exp(bisect(lambda ll: a_of(np.exp(ll), w) - a_um, np.log(1e-5), np.log(5.0)))
        n = np.exp(-lam * D) * w
        ws = n * csca
        p = {e: (ws[:, None] * (hb["raw"][e] * (hb["raw"]["P11"] if e != "P11" else 1))).sum(0) / ws.sum()
             for e in ELEM}
        norm = sin_int(th, p["P11"])
        p = {e: v * 2 / norm for e, v in p.items()}
        Theta = hb["wl"] * 1e-6 / (np.pi * a_um * 1e-6)
        E = {f"E_le_{nm}": float(sin_int(th, p["P11"], upto=x) / 2)
             for nm, x in (("Theta", Theta), ("2Theta", 2 * Theta), ("0.1rad", 0.1), ("0.3rad", 0.3))}
        res[label] = dict(lam_per_um=float(lam), a_check_um=float(a_of(lam, w)),
                          omega=float((n * csca).sum() / (n * cext).sum()),
                          g_from_table=float(sin_int(th, p["P11"] * np.cos(th)) / 2),
                          g_isca_weighted=float((ws * gi).sum() / ws.sum()),
                          delta_pi=float((p["P11"][-1] - p["P22"][-1]) / (p["P11"][-1] + p["P22"][-1])),
                          lidar_ratio_sr=float(4 * np.pi / ((n * csca).sum() / (n * cext).sum() * p["P11"][-1])),
                          p11_norm_before=float(norm / 2), Theta_mrad=float(Theta * 1e3),
                          weight_share_first_node=float(n[0] / n.sum()),
                          mean_dmax_um=float((n * D).sum() / n.sum()), **E,
                          _p=p)
    return res


def part_c(habit, hb, a_um):
    import lidar_ms_cases as lc
    from lidar_ms.mc import fixtures as fx
    ind = bulk_independent(hb, a_um)
    th_c, mats_c, omega_c, meta_c = lc.tamu_bulk(habit, a_um)
    Theta = ind["trapezoid"]["Theta_mrad"] * 1e-3

    def E(upto):
        m = th_c <= upto
        return float(fx.sphere_integral(np.append(th_c[m], upto),
                                        np.append(mats_c["P11"][m], np.interp(upto, th_c, mats_c["P11"]))) / 2)

    campaign = dict(lam_per_um=meta_c["lam_per_um"], omega=omega_c, delta_pi=meta_c["delta_pi"],
                    lidar_ratio_sr=meta_c["lidar_ratio_sr"], p11_norm_before=meta_c["p11_norm_before"],
                    g_from_table=float(fx.asymmetry(th_c, mats_c["P11"])),
                    E_le_Theta=E(Theta), E_le_2Theta=E(2 * Theta), E_le_0_1rad=E(0.1), E_le_0_3rad=E(0.3))
    pg = ind["gradient"].pop("_p")
    pt = ind["trapezoid"].pop("_p")
    # element tables: campaign vs independent (same weights => should agree to rounding)
    diffs = {e: float(np.max(np.abs(mats_c[e if e != "P43" else "P34"] * (1 if e != "P43" else -1) - pg[e]))
                      / np.max(np.abs(pg["P11"]))) for e in ELEM}
    rel_trap = {e: float(np.max(np.abs(pt[e] - pg[e])) / np.max(np.abs(pg["P11"]))) for e in ELEM}
    return dict(habit=habit, a_um=a_um, independent=ind, campaign=campaign,
                campaign_vs_independent_gradient_max_rel=diffs,
                trapezoid_vs_gradient_max_rel=rel_trap)


def case_keys():
    """Rebuild the M12a TAMU cases and compare their keys with the cached run directories."""
    import lidar_ms_cases as lc
    cache = Path("~/Documents/data/nurture-oe-cache/lidar_ms_validation/runs").expanduser()
    out = []
    for habit in HABITS:
        for al in (0.3, 1.0, 3.0):
            for a in A_UM:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    c = lc.ice_case(al, a, table=habit)
                name = f"{c['name']}_{c['key']}"
                out.append(dict(case=c["name"], key=c["key"], cached=(cache / name).is_dir()))
    return out


def main():
    from nurture_oe.config import load_paths
    from nurture_oe.ssp import tamuice2016 as tamu
    root = load_paths()["tamuice2016"]
    report = dict(a=[], b={}, c=[], keys=None)
    for habit in HABITS:
        hb = habit_block(habit, root)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            ds = tamu.read_block(habit, ROUGH, WL_REQ, use_cache=False)
            dsc = tamu.read_block(habit, ROUGH, WL_REQ, use_cache=True)
        a = part_a(habit, hb, ds)
        a["cache_equals_fresh"] = bool(all(np.array_equal(ds[e].values, dsc[e].values) for e in ELEM))
        report["a"].append(a)
        report["b"][habit] = part_b(hb)
        for a_um in A_UM:
            report["c"].append(part_c(habit, hb, a_um))
        print(habit, "done", flush=True)
    report["keys"] = case_keys()
    (OUT / "lidar_ms_m12c_t12.json").write_text(json.dumps(report, indent=1))
    print("wrote", OUT / "lidar_ms_m12c_t12.json")


if __name__ == "__main__":
    main()

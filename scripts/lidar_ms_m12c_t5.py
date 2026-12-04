"""M12c session A, step 5 — T5: liquid-top range and depth to lidar signal loss on the 02-17 flight.

Purpose (appendix C §C.4.5): the real alpha R rho_fov and `tdts` window lengths for NURTURE.

Definitions (stated in the report; no data are changed, readers return native values):
- Cloud pixels at 10 s: a bin is class c if >= 50 % of the twenty 0.5 s C&S `CloudMask/Type` sub-profiles in
  [t - 5 s, t + 5 s) [G23] are c (data_map §1.1); liquid = Type 0, cloud = Types 0-3.
- Liquid top: the highest bin that starts a run of >= 3 liquid bins (45 m) going down, > 2.5 km below the
  aircraft (532 nm products undefined closer, data_map §1.1) and above `altSurface` + 60 m where the surface
  was detected (`altSurface` is NaN in 53 % of profiles, 59 % of those with liquid: the beam did not reach it,
  so no surface limit applies there).
- Signal loss: the first bin below the liquid top where the 10 s `532_total_attn_bsc` is NaN (the product's
  fill where there is no signal); none if beta' stays finite to `altSurface` + 60 m ("reaches surface").
- First cloud top: the highest cloud bin (Types 0-3, run >= 2) > 2.5 km below the aircraft.
- Opaque: signal loss within 2 bins below the end of the liquid run that starts at the liquid top.
- Window: first cloud top to signal loss (the rows `tdts` would need, §C.2.5), in 15 m bins, + 1 margin bin
  (T4: the window must start one bin above the first cloudy bin).
- alpha: C&S `WaterExtinction532` (km^-1, "averaged between OD=1 and OD=2"), nan-mean over the window's 0.5 s
  profiles; rho_fov = 0.5 mrad (HALO, [G25]: 1 mrad full angle). R = HALO gps_alt - z(liquid top).
Also at 0.5 s from the mask alone: liquid top and the depth to the first NaN of `Type` (mask ends), with the
start of the undocumented class 5 ("NLM", [G17]) reported separately and not interpreted.

Writes docs/reports/lidar_ms_m12c_t5.json and lidar_ms_m12c_t5.csv.
"""
from __future__ import annotations

import csv
import json
import sys
import warnings
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "docs" / "reports"
RHO_FOV = 0.5e-3
BELOW_AC = 2500.0
SFC_MARGIN = 60.0
SEGMENT = ("2026-02-17T15:30", "2026-02-17T16:00")


def runs_top(mask, n):
    """Index of the highest bin (z ascending) whose bin and the n - 1 bins below it are all True; -1 if none.
    mask (P, Z)."""
    ok = mask.copy()
    for k in range(1, n):
        ok[:, k:] &= mask[:, :-k]
    ok[:, :n - 1] = False
    idx = np.where(ok.any(1), mask.shape[1] - 1 - np.argmax(ok[:, ::-1], axis=1), -1)
    return idx


def first_below(flag, top):
    """First index below `top` (descending z) where flag is True; -1 if none. flag (P, Z)."""
    out = np.full(top.size, -1)
    for p, t in enumerate(top):
        if t < 0:
            continue
        k = np.flatnonzero(flag[p, :t][::-1])
        out[p] = t - 1 - k[0] if k.size else -1
    return out


def pct(x, q=(10, 25, 50, 75, 90)):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return dict(n=int(x.size), **{f"p{k}": float(np.percentile(x, k)) for k in q}) if x.size else dict(n=0)


def main():
    sys.path.insert(0, str(REPO / "src"))
    from nurture_oe.config import load_paths
    from nurture_oe.io.halo_aerowv import read_halo_aerowv
    from nurture_oe.io.halo_cloudsurface import read_halo_cloudsurface
    root = load_paths()["nurture_example"]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        cs = read_halo_cloudsurface(sorted(root.glob("NURTURE-HALO-CloudAndSurface*.h5"))[0],
                                    variables=["Type", "WaterExtinction532", "altSurface"])
        aw = read_halo_aerowv(sorted(root.glob("nurture-HALO_G3_*.h5"))[0], variables=["532_total_attn_bsc", "gps_alt"])
    z = cs["z"].values
    assert np.allclose(z, aw["z"].values), "C&S and Aerosol/WV z differ"
    T = cs["Type"].values
    t_cs = cs["time"].values
    alt_cs, sfc_cs = cs["gps_alt"].values, cs["altSurface"].values
    sfc_cs = np.where(np.isfinite(sfc_cs), sfc_cs, -np.inf)              # not detected: no surface limit
    ext = cs["WaterExtinction532"].values

    # --- 0.5 s, mask only ---
    valid_z = (z[None, :] < alt_cs[:, None] - BELOW_AC) & (z[None, :] > sfc_cs[:, None] + SFC_MARGIN)
    liq = (T == 0) & valid_z
    top05 = runs_top(liq, 3)
    has = top05 >= 0
    mask_end = first_below(np.isnan(T), top05)
    nlm = first_below(T == 5, top05)
    dz = 15.0
    seg05 = (t_cs >= np.datetime64(SEGMENT[0])) & (t_cs < np.datetime64(SEGMENT[1]))
    res = {"definitions": __doc__.split("Writes")[0].strip()}

    def stats05(sel):
        s = sel & has
        R = alt_cs[s] - z[top05[s]]
        me = mask_end[s]
        d_end = np.where(me >= 0, z[top05[s]] - z[np.maximum(me, 0)], np.nan)
        nl = nlm[s]
        d_nlm = np.where(nl >= 0, z[top05[s]] - z[np.maximum(nl, 0)], np.nan)
        return dict(n_profiles=int(sel.sum()), n_with_liquid_top=int(s.sum()), range_to_liquid_top_m=pct(R),
                    liquid_top_z_m=pct(z[top05[s]]), depth_to_mask_end_m=pct(d_end),
                    frac_mask_end_found=float(np.mean(me >= 0)), depth_to_class5_m=pct(d_nlm),
                    frac_class5_below=float(np.mean(nl >= 0)))
    res["0p5s"] = dict(flight=stats05(np.ones(T.shape[0], bool)), segment_1530_1600=stats05(seg05))

    # --- 10 s ---
    t10 = aw["time"].values
    B = aw["532_total_attn_bsc"].values
    alt10 = aw["gps_alt"].values
    rows = []
    for p, t in enumerate(t10):
        w = (t_cs >= t - np.timedelta64(5, "s")) & (t_cs < t + np.timedelta64(5, "s"))
        if w.sum() < 10:
            continue
        Tw = T[w]
        frac = lambda m: np.mean(m, axis=0) >= 0.5                     # noqa: E731
        sfc = np.max(sfc_cs[w]) + SFC_MARGIN                         # -inf if never detected
        vz = (z < alt10[p] - BELOW_AC) & (z > sfc)
        liq10 = frac(Tw == 0) & vz
        cld10 = frac((Tw >= 0) & (Tw <= 3)) & vz
        lt = runs_top(liq10[None], 3)[0]
        if lt < 0:
            continue
        ct = runs_top(cld10[None], 2)[0]
        ct = max(ct, lt)
        nan_below = np.isnan(B[p]) & (z > sfc)
        sl = first_below(nan_below[None], np.array([lt]))[0]
        k = lt
        while k > 0 and liq10[k - 1]:
            k -= 1                                                     # k: lowest bin of the liquid run
        opaque = bool(sl >= 0 and sl >= k - 3)
        R = float(alt10[p] - z[lt])
        a = float(np.nanmean(ext[w])) if np.isfinite(ext[w]).any() else np.nan
        rows.append(dict(time=str(t)[:19], segment=bool(np.datetime64(SEGMENT[0]) <= t < np.datetime64(SEGMENT[1])),
                         z_liquid_top_m=float(z[lt]), range_to_liquid_top_m=R,
                         z_first_cloud_top_m=float(z[ct]), ice_or_mix_above_liquid=bool(ct > lt),
                         signal_loss_found=bool(sl >= 0), opaque=opaque,
                         liquid_run_m=float(z[lt] - z[k] + 15.0),
                         depth_liquid_top_to_signal_loss_m=float(z[lt] - z[sl]) if sl >= 0 else np.nan,
                         window_bins=int(ct - sl + 1 + 1) if sl >= 0 else np.nan,
                         alpha_water_km=a, alpha_R_rho_fov=a * 1e-3 * R * RHO_FOV if np.isfinite(a) else np.nan))
    with open(OUT / "lidar_ms_m12c_t5.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)

    def stats10(rs, sub=True):
        g = lambda k: [r[k] for r in rs]                                 # noqa: E731
        extra = dict(opaque=stats10([r for r in rs if r["opaque"]], False),
                     not_opaque=stats10([r for r in rs if not r["opaque"]], False)) if sub else {}
        if not rs:
            return dict(n_profiles_with_liquid_top=0)
        return dict(**extra, frac_opaque=float(np.mean(g("opaque"))), liquid_run_m=pct(g("liquid_run_m")),n_profiles_with_liquid_top=len(rs), frac_signal_loss_found=float(np.mean(g("signal_loss_found"))),
                    frac_cloud_above_liquid=float(np.mean(g("ice_or_mix_above_liquid"))),
                    range_to_liquid_top_m=pct(g("range_to_liquid_top_m")),
                    depth_liquid_top_to_signal_loss_m=pct(g("depth_liquid_top_to_signal_loss_m")),
                    window_bins=pct(g("window_bins"), (10, 50, 90, 99)),
                    alpha_water_km=pct(g("alpha_water_km")), alpha_R_rho_fov=pct(g("alpha_R_rho_fov")))
    res["10s"] = dict(flight=stats10(rows), segment_1530_1600=stats10([r for r in rows if r["segment"]]),
                      n_10s_profiles=int(t10.size))
    (OUT / "lidar_ms_m12c_t5.json").write_text(json.dumps(res, indent=1))
    print(json.dumps({k: v for k, v in res.items() if k != "definitions"}, indent=1))


if __name__ == "__main__":
    main()

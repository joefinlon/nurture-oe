# findings_for_pk.md — findings to fold into Project Knowledge

Append-only. Template and rules: see `CLAUDE.md`. Joe and Fable fold these into `index.md` / `appendix_A_nurture_datasets.md` and mark each entry `FOLDED <date>`.

### 2026-10-14 — CloudCube Ka sensitivity attribute differs between 02-17 granules
**FOLDED 2026-10-14**
Type: conflict-with-PK
Refs: G1, G24, O15, O31  Source: global attr `radar_sensitivity_ka_dbz` in all three 02-17 CloudCube granules
Finding: The 15:13–15:20 and 15:21–18:59 granules declare Ka **−16.32 dBZ @ 1 km**; the 19:00–19:26 granule declares −19.26, the value in appendix A §A.4 and O15. W (−32.64) and G (−37.58) agree in all three. The delivered Ka floor moves with the attribute: the 0.1th percentile of $z_m - Z_{\min}(r)$ is −9.0 dB for both granules (6–9 km range), so the ~3 dB change looks real, not a typo.
Impact: $Z_{\min}^{Ka}(r)$ in the O15 coverage check (4.0 % vs 10.9 % on 15:30–16:00); the Ka random-error term of the interim radar $\mathbf{S}_\epsilon$ (O31); any Ka presence mask. The sensitivity must be read per granule. Ask JPL at the STM what changed at 19:00.

### 2026-10-14 — Delivered zm extends 5–11 dB below the stated Z_min(r) in every band
**FOLDED 2026-10-14**
Type: GAP-update
Refs: G24, G1, O21, O31  Source: `zm_{ka,w,g}` vs `radar_sensitivity_*_dbz`, granules 15:21–18:59 (15:30–16:00) and 19:00–19:26
Finding: The 0.1th percentile of $z_m - Z_{\min}(r)$ (from each granule's own attribute) is Ka −7.7 to −9.0, W −9.8 to −10.9 and G −6.3 to −7.0 dB at 6–11.5 km range. The offset is about constant with range, so the $20\log_{10} r$ form holds. So the documented "sensitivity @ 1 km" is not the detection threshold of the delivered data; the SNR definition behind it is still unknown.
Impact: The SNR term $(1+\mathrm{SNR}^{-1})$ of the interim radar $\sigma_{\text{rand}}$ (§A.4(iv)) cannot use the attribute as the noise floor without the SNR definition. It also affects the O21 non-detection threshold and the "threshold slightly above $Z_{\min}$" rule (index §2.3), and which definition the O15 test uses ("finite" 12.8 % vs "> Z_min" 4.0 %).

### 2026-10-14 — CloudCube `alt` is ellipsoidal; HALO `z`/`gps_alt` are MSL (20–44 m apart)
**FOLDED 2026-10-14**
Type: fact
Refs: G1, O36; appendix A §A.11(b)  Source: CloudCube `alt:long_name` ("above WGS84 ellipsoid"); HALO `Nav_Data/gps_alt`; MetNav `GPS_Altitude_MSL`
Finding: HALO `gps_alt` equals MetNav MSL altitude (median +0.1 m), so HALO `z` is MSL. HALO − CloudCube altitude is a median 38.1 m (1–99 %: 18.7–44.0 m) in the 15:21–18:59 granule and 20 m in the others: the geoid undulation along track. Gates referenced to HALO MSL altitude put the W surface peak a median −11 m (15:30–16:00) and +7 m (19:00–19:25) from C&S `altSurface`; with CloudCube `alt` the residuals are −40 m and −13 m.
Impact: Radar–lidar vertical registration (about two gates if ignored); DWR alignment with lidar layers and the liquid mask; the S2 retrieval-grid choice. Co-registration uses HALO MSL altitude (`coreg.cloudcube_to_halo_grid`, `aircraft_alt="halo"`). The antenna lever arm is still unknown.

### 2026-10-14 — CloudCube L2 header facts (first header inspection)
**FOLDED 2026-10-14**
Type: GAP-update
Refs: G1, G24  Source: `docs/reports/headers/NURTURE-CLOUDCUBE_*.txt`
Finding: Three 02-17 granules: 15:13:00–15:20:10, 15:21:58–18:59:37 (4.7 GB) and 19:00:00–19:26:25. Dims are `(time, range)` and `look_vector_ecef (time, nxyz)`, not `(range, time)`/`(3, time)` as in the readme. There are 751 gates 19.986 m apart from −999.3 m (r = 0 at index 50), and rays every 0.10044 s at the interval mid-time. Fills: `zm`/`katten`/`s0` use `_FillValue = NaN`; nav variables have no `_FillValue` (netCDF default 9.97e36); `landmask` uses −2147483647. `katten_ka`/`katten_w` are finite at 22–25 % of r < 0 gates. Arrays are contiguous and uncompressed. The off-nadir angle from `look_vector_ecef` matches `incidence_angle` to 0.1°. CloudCube nav/attitude are MetNav interpolated (lag 0 s).
Impact: Gate spacing for $\mathbf{K}$/$F$ range weighting (the range *resolution* is still unknown, G1); co-registration; reader design.

### 2026-10-14 — HALO 10 s profile averages the C&S sub-profiles in [t − 5 s, t + 5 s)
**FOLDED 2026-10-14**
Type: GAP-update
Refs: G23, O36  Source: HALO `time` vs C&S `Nav/gps_time`; `IAB532` vs column `532_total_attn_bsc`
Finding: HALO profile spacing is irregular (median 10.0 s, range 9.04–23 s), and `time:long_name` reads "instant time in UTC". Over 273 heterogeneous profiles, the centered window [t − 5, t + 5) gives the best agreement between windowed C&S `IAB532` and column $\beta'_{532}$ (correlation 0.52, vs 0.41 for [t, t + 10)). It holds 20 sub-profiles in >95 % of profiles. Alignment is resolved to about ±1 s. HALO `lat`/`lon` are positions at t (they match C&S and MetNav within 1 s), not window means. With this rule the §A.10.5 counts reproduce within 0.4 % (10,439 liquid / 62,700 ice vs 10,395 / 62,567); the 2026-10-06 window convention was not recorded.
Impact: The window rule for all co-registration and for $\mathbf{S}_{\text{repr}}$ from mask heterogeneity (O36). PI confirmation wanted.

### 2026-10-14 — HALO `imu_roll` is neither a sample at t nor a centered 10 s mean
**FOLDED 2026-10-14**
Type: GAP-update
Refs: G21, O28  Source: HALO `Nav_Data/imu_roll`, `imu_pitch` vs MetNav `Roll_Angle`, `Pitch_Angle` (1 Hz)
Finding: Over the 50 turning profiles (|roll| > 5°), RMS(HALO − MetNav roll) is 6.2° against MetNav at t and 5.3° against the centered 10 s mean. The best fit is a 10 s mean centered 6 s *after* t (2.3°). The clocks agree within 1 s (positions), so this is attitude-specific. `imu_pitch` − MetNav pitch has a median of +0.29°.
Impact: The HALO incidence angle for D19 flags and $\mathbf{M}$ sizing: do not take $\theta_{\text{inc}}$ from HALO `imu_*` until the PI confirms their definition. MetNav 1 Hz (window-averaged) is the defensible source.

### 2026-10-14 — `h2o_mmr_v` is not truncated 100 m above cloud top in most profiles
**FOLDED 2026-10-14**
Type: GAP-update
Refs: O32, D7  Source: `DataProducts/h2o_mmr_v`, `cloud_top_height_935`
Finding: Of the 1,329 profiles with `cloud_top_height_935`, only 25 % have their lowest valid DIAL bin ≥ 85 m above it. The median lowest valid bin is 495 m *below* `cloud_top_height_935` (5–95 %: −3,598 to +696 m). This is consistent with §A.10.5's in-liquid values.
Impact: $\ln q_v$ rows: the in-cloud exclusion (§A.10.6) must use our own cloud mask, not the product's documented truncation.

### 2026-10-14 — `1064_dep_cloud_screened_unc` filled where its product is NaN
**FOLDED 2026-10-14**
Type: conflict-with-PK
Refs: G22, G23  Source: `DataUncertainty/1064_dep_cloud_screened_unc` vs `DataProducts/1064_dep_cloud_screened`
Finding: Five of the six `_cloud_screened_unc` fields are finite on exactly the pixels of their screened product, as appendix A §A.10.4 states for all of them. `1064_dep_cloud_screened_unc` is the exception: it is finite on 10,971 pixels where `1064_dep_cloud_screened` is NaN (899,377 both finite).
Impact: Minor. Any 1064 $\delta$ row must take its mask from the product, not from `_unc`. Add to the HALO metadata list (§A.10.3).

### 2026-10-14 — State and variable inventory of the 02-17 Aerosol/WV granule
**FOLDED 2026-10-14**
Type: fact
Refs: G23; appendix A §A.8(1), §A.10.2  Source: `State/*`, full header dump
Finding: `State_Type` = 2 (MERRA-2). Units: Temperature K, Pressure **atm** (0.168–1.051), Number_Density m⁻³, Relative_Humidity %, U/V m/s. Only Nav/State/UserInput and root `time`/`z` lack dimension scales; `DataProducts`/`DataUncertainty` have `(time, z)` attached. Every variable named in §A.10.2 is present. 23 more variables are not named there (`*_bsc_Sa` (+`_unc`), `532_AOT_from_bsc*`, several `_unc`, nav, `DataProducts/Altitude` = "legacy … same as z"). `Units `/`units` differ semantically only for `Angstrom_Spherical`. A complete diff against 01-24 needs the 01-24 dump, which is not in the repo.
Impact: Closes the §A.8(1) `State_Type` item; $T$, $p$ (convert atm) for $F(\mathbf{x})$ and $k_{\text{gas}}$.

### 2026-10-14 — Ka coverage on the 02-17 15:30–16:00 TPV transect
**FOLDED 2026-10-14**
Type: fact
Refs: O15, D12, O21  Source: `docs/reports/task_d_coreg.md`; `ka_coverage_*_20260217_1530-1600.csv`
Finding: 18,944 ice pixels (C&S classes 1–2 in ≥ 50 % of sub-profiles, all T < 0 °C) have W and G detected. Ka also detects in **4.0 %** with the granule's −16.32 dBZ, 10.9 % with PK's −19.26, and 12.8 % with any finite `zm_ka`. All Ka detections are in the lowest about 2 km (10–12 km slant range: 14 / 36 / 42 %); coverage is 0 % at 6–8 km range. With 500 m clearance above the surface: 2.2 / 8.6 %.
Impact: O15 condition 3. Ka adds rows only in near-surface snow on this transect, not where the density/riming signal is wanted aloft; elsewhere Ka contributes only via the O21 non-detection penalty. A second segment (19:00–19:25, Ka −19.26) would test generality.

### 2026-10-14 — Gas path in DWR_W−G near the surface
**FOLDED 2026-10-14**
Type: fact
Refs: G24, O32; index §4.1  Source: `katten_w`, `katten_g` (15:30–16:00), display correction $2\int k\,dr$
Finding: The median two-way gaseous attenuation at 1 km altitude (r ≈ 11 km) is 1.3 dB at W and 5.9 dB at G, so about 4.7 dB of the near-surface DWR_W−G is gas alone. `katten_g` reaches 1.9 dB km⁻¹ (99th percentile).
Impact: STM slide framing; the $k_{\text{gas}}$ consistency check; DWR in $\mathbf{y}$ must be modeled with the full gas path in $F(\mathbf{x})$, not corrected beforehand.

### 2026-10-20 — Geoid check confirms D23; CloudCube `alt` = MetNav MSL + N(EGM96)
**FOLDED 2026-10-20**
Type: fact
Refs: D23, G27  Source: `docs/reports/followup_a_geoid.md`; CloudCube `alt`, MetNav `GPS_Altitude_MSL`, PROJ EGM2008/EGM96 grids
Finding: MetNav MSL − CloudCube `alt` equals −N(EGM96) to within ±0.08 m (1–99 %) in all three 02-17 granules. With EGM2008 the residual is −0.9 to +0.7 m. −N is 14–45 m along track. MetNav has no ellipsoidal altitude field. So CloudCube `alt` is consistent with MetNav MSL converted to the ellipsoid with EGM96; the conversion is inferred, not documented by JPL.
Impact: Closes the geoid-confirmation item of §A.8(5a). D23's premise (20–44 m difference = geoid undulation) holds.

### 2026-10-20 — HALO `gps_alt` departs from MetNav MSL by up to ~6 m for long stretches
**FOLDED 2026-10-20**
Type: GAP-update
Refs: D23, G27, G21  Source: HALO `Nav_Data/gps_alt` vs MetNav `GPS_Altitude_MSL` (followup_a)
Finding: HALO − MetNav altitude has median 0.0 m over the flight but 5–95 % −6.1 to +3.8 m (std 3.2 m). It is a slow drift, not noise or lag: profile-to-profile RMS 1.4 m; RMS smallest at lag 0; unchanged in level flight. Examples: −5.2 m median over 16:15–17:10, +1.2 m over 19:00–19:25. It correlates with N (r = 0.64), which hints at a different geoid realization in HALO's GPS (unconfirmed).
Impact: Radar–lidar registration under D23 is unaffected (both referenced to HALO `gps_alt`), but "HALO MSL" and MetNav MSL are not the same absolute datum to better than ≈0.4 bin. This matters if MetNav, a DEM or MERRA-2 geopotential heights are combined with HALO `z`. Ask J. Collins which GPS/geoid HALO uses and whether `z` hangs from `gps_alt`.

### 2026-10-20 — Window offset sweep does not resolve the 10 s window offset
**FOLDED 2026-10-20**
Type: GAP-update
Refs: G23, O29, O36  Source: `docs/reports/followup_b_window.md`; C&S `IAB532` vs column HALO β′532, 273 heterogeneous profiles
Finding: Correlation vs window-centre offset (−10…+10 s, 0.5 s steps) is broad. Pearson peaks at −2.5 s (fixed 155-profile set, 0.592 vs 0.580 at 0 s); Spearman peaks at −0.5 s (0.490 vs 0.486), half-drop width −4 to +2 s. The bootstrap 95 % interval of the peak covers −10 to +9 s (Spearman: 58 % of replicates within ±1 s). Data are consistent with [t − 5, t + 5) but the offset is not resolved to a few seconds; the 2026-10-14 "±1 s" was unsupported. Bookkeeping: 79 of 1,689 windows lack 20 sub-profiles (59 hold 19); 236 consecutive pairs are < 10 s apart, 183 actually share sub-profiles, 190 sub-profiles sit in two windows, 341 of 33,765 in none.
Impact: G23 stays as written in v1.11 (working convention). The time correlation from shared sub-profiles is weak (≤ 1 of 20 per pair). A 0.5 s × 15 m co-registered file now exists for 15:30–16:00 (display and diagnostics).

### 2026-10-20 — `h2o_mmr_v` ice fill fraction: 0.932 is PK's definition; 0.97 reproduced only by other masks
**FOLDED 2026-10-20**
Type: fact
Refs: O32, G2  Source: `docs/reports/followup_c_dial.md`
Finding: With C&S ice (classes 1–2 in ≥ 50 % of sub-profiles, > 2.5 km below aircraft) the fill is 0.928–0.943 for every window and variant tested. 0.97 is reproduced by ice restricted to windows where the lidar sees the surface in ≥ 1 sub-profile (0.969, n = 51,004; complement 0.774), or by `Aerosol_ID` = 1 as the ice mask (0.971, n = 45,400). The 2026-10-06 definition is not recorded, so which one was used is undetermined. Fill varies by hour (0.69 at 17 UTC, 0.98 at 15–16 UTC).
Impact: §A.10.5(b) ice entry: 0.93 under the stated definition. DIAL gaps in ice sit in columns the lidar does not penetrate.

### 2026-10-20 — In-ice DIAL RH_i: median 112 %, deep low-level snow 143 %; no verdict
**FOLDED 2026-10-20**
Type: GAP-update
Refs: O32, D7, G2  Source: `h2o_mmr_v`, `/State` T, p, `Relative_Humidity` (followup_c)
Finding: In 58,463 C&S ice pixels, RH_i (Murphy & Koop; reproduces `RHi_v` to 0.2 %) has 5/25/50/75/95 % = 83/101/112/125/166 %, with 55 % > 110 %. By depth below the layer top, medians are 105–112 % in the top 1 km and 143 % at 2–4 km (82 % > 110 %); the > 150 % mode sits mostly in 15:30–16:00, 0.5–3.4 km above ground at 247–262 K. MERRA-2 RH in the same pixels is ≤ 100 % (median 94 %). DIAL − MERRA-2 is +25 points in ice, −6 in clear air and +9 within 500 m above ice. Random uncertainty is small (median 2 %); a 1 K T error moves RH_i by ≈10 %.
Impact: The O32 in-ice sub-question remains open. Upper-ice values are near saturation; persistent 140–165 % in precipitating snow is hard to reconcile with ice physics without a T (≈3–4 K) or DIAL systematic. Dropsonde T for 02-17 (the 1064 products cite dropsondes) would separate them. Affects D7 Architecture A ice rows and B's in-cloud RH.

### 2026-10-20 — MERRA-2 `/State/Relative_Humidity` saturation reference undocumented; behaves as over ice
**FOLDED 2026-10-20**
Type: new-GAP-candidate
Refs: O32, G23  Source: HALO `/State/Relative_Humidity` (`Description` "Relative Humidity in percent")
Finding: Its maximum is ≈100 % at 230–270 K, where ice saturation expressed over water would be 69–92 %. That fits an ice (or ice/liquid blend) reference, not pure water; inferred only.
Impact: Any comparison of DIAL or retrieved q_v with MERRA-2 RH, and B's in-cloud RH fallback, needs the reference stated (PI or MERRA-2 documentation).

### 2026-10-20 — Censored-mean bias of co-registered radar rows sized
**FOLDED 2026-10-20**
Type: GAP-update
Refs: O21, O29, O36, O31  Source: `docs/reports/followup_d_censored.md` (15:30–16:00, 10 s × 15 m)
Finding: `*_all` in the cache is the detecting-ray mean without the f ≥ 0.5 threshold, not an all-ray mean. Partial pixels are 14 % (W), 16 % (G) and 25 % (Ka) of valid pixels (f < 0.9: 9/10/17 %). On real partial pixels the bias (always high) is bounded by [non-detects at the floor, non-detects at 0]: 1.7–2.6 dB at f = 0.5–0.6, 0.9–1.2 at 0.7–0.8, 0.5–0.7 at 0.8–0.9 dB, the same in every band. Synthetic censoring of fully detected echoes gives about half the lower bound (0.8–0.9 dB at f ≈ 0.55). For DWR_W−G the bias has either sign (W-censored high, G-censored low); per-pixel interval medians −0.2 to +0.9 dB at f_min ≈ 0.5.
Impact: The f ≥ 0.5 rule admits rows biased by up to ≈2.5 dB, far above the ≈0.03 dB random term. Rows with f ≥ 0.9 are ≲ 0.2 dB (95th percentile). A one-sided penalty cannot absorb the DWR bias. Input to S2's choice between restricting rows and a censored likelihood (O21).

### 2026-10-20 — Ka range response changed at 19:00; Rayleigh-ice DWR test not possible; σ0 Ka−W drops 1.6–3.3 dB
**FOLDED 2026-10-20**
Type: GAP-update
Refs: G24, O15, G1, G5, O30  Source: `docs/reports/followup_e_ka_step.md`; `zm_*`, `s0_*`, `katten_*` across 18:59:37 / 19:00:00
Finding: The Ka surface echo's contiguous extent below the surface peak (no atmosphere there, so a measure of range response) jumps from 360 m to 1,200–1,300 m at 19:00 (W and G unchanged within 40 m), with ≈1 km above the peak. Later in the granule (19:20–19:26) it reaches 1.6 km, with Ka "detecting" 0.5 M gates > 1.5 km above the surface where W detects 27 k. Ka detects no atmospheric echo in 18:42–18:59:37, so the Rayleigh-ice DWR_Ka−W test has no data before the boundary. Gas-corrected σ0_Ka − σ0_W steps −3.3 dB (±1 min; 90 % −3.7 to −2.7), −2.4 (±2), −2.0 (±3) and −1.6 (±6); the G − W control moves +0.5 to +1.5 dB. All columns contain C&S liquid. Surface-peak `zm_ka` falls 3.3–3.7 dB, but a wider range response lowers the peak by itself.
Impact: The 19:00 change is a Ka configuration or processing change, not only a gain change, and the calibration-vs-sensitivity dichotomy of §A.8(5e) does not apply as posed. The Ka calibration term must be per granule. Ka rows in the 19:00 granule within ≈1–1.5 km of strong echoes are contaminated by the skirt, so the 21 % Ka fill and the −19.26 coverage bracket are likely inflated; the 15:21 granule (360 m, like W) is unaffected. Ask JPL what changed (waveform, pulse compression, gain, processing) and how `s0` is computed, including gas correction.

### 2026-10-20 — `look_vector_ecef` is computed from attitude; surface range favours a body-fixed antenna
**FOLDED 2026-10-20**
Type: GAP-update
Refs: G27, D23  Source: `docs/reports/followup_f_mounting.md`; `look_vector_ecef`, `heading`/`pitch`/`roll`, W surface range, HALO `DEM_altitude`
Finding: In body axes, `look_vector_ecef` is exactly the body z-axis (tilts 0.000°, roll up to 37.8°). θ = arccos(cos pitch · cos roll) to 0.0045° RMS in turns, so the L2 geolocation assumes a nadir, body-fixed beam with zero offset, and the commissioned θ-vs-attitude test is circular. Independent test, 427 turning samples: θ_eff = arccos(h_AGL/r_sfc) tracks θ_b (correlation 0.87, median −0.9°; r_sfc/h 1.030 vs 1/cosθ_b 1.035); a stabilized beam would give θ_eff ≈ 0.
Impact: Body-fixed is favoured. Boresight offsets of a few tenths of a degree are not resolvable this way (DEM and terrain error), and any real offset is absent from the delivered look vector: ≈0.9 m in gate altitude and ≈21 m along track per 0.1° at 12 km. G27's lever arm, boresight and the HALO `tilt_angle` stay open.

### 2026-10-20 — ARTS SSDB catalog: Ka/W cover every size; G band truncated for 8 habits; ReadMe errata
**FOLDED 2026-10-20**
Type: fact
Refs: O27, D20, G1, O23  Source: `docs/reports/arts_catalog.md`, `arts_catalog.csv`, `arts_catalog_sizes.csv` (`SSD/TotallyRandom`, 35 habits, 1,649 size files)
Finding: Ka grid frequencies 31.3/31.5/35.6 GHz and 94.1 GHz have computed data for every size of every habit. Both 228 and 247.2 GHz (needed to interpolate CloudCube G) stop below the largest size for 8 habits: ICON/GEM graupel, hail and snow (Ids 29, 30, 32, 33, 34) at Dveq 3.97 mm (247.2) / 4.46 mm (228) of 5.00; 8-Column Aggregate at 4.36 of 5.00; Large Block Aggregate at 4.32 of 4.61; Spherical Graupel at 4.53 of 5.29. 34 frequencies on disk (the ReadMe's 10.65 GHz absent); all temperatures exist wherever a frequency exists; all ice is totally random (SSD_ARO holds liquid only). The DataSummary α, β describe the large-size end: all-size fits differ (e.g. Evans Snow β 2.07 vs 2.41, Sector Snowflake 1.79 vs 1.44). ReadMe vs disk: Liquid Sphere α 480 (ReadMe; the ice value) vs 523.6 on disk; Spherical Graupel 13/2.69 vs 16.05/2.716; Sector Snowflake Dmax/Dveq max 12.0/1.415 mm vs 10.24/1.31 mm; Short Column 34 vs 35 sizes.
Impact: S1 habit/database choice (O27) and S3 radar operator tables. Ka needs no special coverage handling. G-band rows for large graupel/hail/snow need a PSD truncation or extrapolation M term above Dveq ≈ 4 mm. Use per-size masses rather than the tabulated power law for small particles.

### 2026-10-20 — In 10.5 s HALO steps one C&S sub-profile lies in no [t − 5, t + 5) window
**FOLDED 2026-10-20**
Type: GAP-update
Refs: G23, O36  Source: HALO `time` vs C&S `Nav/gps_time` (whole flight); `scripts/build_coreg_0p5s.py`
Finding: Of 245 sub-profiles that fall in no window during ordinary 10.46–10.5 s HALO steps (another 96 sit in gaps > 11 s), 226 lie between two full 20-sub-profile windows and only 15 border a 19-count window. A 10.5 s step spans 21 sub-profiles at the 0.50138 s C&S cadence. Under the working rule, one sub-profile per such step enters no HALO average. Whether HALO skips it or uses a slightly wider window is unresolved (the offset sweep cannot resolve it).
Impact: 10 s y rows are unaffected (those sub-profiles and their radar rays simply carry no lidar row). The 0.5 s display file now holds the nearest profile within 0.5 s of a window edge, flagged `halo_hold` = 2. Ask J. Collins how sub-profiles are assigned to 10 s profiles.

### 2026-10-20 — Correction: in-ice DIAL RH_i must be judged against water saturation too
**FOLDED 2026-10-20**
Type: GAP-update
Refs: O32, D7, G2  Source: `followup_c_dial.json` (`RHw_DIAL_all_ice`, `by_depth_below_layer_top_m`), corrects the 2026-10-20 entry "In-ice DIAL RH_i: median 112 %…"
Finding: The same in-ice DIAL vapour pressure gives RH_w 5/25/50/75/95 % = 63/79/89/100/144 %. Water saturation corresponds to RH_i 113–146 % (median 125 %) at these temperatures, so the RH_i median of 112 % lies between ice and water saturation, as expected in mixed-phase cloud. The implausible part is narrower: 19.5 % of ice pixels exceed RH_w 105 %, concentrated 2–4 km below the layer top (median RH_w 127 %, 62 % > 110 %; low-level snow of 15:30–16:00).
Impact: Replaces "55 % of ice pixels > 110 % RH_i is hard to reconcile". The upper ≈2 km of ice is physically plausible; the deep low-level snow is not without a ≈3 K T bias or a DIAL in-cloud systematic. O32 stays open; dropsonde T/q_v is the discriminating test.

### 2026-10-25 — HALO 0.5 s cloud file delivered for 02-17: structure and coverage
**FOLDED 2026-10-25**
Type: fact
Refs: O36, D21, G23  Source: `Cloud_Plots/20260217_cloud_data.mat` (2.73 GB, MATLAB v7.3); `docs/reports/cloud_0p5s.md`
Finding: One struct `data` with groups `nav`, `cloudphase`, `cloud`, `column`, `cprofile`, `sprofile`, `surface`, `reference`, `QA`. The whole flight is at 0.5 s (33,765 profiles; nav identical to C&S, `gps_time` differs in 37 profiles by ≤ 0.072 s). `cloudphase` is on the 845-bin HALO `z` grid (identical). The file declares no units, descriptions or fill values; the PI announced a CF-compliant version (.mat or .h5).
Impact: A 0.5 s lidar source for co-registration and for retiring most of S_repr (O36). Reader: `nurture_oe.io.halo_cloud`.

### 2026-10-25 — 0.5 s file lacks attenuated backscatter and uncertainties relayed on 2026-10-09
**FOLDED 2026-10-25**
Type: conflict-with-PK
Refs: D21, D22, O36, G22  Source: `cloudphase/*`, `cprofile/*`, `sprofile/*` vs appendix A §A.8(3) / index O36 (contents relayed 2026-10-09)
Finding: Full-grid 0.5 s fields are β_p and δ_p (532, 1064) and the phase mask only. There is no full-grid β′ (total or per channel) and no uncertainty of any kind. Channel signals (`Ppara`, `Pperp`, `Pmol`, `AB`) exist only within ≈ −375/+250 m of cloud top (`cprofile`) and ±187 m of the surface (`sprofile`, with `SNR`). The HALO lead has verbally preferred β_p over β′; a request is pending (Joe, at/after the NURTURE meeting).
Impact: If this is all that arrives: D21 liquid/optically thick rows stay on 10 s β′ (Aerosol/WV), so a 0.5 s retrieval grid means mixed resolution (10 s rows as means of F over member columns); D22 drops to rung (iii) or the placeholder diagonal S_ε; O36 is retired only for HSRL-valid (above-cloud, thin-ice) β_p rows. Affects S2 (row construction) and S4.

### 2026-10-25 — Phase mask `cp` equals C&S CloudMask/Type; class 5 labelled "NLM"
**FOLDED 2026-10-25**
Type: GAP-update
Refs: G17, G23  Source: `cloudphase/cp` vs C&S `CloudMask/Type`; strings in the PI's `20260217_F1_cloudphase.fig` / `.png`
Finding: `cp` equals `Type` on all 19,730,512 finite pixels of the flight, with identical NaN pattern. The PI's colorbar labels, in order, are WATER, MIX, ICE, SPEC, AER., NLM, i.e. 0–5 with class 5 = "NLM" (meaning not given). So the 0.5 s mask and the C&S mask are one product; C&S `Type` is 0.5 s data on the HALO grid.
Impact: Narrows G17 (class 5 has a name; definition still needed) and the G23 mask-time-resolution question (the file is per 0.5 s profile; whether the classification itself uses 10 s averaging is still unknown).

### 2026-10-25 — 0.5 s β_p,532 in m⁻¹ sr⁻¹ and δ particulate (inferred); 1064 nm not the Aerosol/WV product
**FOLDED 2026-10-25**
Type: fact
Refs: D21, G22, G23  Source: 10 s window means ([t−5, t+5), 15:30–16:00) of `cloudphase/{bsc,dep,bsc1064,dep1064}` vs Aerosol/WV
Finding: `bsc` / `532_bsc` (km⁻¹ sr⁻¹) median 1.009 × 10⁻³ (IQR 0.949–1.089; n = 26,174), so `bsc` is β_p,532 in m⁻¹ sr⁻¹. β_p-weighted `dep` matches `532_aer_dep` (median difference ≤ 0.002 in each `532_bsr` bin) and differs from volume `532_dep` by 0.15 (bsr < 2) to 0.016 (bsr ≥ 10): `dep` is particulate δ_p. `bsc1064` is 0.55 × `1064_bsc` × 10⁻³ (5–95 % 0.10–0.78); the ice colour ratio is 0.57 vs 0.97 in Aerosol/WV, so 1064 calibration or units are unknown. `dep1064` matches neither 1064 product (0.006–0.04). All fields are unscreened (|δ_p| > 1 in 4.3 % of finite pixels).
Impact: Readers carry these as `*_inferred` attributes, never `units`. The 1.009 agreement is also weak support for the [t−5, t+5) window convention (no offset sweep run). 1064 rows from this file need the PI's calibration.

### 2026-10-25 — HALO lidar is processed as body-fixed; PK's 0.3–0.5 km radar–lidar offset assumed a nadir lidar
**FOLDED 2026-10-25**
Type: conflict-with-PK
Refs: G27, O36, D23, G21  Source: `surface/offset_angle`, `surface/pitch`, `surface/roll`; CloudCube `look_vector_ecef`; `docs/reports/check_halo_cloud.json`
Finding: `offset_angle` = cos(pitch)·cos(roll) to 1e-16 on all 33,744 finite profiles (751 with |roll| > 10°; acos median 2.75°). HALO processing therefore assumes a body-fixed lidar along the body z-axis, the same model as CloudCube's look vector (follow-up §A.8(5f)). Both beams lean forward with pitch together; radar gates lie 190 m (8 km) to 520 m (1 km altitude) ahead of the aircraft nadir, and so do the lidar's, if the model holds. The "≈ 0.3–0.5 km radar–lidar along-track offset" in O36/G27 assumed a nadir lidar.
Impact: The relative geometric offset is ≈ 0 apart from lever arm and boresights (still G27). The 0.5 s co-registration uses a body-fixed lidar (equivalent to time matching). Confirm lidar mounting with J. Collins.

### 2026-10-25 — Empirical radar–lidar lag ≈ −1.1 s at 0.5 s, constant with depth
**FOLDED 2026-10-25**
Type: new-GAP-candidate
Refs: G23, G27, O36  Source: Spearman(ln β_p, Z_W) over C&S-ice pixels vs radar time shift, 15:30–16:00, 1 km bands (`scripts/check_halo_cloud.py`, `figures/check_halo_cloud_lag.png`)
Finding: Peak lag (radar time − lidar time) −1.06, −0.93, −1.09, −1.19 s at 10.5, 9.5, 8.5, 7.5 km below the aircraft (peak ρ 0.91, 0.94, 0.85, 0.70; lower bands broad, ±0.25 s). A nadir lidar would give −2.13 to −1.53 s, scaling with depth; a body-fixed lidar 0. The constant ≈ 1.1 s (≈ 260 m, two 0.5 s profiles) is timing-like: a time-stamp or clock offset between CloudCube (interval mid-time) and the HALO 0.5 s stamps (centre assumed, G23). One segment, no bootstrap; not applied (`time_offset_s = 0`).
Impact: At 0.5 s the lag misregisters radar and lidar by about two columns; at 10 s it is ≈ 10 % of a window. Either an S_repr/M term or a correction once its cause is known. Ask J. Collins (0.5 s time-stamp convention) and JPL (time base).

### 2026-11-12 — lidar_ms test K5 (milestone M6) needs the Mie fixture that is created at M9
**FOLDED 2026-11-16**
Type: conflict-with-PK
Refs: D26, D32, O40  Source: appendix C §C.4.2 (M6: `polarization.py`, K1–K6; M9: `tests/lidar_ms/mie_fixture.py`), §C.4.3 K5
Finding: K5 runs closure C2 on `halo_ice_over_liquid` "with Mie-fixture droplet tables", but the Mie fixture is a milestone-M9 file. Decided with Joe on 2026-11-12: K5 is a skipped test at M6 (`tests/lidar_ms/test_polarization.py`) and runs once M9 exists. Every other M6 test passes; K3 and K4 use synthetic tables (a droplet-shaped table with c_perp = 0, and a Yang-shaped table with constant c_perp/p).
Impact: The C2-under-ice prediction (δ_liq in the first liquid bin < 1/10 of C1's 0.33) is still untested. That bears on O40. Appendix C §C.4.2 should list K5 under M9.

### 2026-11-12 — Under `pvc`, A_s ≥ 0.5 for isotropic near-180° scattering: C1 flag bits 0 and 2 need synthetic tables
**FOLDED 2026-11-16**
Type: OPEN-candidate
Refs: O41, D26  Source: `lidar_ms` M6, `tests/lidar_ms/test_polarization.py` (K6); parameter scan at HALO geometry and at a spaceborne fixture geometry (range 700 km, ρ_tr 50 µrad, ρ_fov 65 µrad)
Finding: Small-angle multiple scattering can at most halve the apparent particle extinction (equivalent-medium limit), so the accumulated single-scatter fraction of a liquid layer satisfies A_s ≥ 0.5 (isotropic) and is larger with the droplet factor (F ≤ 1). The minimum in the scan was 0.50, versus 0.63 for HALO liquid at 5–60 km⁻¹. Hence δ_acc ≤ 0.17, and C1's validity limit (δ_acc > 0.45, bit 0) cannot be reached with closed-form descriptors. A scan over two liquid layers (5–60 km⁻¹, a = 5–20 µm, gaps 30 m–1.8 km, FOV 1–4 mrad) gave no negative C1 increment (bit 2): after the first layer, forward-scattered light still in view dominates the attenuated unscattered beam (M ≈ 0.5–1.3 at the second top, local A_s ≈ 0.6 vs the threshold 2√A_s − A_s ≈ 0.96). K6 therefore raises bits 0 and 2 with synthetic near-180° tables: p rising to 8 off backscatter for bit 0, a backscatter spike with F → 0 for bit 2.
Impact: Within F(x), C1 only reaches δ_acc ≈ 0.11–0.17 in liquid without wide-angle light. Hu's δ_acc up to 0.45 belongs to footprints where wide-angle multiple scattering matters, and §C.2.6 does not route that light through C1. The O41 failure mode (negative C1 increment at a second layer's top) was not observed under pvc. The validation campaign (M12) should check both against `mc`.

### 2026-11-12 — lidar_ms M3–M5: test-construction choices that appendix C leaves open
**FOLDED 2026-11-16**
Type: fact
Refs: D27  Source: `tests/lidar_ms/test_anisotropy.py` (N2), `src/lidar_ms/derivatives.py` (`check_jvp`), `tests/lidar_ms/test_derivatives.py` (J1)
Finding: (i) N2: the 301 table nodes are spaced quadratically in γ/Θ over 0–10, giving a 4.4e-5 maximum error (appendix C measured 6e-5). Uniform spacing over 0–10 gives 4.4e-4, which fails the 2e-4 tolerance. (ii) `check_jvp` reports the normwise mismatch max|jvp − fd| / max|fd| per profile, tangent and output. Element-wise ratios are dominated by central-difference roundoff (≈1e-16 |F| / step) in elements whose derivative is far below the block maximum. Measured on `pvc`: α 6.9e-10 (appendix C: 5e-10), a 5.5e-9, β 3.1e-10, δ 3.7e-10 (`halo_liquid_30`), and up to 2.5e-8 on `halo_ice_over_liquid`. (iii) J1 compares jvp's real part with `simulate` at 1e-14 relative to each output's maximum. The real part carries the complex step's h² term (≈1e-68 here), which no element-wise test passes where the true value is 0.
Impact: None on F(x). It records how the fixed tolerances were applied.

### 2026-11-12 — CLAUDE.md locates `schema_sketch.py` and `make_refs.py` in `tests/lidar_ms/reference/`
**FOLDED 2026-11-16**
Type: fact
Refs: D32  Source: repository layout; `tests/lidar_ms/README.md`
Finding: The two scripts are in `tests/lidar_ms/`, as in the bundle README; only `pvc_port.py`, the `.in`/`.ref` files and the licence files are in `reference/`.
Impact: Cosmetic; update the CLAUDE.md "Current work" line at the next refresh.

### 2026-11-12 — TDTS transcription (§C.2.5) confirmed against multiscatter 1.2.11; native Dep8/Dep11 change hogan2008fig8 by up to 35 %
**FOLDED 2026-11-16**
Type: fact
Refs: D24, O45  Source: `lidar_ms` M7, `tests/lidar_ms/test_tdts.py` (R6, R7); native vs compat on the shipped spaceborne fixtures
Finding: In compat mode the wide-angle part matches all 16 TDTS references (8 `tdts_only*`, 8 `pvc_tdts`/`single_tdts_nolobe`) to ≤ 4.7e-9 relative, which is the print precision. This was the first execution of the §C.2.5 transcription. The C code picks the `lidar`/`radar` branch from its command line. compat infers it from the lobe test (Θ ≤ 0.1 rad anywhere in the profile → `lidar`, with every particulate class lobe-forming), which reproduces both families of references. Native vs compat, median ratio of β_w (range): `i3rc_lidar_exp1` 1.000 (1.000–1.000), `exp5` 1.000 (0.873–1.000), `calipso_cirrus_aerosol_wa_example` 0.980 (0.000–1.006), `benchmark_profile50_aniso` 1.008 (0.969–1.270), `hogan2008fig8` 0.65 (0.00–1.08). The drop comes from Dep8 (sources start at the first cloudy bin, so wide-angle light sourced by air above the cloud is dropped) together with Dep11 (air no longer carries the cirrus g = 0.85).
Impact: For spaceborne geometry the Dep8 choice of first source bin changes β_w by tens of percent above and near cloud top. It should be judged against `mc` in the M12 campaign (O45) before F-Lidar use. NURTURE `pvc` is unaffected.

### 2026-11-12 — TDTS pulse spreading falls up to 18 % below the diffusion law at n < 1; n(ν) has unbounded slope at ν → 0+
**FOLDED 2026-11-16**
Type: OPEN-candidate
Refs: O45, D27  Source: `src/lidar_ms/tdts.py` (identical to `tdts.c`), `tests/lidar_ms/test_tdts.py` (A9, J5)
Finding: (i) A9 holds (≤ 0.76 % at Δr/ℓ_t = 0.05–5, n = 0.1–30) in a uniformly filled thick medium, where V/I stays uniform. For a single pulse, the energy-weighted mean of s_w² − s_d² falls 18 % (Δr/ℓ_t = 0.05), 16 % (0.2) and 14 % (0.5) below (4/3)ℓ_t²(n + e^{−n} − 1) at n ≈ 0.2–1.5, and comes back within 2 % by n ≈ 10. The stencil mixes bins whose V/I differ, and the per-bin Ξ is concave in V/I. A9 was read as the uniform-medium test. (ii) The fast inversion n ≈ √(1.5ν)(1 + 0.2√(1.5ν)) has unbounded slope at ν → 0+, which is reached right after source injection (minimum ν 4.5e-14 on `i3rc_lidar_exp5`). Derivatives with respect to the source width (through a_eq) are therefore ill-conditioned there. On `i3rc_lidar_exp5` with a_eq tangents, check_jvp gives 5e-5, 1.2e-2 and 0.69 at FD steps of 1e-4, 1e-6 and 1e-8. That tangent is left out of J5; all other J5 cases are ≤ 1.4e-6. §C.2.8 lists the 1 % jump at ν = 1 but not this branch point.
Impact: K columns of β_w with respect to particle size (via the source width) can be noisy in spaceborne geometry; size this as part of S_MS / M with `mc`. Add the ν → 0+ point to §C.2.8's list of non-smooth points.

### 2026-11-12 — Gate proxies on Joe's machine (not the M13 benchmark)
**FOLDED 2026-11-16**
Type: fact
Refs: D28  Source: ad-hoc timing during M5 and M7; synthetic HALO-like profiles
Finding: `jvp` with `pvc`, 200 cloudy bins × 300 tangents: 0.036 s (Gate1, limit 0.5 s). `simulate` with `pvc`, 3600 × 845 curtain: 1.07 s (Gate2, limit 5 s). `jvp` with `pvc+tdts`, 200 bins × 300 tangents: 1.45 s at `wide_coarsen` 1, 0.39 s at 2, 0.13 s at 4 (Gate3, limit 0.5 s with coarsening ≤ 4).
Impact: These agree with appendix C §C.3.5: `pvc` passes with a wide margin; `tdts` with tangents needs `wide_coarsen` ≥ 2. Its accuracy is the M12 question (O45). Formal timings come at M13.

### 2026-11-12 — lidar_ms build M0–M8 complete: measured values against appendix C
**FOLDED 2026-11-16**
Type: fact
Refs: D24–D32, O35, O42  Source: branch `lidar-ms-build`, commits for M0–M8; `tests/lidar_ms/` (267 pass, K5 skipped); frozen values in `tests/lidar_ms/frozen/`
Finding: R1 single ≤ 1e-7 on all `*__single.ref` with atol 0. R2 compat pvc ≤ 4.7e-9 (all `*__pvc*.ref`; finite everywhere, including the NaN bins of `i3rc_lidar_exp5`/`exp6`). R3: native liquid within 0.82 % of compat, molecular class 98 % different in cloud (Dep2). R4: native pvc vs H06 4.27 % (30 km⁻¹, τ ≤ 1) and 8.55 % (10 km⁻¹, 1 < τ ≤ 3). R5 0.042 %. A5 5.2 % (appendix C: 4.7 %; M compared at the half-levels inside the slab). R6/R7 ≤ 4.7e-9. The §C.2.4 fixture is reproduced and frozen: β̂_liq/β̂_ss = 1.144, 2.209, 4.532, 9.323. K2 is frozen: A_s(base) 0.635 and δ_liq 0.034, 0.180, 0.293, 0.360. J2 ≤ 2.5e-8, J4 ≤ 1e-6, J5 ≤ 1.4e-6.
Impact: Everything F(x) needs from `lidar_ms` is built and regression-tested. Still open: M9–M11 (Monte Carlo, incl. the Mie fixture and K5), M12 (validation campaign → O35, O40–O46), M13 (benchmark report). `lidar_adapter.py` waits for the S1 LUT schema.

### 2026-11-12 — K5 not met: closure C2 with Mie droplet tables gives δ_liq = 0.067 under ice (C1: 0.327)
**FOLDED 2026-11-16**
Type: OPEN-candidate
Refs: O40, D26, D32  Source: `tests/lidar_ms/test_polarization.py` (K5, strict xfail; frozen values), `tests/lidar_ms/mie_fixture.py`
Finding: On `halo_ice_over_liquid` (ice δ = 0.4, isotropic near 180°; droplets a_eq = 8 µm, Mie fixture with Hansen–Travis v_eff = 0.1, m = 1.334), `pvc` with C2 gives δ_liq = 0.0669 in the first liquid bin, against 0.3265 from C1. The ratio is 0.20; appendix C predicted below 0.1. The same case with a synthetic sphere table (c_⊥ ≡ 0) gives 0. The Mie table's c_⊥(γ/Θ) is 1.4e-4 at γ/Θ = 0.1, 0.025 at 0.4 and 0.22 at 0.9: the glory region already depolarizes within one lobe width of backscatter, and the first-bin plus half-level carries the droplets' own lobe. Deeper bins: C2 0.19, 0.29, 0.36; C1 0.39, 0.45, 0.50.
Impact: C2 still removes most of C1's structural excess under ice, but less than predicted. Whether 0.067 is right is for the Monte Carlo (M12, O40). The near-180° droplet table shape, not only δ_j, drives C2 in liquid; S1 must supply it at the γ/Θ resolution used here (301 nodes to γ/Θ = 10).

### 2026-11-12 — lidar_ms M9: Monte Carlo tables and the test-only Mie fixture
**FOLDED 2026-11-16**
Type: fact
Refs: D25, D32  Source: `src/lidar_ms/mc/{tables,fixtures,geometry}.py`, `tests/lidar_ms/mie_fixture.py`, `tests/lidar_ms/test_mc_tables.py` (X1–X4)
Finding: (i) The inverse CDFs tabulate θ rather than μ = cos θ on the 2^16 nodes of §C.3.5, which keeps precision inside narrow forward lobes; P_ij are taken as linear in θ between nodes, and the CDF integrates that form exactly on an 8× refined grid. HG tables match the closed form to ≤ 1e-4 in μ (g = −0.3 to 0.95). (ii) Mie fixture: the water-cloud lidar ratio at 532 nm needs a size-parameter step ≤ 0.02 to converge to 0.2 % (S = 19.95, 19.31, 19.02, 18.99, 18.98 sr at Δx = 0.2, 0.1, 0.05, 0.01, 0.005; a_eq = 8 µm, v_eff = 0.1). At Δx = 0.02, S = 19.3, 19.0, 18.1 sr for a_eq = 5, 8, 12 µm, all inside X2's 18–20 sr. (iii) The fixture's matrices are renormalized to ∫P11 dΩ = 4π on their angle grid (a 3e-4 change); its refractive index (1.334 + 0i) and v_eff = 0.1 are test parameters, not database values.
Impact: None on F(x). The M12 campaign should use Δx ≤ 0.02 for droplet tables.

### 2026-11-12 — lidar_ms M10: scalar Monte Carlo confirms the A5 double-scattering integral; return-lobe paths are heavy-tailed in thin layers
**FOLDED 2026-11-16**
Type: OPEN-candidate
Refs: D25, O42, O40  Source: `src/lidar_ms/mc/{transport,estimator,driver}.py`, `tests/lidar_ms/test_mc_scalar.py` (X8, X7)
Finding: (i) On `halo_thin_slab` with the Gaussian-lobe fixture, the order-2/order-1 ratio integrated over the slab equals the A5 integral to −0.05 % and −0.08 % (two seeds, 4e8 packets, ε_ddis = 0.5). Every slab bin is within 3 SE (bin SE 3–17 %). (ii) Half of the double scattering, the return-lobe path (backscatter, then forward lobe towards the receiver), is estimated only when a packet redirected towards the detector collides again inside the layer above its first collision. In a thin layer this is rare, and the distribution of contributions is heavy-tailed: at ε = 0.1 and 0.3 with 4e7 packets the two top slab bins came out 37–62 % low, at 5–10 batch SE. The batch errors understate the true error there. ε = 0.5 and 4e8 packets (7 s on 8 workers) fix it for this case. (iii) Without DDIS (ε = 0) the local estimate under a forward peak seen from below (HG g = 0.85) is also heavy-tailed. X7 needed 4e6 packets before ε = 0 and 0.1 agreed within 3 batch SE; at 4e5 single bins differed by up to 7.5 SE. (iv) X7 is tested on per-bin totals and on each order summed over the τ ≤ 3 bins. A per-bin, per-order comparison of 75 pairs had one bin at 3.1 SE.
Impact: Reference runs for M12 should use ε ≈ 0.5, and the §C.2.7 spike diagnostic, not batch errors alone, should decide acceptance near layer tops. The n-tuple local estimate (BM11) is needed at small optical depth as well as large, so §C.2.7's "upgrade if the convergence test fails at large optical depth" should also name thin layers and the first bins of a layer. The default `McConfig.epsilon_ddis` (0.1) is Joe's decision (§C.4.6); it was not changed.

### 2026-11-12 — Wide-field limit A3 holds in the Monte Carlo only if non-lobe light is lost; with isotropic non-lobe light it is exceeded by 16–60 % at τ ≤ 1
**FOLDED 2026-11-16**
Type: OPEN-candidate
Refs: O45, D24  Source: `tests/lidar_ms/test_mc_scalar.py` (X9), `tests/lidar_ms/mc_cases.py` (`lobe_case`)
Finding: X9 (`halo_liquid_30_iso`, ρ_fov = 0.5 rad) with the Gaussian-lobe fixture that scatters the non-lobe half isotropically (ω = 1) gives a Monte Carlo total above A3 by 16 % (τ_mid = 0.23), 60 % (0.68) and 121 % (1.13), with batch SE ≤ 1 %. Order 1 is only 71 % and 33 % of the total in the first two bins: this is wide-angle multiple scattering, which A3 (and `pvc`) leaves out. The fixture X9 uses keeps half the extinction in the lobe, 2 % isotropic and the rest absorbed (ω = 0.52). That is the configuration in which A3 is exact, and the Monte Carlo then agrees to 0.45 % and 1.0 % at τ ≤ 1 (5 % at 0.05 isotropic: 0.7 %, 3.3 %). Appendix C does not say what the lobe fixture's non-lobe half does; this choice is recorded here.
Impact: Confirms that the Monte Carlo's lobe transport and time of flight reproduce the small-angle limit. The size of the wide-angle term at wide fields of view is real physics, not a solver error. For HALO's 0.5 mrad it is the O45 question for M12, with Mie, not isotropic, non-lobe light.

### 2026-11-12 — lidar_ms M10: conventions of solver `mc` that appendix C leaves open
**FOLDED 2026-11-16**
Type: fact
Refs: D25, D31  Source: `src/lidar_ms/forward.py` (`simulate_mc`), `src/lidar_ms/mc/driver.py`
Finding: (i) Scalar mode puts all of I in `beta_par` with `beta_perp` = 0 and `closure_used` = "mc_scalar". (ii) `beta_wide` is 0 (the Monte Carlo does not separate wide-angle light); `ms_factor` and `gamma2` are NaN; `a_s` comes from the order-1 and total tallies of the liquid classes; `stderr_*` are batch-mean errors of the order-summed tallies. (iii) `meta["mc_spike_max"]` is the largest single-contribution fraction in any bin with one-way τ ≤ 3, the §C.2.7 spike diagnostic. (iv) A warning is raised if `OpticalProfile.beta` differs from α ω P11(π)/4π of the `PhaseTables` by more than 1e-3; the Monte Carlo uses the tables. (v) `n_out` > N is refused for `mc`. (vi) In the estimator, the path length L is clipped at |x| (a one-ulp rounding) so that r_app ≥ d holds exactly (X6). (vii) The Gaussian receiver option weights arrivals by exp(−ρ²/(ρ_fov z)²), consistent with κ = 1 + ρ_tr²/ρ_fov² in `Instrument.kappa`. (viii) Throughput on Joe's machine: 2e5 HALO packets through a τ = 6 HG cloud in 0.7 s on one worker; 4e8 thin-slab packets in 7 s on 8 workers.
Impact: None on F(x). It records how M10 filled gaps in §C.2.7 and §C.3.3 for the M12 session.

### 2026-11-12 — P4 cannot be run: the cases of Hu et al. (2006, Table 1) are not in Project Knowledge
**FOLDED 2026-11-16**
Type: new-GAP-candidate
Refs: D25, D26, O40  Source: appendix C §C.2.7 (P4), §C.4.3; `tests/lidar_ms/test_mc_polarized.py` (`test_p4_hu_table1`, skipped)
Finding: P4 asks that "the spaceborne cases of Hu et al. (2006, Table 1)" fall on Eq. 3 within 2 %. Neither the table nor the paper is in `docs/pk_snapshot/` or the repository, and inventing the geometries, extinctions and droplet sizes would break hard rule 1. P4 is a skipped test; the Monte Carlo machinery it needs (polarized Mie, A_s and δ_acc from the order-1 and co/cross tallies) is built and tested. Asked the parent session on 2026-11-12 for the table.
Impact: The normative check that ties the Monte Carlo to the published depolarization relation is missing, and closure C1 rests on that relation. Needs Table 1 (lidar altitude, divergence, field of view, extinction, droplet size) from the paper.

### 2026-11-12 — P4 proxy: at a CALIPSO-like fixture geometry the Monte Carlo lies 3–11 % below Hu's Eq. 3, more for larger droplets
**FOLDED 2026-11-16**
Type: OPEN-candidate
Refs: O40, D26, O35  Source: `tests/lidar_ms/test_mc_polarized.py` (`test_p4_proxy_*`); geometry of the shipped `calipso_cirrus_aerosol_wa_example.in` (700 km, ρ_tr 50 µrad, ρ_fov 65 µrad), a fixture, not F-Lidar [GAP G6]
Finding: Polarized Monte Carlo, Mie droplets (v_eff 0.1), semi-infinite cloud from 15 m bins, ε_ddis = 0.5, 4e6 packets: A_s(MC)/Eq. 3(δ_acc(MC)) − 1 is −1.3 % in the first bin and −4.7 % to −7.8 % once δ_acc ≥ 0.1 (a_eq 8 µm, 20 km⁻¹; δ_acc → 0.188, A_s → 0.433). For a_eq 5 µm at 10 km⁻¹ the offset is −3 % (δ_acc → 0.17); for 12 µm at 40 km⁻¹ it is −11 % (δ_acc → 0.20). Batch SE of the offset ≤ 0.9 %. Against the closed form ((1−δ)/(1+δ))² the offsets are +4 % to +14 %. The polarized Mie path itself is verified (next entry), so this is either the physics of this geometry and these droplets, or a difference in setup from Hu et al. that cannot be checked without their Table 1. A strict xfail keeps the 2 % criterion visible, and a frozen band (−10 % to −4 %) keeps the result.
Impact: If confirmed at Hu's own cases, C1's no-free-parameter relation carries a droplet-size-dependent bias of several percent in A_s at spaceborne geometry. This bears on O40 (C1 vs C2) and on how C1 is weighted in S_ε. For HALO geometry it is part of the M12 campaign.

### 2026-11-12 — lidar_ms M11: polarized Monte Carlo verified against independent Jones-vector quadrature (P1–P3)
**FOLDED 2026-11-16**
Type: fact
Refs: D25, D31  Source: `src/lidar_ms/mc/{transport,estimator,driver}.py`, `tests/lidar_ms/jones_double.py`, `tests/lidar_ms/test_mc_polarized.py`
Finding: (i) P1: order-1 ⊥/∥ equals δ_j to 1e-10 (δ = 0.4 fixture); Mie spheres and Rayleigh air give ⊥ ≤ 1e-12 ∥. (ii) P2: a direct quadrature of second-order backscatter that propagates Jones vectors with the scatterer's amplitude matrix (no Stokes rotations; converged to 1e-7) gives, for a Rayleigh slab (τ 0.09, ρ_fov 0.1 rad), ⊥/∥ = 0.11001; Monte Carlo 0.10995 ± 0.0011, with ∥ and ⊥ magnitudes within 1.2 and 0.8 SE. The same check for one Mie sphere size (a = 2.5 µm), beyond the catalogue: 0.4132 vs 0.4137, within 0.2 and 0.6 SE. Flipping the rotation sense only in the transport, or only at the analyzer, moves ⊥/∥ to 0.68 (≈ 90 SE); flipping it everywhere is a mirror convention and leaves every observable unchanged. The P34 sign enters linear depolarization only as −P34². (iii) P3: transmitted polarization at 45° (S0 = (1, 0, 1, 0), co/cross referred to the rotated analyzer) agrees with 0° per order and per bin, as paired same-seed differences. Order 1 agrees to rounding, so P3 uses a floor of 1e-12 of the bin total. Per bin, with 150–300 comparisons, the limit is the Bonferroni/Student-t multiplier with the same family-wise false-alarm rate as one 3-SE test; one Rayleigh bin was at 3.5 SE, as expected for that many comparisons. (iv) When the intensity after scattering is zero (S_I = 0, e.g. Rayleigh at 90° with Q = 1) the packet gets W = 0 and is dropped.
Impact: The sign conventions §C.2.7 leaves to "the normative tests" are fixed and verified. Appendix C should state how "3 SE in every bin" is applied when a test compares many bins (X5, X7, P3). Single per-bin 3-SE checks over ≥ 100 bins fail by chance at about the rate seen here.

### 2026-11-12 — lidar_ms build M9–M11 complete
**FOLDED 2026-11-16**
Type: fact
Refs: D25, D32, O40  Source: branch `lidar-ms-build`, commits for M9, M10, M11; `tests/lidar_ms/` (310 pass, 1 skipped: P4; 2 strict xfail: K5 prediction, P4 proxy at 2 %)
Finding: Solver `mc` is built: scalar and polarized, DDIS, roulette, batches on worker processes, `simulate(..., config=SolverConfig(solver="mc"), phase=PhaseTables)`. X1–X9 and P1–P3 pass; K5 runs and misses its prediction (0.067 vs < 0.033); P4 waits for Hu et al. (2006) Table 1. Monte Carlo tests carry `slow` (17 tests, ≈ 40 s on 8 workers).
Impact: The reference tier is ready for the M12 campaign. Use ε_ddis ≈ 0.5 and watch the spike diagnostic near layer tops.

### 2026-11-20 — lidar_ms M12a step 1: spec amendments built (rule 5 tally, P5, X10, K5/K5b, scalar δ, family-wise rule)
**FOLDED 2026-12-02**
Type: fact
Refs: D33, D25, O40  Source: `src/lidar_ms/mc/{transport,estimator,driver}.py`, `src/lidar_ms/{forward,schema}.py`; `tests/lidar_ms/{test_mc_p5,test_mc_scalar,test_mc_polarized,test_polarization,mc_cases}.py`
Finding: (i) Large-angle-event tally (§C.2.7 rule 5): each packet carries a counter per threshold (`theta_max`, and `McConfig.theta_wide_check` = 0.3 rad); a contribution's class is that count plus one if Θ_d exceeds the threshold. `Returns.beta_wide` of `mc` is class ≥ 2 at `theta_max`; `run_profile` returns classes 0/1/≥2 at both thresholds with batch values. X10 passes: classes sum to the bin total to 1e-12, every order-1 contribution is in class 1, and on the X9 fixture the one-event class follows A3 at τ ≤ 1. On the `halo_liquid_30_iso` lobe fixture (half the extinction isotropic) class ≥ 2 is 9.1 % of the return at 0.1 rad and 8.3 % at 0.3 rad (2e5 packets, whole profile). (ii) P5 passes to 2e-15 relative (orders 3–5, 25 random non-coplanar paths each, Mie spheres a = 0.5 and 2.5 µm, exact S1, S2), comparing all four Stokes elements with V = −2 Im(E_p E_q*) (Bohren & Huffman). Mutations are caught: rotation sense flipped (error ≈ 2), P34 set to zero (≈ 1.2), P34 sign flipped (≈ 2). So P5 also fixes the sign of P34 through V, which P2 could not. The six-distinct-element table lands in its slots through both the local-estimate and the redirection table paths. (iii) K5 is now a regression and passes: C2 under ice gives δ_liq = 0.0669, 0.1947, 0.2907, 0.3559 at **7.5, 22.5, 37.5 and 52.5 m** below liquid top. The build's "deeper bins" are therefore the next three 15 m bins, not 37.5/67.5/97.5 m: the near-equality with C1's liquid-alone K2 values (0.180, 0.293, 0.360 at 37.5/67.5/97.5 m) is a coincidence of depth. (iv) K5b: C2 on the same liquid with the ice removed gives 0.0366, 0.1145, 0.1925, 0.2636, 0.3235, 0.3708 at 7.5–82.5 m, so the ice-induced increment is +0.030, +0.080, +0.098, +0.092, +0.077, +0.059. (v) The derived δ properties of `Returns` are NaN in scalar Monte Carlo mode. (vi) The family-wise multiplier of the M11 build used the level 0.27 %/n with a normal tail, which gives t* = 3.45 for n = 1 and 5.49 for n = 100: about 0.45 SE looser than rule 3. Now t* = Student-t quantile at 0.0074/n (3.00, 4.02, 4.91, 5.03, 5.53 for n = 1, 10, 75, 100, 300) plus the τ ≤ 3 sum within 3 SE, applied in X5, X7 (per bin and per order) and P3. All pass. `pytest tests/lidar_ms`: 321 passed, 1 skipped (P4), no xfail, 57 s.
Impact: C2 under ice should be read against C2 on the liquid alone (K5b), not against C1: in this case the ice adds 0.03–0.10 to δ_liq in the first 50 m. The wide-angle class lets M12a separate closure error from light that `pvc` leaves out (§C.4.5) and measure wide-angle light at HALO by rule 5 rather than by order ≥ 3.

### 2026-11-20 — lidar_ms M12a step 2: kick-off prints (C1 vs C2 at equal depths; size of Asm8)
**FOLDED 2026-12-02**
Type: fact
Refs: O40, D26  Source: `scripts/lidar_ms_validation.py kickoff` → `docs/reports/lidar_ms_validation_kickoff.{md,csv}`
Finding: On the same liquid (30 km⁻¹, a_eq 8 µm, Mie droplet table) with `pvc` native, C2 − C1 in δ_liq is +0.003 in the first 15 m bin and grows to +0.064 deeper down when the liquid is alone. Under ice of optical depth 2 it is −0.26 in the first bin and −0.15 at 300 m. Range alone (8.3 vs 9.3 km) changes δ by ≤ 0.005. Asm8 for the droplet tables (mean of 1 − P33/P11 weighted by P11 sin θ) is 7.4e-4, 4.8e-4 and 3.5e-4 over θ ≤ 0.1 rad for a_eq = 5, 8 and 12 µm, and ≤ 1.1e-4 over θ ≤ Θ.
Impact: Asm8 is negligible for droplets at 532 nm; any C2 bias found in M12a comes from the single-Gaussian coangle distribution or from `pvc` itself, not from replacing (P22 + P33)/2 by P11. On liquid alone the two closures differ by up to 0.06 in δ, six times the 0.01 yardstick, so M12a can tell them apart.

### 2026-11-20 — lidar_ms M12a step 3: ε pilot confirms the pair 0.25/0.5; ε = 0.1 fails silently on the thin slab; ice bins cannot meet rule 1(a) at 15 m
**FOLDED 2026-12-02**
Type: fact
Refs: D33, O35, O45  Source: `scripts/lidar_ms_validation.py pilot|timing|estimate` → `docs/reports/lidar_ms_validation_pilot.md` (+ JSON)
Finding: (i) HALO liquid (30 km⁻¹, 8 µm, polarized, 4e7 packets × 2 seeds) at ε = 0.1/0.25/0.5/0.75: max relative SE of β̂ in the 7 in-cloud τ ≤ 3 bins is 0.68/0.54/0.64/1.38 %, run time 29/26/21/17 s at 16 workers, so the figure of merit 1/(SE²·t) is 746/1309/1136/306. (ii) X8 slab against A5 (2e8 packets × 2 seeds): ε = 0.1 has a bin 15.6 batch SEs off the truth (−34 %), while 0.25, 0.5 and 0.75 stay within 2.1 SE. All ε pairs pass rule 1(c) on both cases, so rule 1(c) catches the ε = 0.1 failure only when the other run is accurate. (iii) The predicted deep-bin SE growth (1−ε)^(−n/2) is not seen at τ ≤ 3 (fitted n_eff from −3 to 1.6). (iv) Throughput saturates at 12 workers (1.5, 1.8 and 1.8e6 packets/s at 8, 12 and 16). (v) Estimate for the campaign at the pair 0.25/0.5: ≈ 9 h at 12–16 workers (11 h at 8), a lower bound. The liquid set converges; 6 of 9 synthetic ice cases and the two layered cases with ice reach the cap (2e9 packets or 30 min), because their 15 m ice bins hold τ of only 0.005–0.05 and need 1e9–3e10 packets for a 1 % SE.
Impact: Reference runs use ε = 0.25 and 0.5 (rule 1(c) pair). The library default stays 0.1, a decision for Joe (§C.4.6), but the slab shows 0.1 is unsafe for reference work near layer tops. Unless Joe decides otherwise, the ice bias statistics will rest on fewer bins (unconverged bins excluded).

### 2026-11-20 — TAMUice2016 reader: 532 nm is not native (0.53/0.54 µm); README P34 vs file P43; P43 = −P34 confirmed against Mie; forward peak unresolved for large crystals
**FOLDED 2026-12-02**
Type: GAP-update
Refs: G20, O26, O44, D18  Source: `~/Documents/data/SSP/TAMUice2016-1-0/Data_0.2_15.25/*/Rough*/{isca,P*}.dat`, README_0.2-99um.txt; `src/nurture_oe/ssp/tamuice2016.py`, `tests/test_tamuice2016.py`
Finding: (i) There is no native 0.532 µm. The neighbours are 0.53 and 0.54 µm, and the reader uses the nearest (0.53 µm) with a warning. (ii) The README calls the fifth element P34 in its text but lists `P43.dat`; the file name is kept. For near-spherical smooth droxtals (D = 2–4 µm) the stored P43/P11 anti-correlates with Lorenz–Mie P34/P11 of equal-volume spheres (m = 1.31, test value; r = −0.70, −0.77, −0.78), so P34 = −P43 (the convention of `lidar_ms` and the Mie fixture, fixed by P5). (iii) ∫P11 sin θ dθ on the native 498-angle grid is 2 within 0.1 % for D ≤ 100 µm, but 1.94 at 1 mm and 1.02 at 10 mm (8_columns, Rough050): the 0.01° first step does not resolve large crystals' forward peaks. (iv) `config/paths.yaml` named `TAMUice2016-1.0` and `TAMUoic2019-1.1`; the folders are `-1-0` and `-1-1` (corrected). (v) M12a bulk tables (exponential PSD in D_max, a = √(⟨A⟩/π), weights N·C_sca, Rough050) at 0.53 µm: 8_columns a = 20/50 µm δ_π = 0.576/0.572, S = 60.3/58.7 sr; single_column 0.556/0.531, 72/83 sr; plate 0.485/0.408, 166/237 sr. Renormalization of the bulk P11 is ≤ 0.15 %. a = 150 µm is not run with TAMUice2016: its lobe (1.1 mrad) is below ten native angle steps.
Impact: For S1 (lidar LUT): wavelength interpolation 0.53–0.54 µm is an M term [G20]; any lidar use of large crystals needs a forward-peak treatment beyond the native grid. The PSD used here is test configuration only: OE priors may use a different gamma μ (Joe, 2026-11-20).

### 2026-11-20 — lidar_ms M12a step 4: liquid stage 1 — pvc bias by τ, range interacts with α (stage 2 run), wide-angle light above 2 %, Dep4/Dep10, C1/C2
**FOLDED 2026-12-02**
Type: fact
Refs: D33, D34, O35, O40, O42, O45  Source: `scripts/lidar_ms_validation.py run liquid` / `report` → `docs/reports/lidar_ms_validation_{beta,delta,cases}.csv`, `lidar_ms_validation_tables.md`
Finding: (i) All 18 stage-1 cases converge under rule 1 in all evaluated bins (291 liquid bins at one-way τ ≤ 3), with 1.6e7–2e9 packets per run (ε = 0.25 and 0.5), 76 min in total at 12 workers. (ii) β̂ bias of `pvc` (native, C2 tables) against `mc`, mean ± s.d. by one-way τ: −1.2 ± 1.4 % (0–0.5), −1.3 ± 2.6 % (0.5–1), −6.2 ± 5.2 % (1–2), −11.9 ± 5.6 % (2–3); worst −23.9 % (60 km⁻¹, a = 5 µm, τ ≈ 3). `pvc` underestimates at depth in every case. (iii) Range interacts with α: at a = 8 µm the mean bias at τ 1–2 goes −11.8, −5.9, −0.5, +0.2 % from 3 to 12 km range at 10 km⁻¹, but +0.1, −2.3, −6.5, −10.4 % at 30 km⁻¹. For τ < 2 the bias roughly follows footprint over mean free path (α R ρ_fov). Stage 2 (the other 30 cases) is therefore being run. (iv) Wide-angle light (§C.2.7 rule 5, ≥ 2 large-angle events, θ_max = 0.1 rad) is 1.0–15 % of the τ ≤ 3 return (at 0.3 rad: 0.5–9.5 %), rising with α and range. It exceeds the 2 % criterion of §C.4.5 in every case except α = 5 km⁻¹ and 10 km⁻¹ at 3 km. `pvc+tdts` reduces the mean |bias| strongly where α ≥ 30 km⁻¹ (8.9 → 2.3 %, 15.9 → 7.7 %) and by ≤ 2.5 points where α ≤ 10 km⁻¹. (v) Dep4-as-coded changes the mean |bias| by ≤ 0.1 point. Dep10-as-paper is closer to `mc` in all 12 cases where it differs (by 0.3–4.6 points of mean |bias|); it is identical to native at α ≥ 30 km⁻¹ beyond 3 km, where the field-of-view clip does not act in the evaluated bins. (vi) δ of the liquid class (yardstick 0.01): in the first liquid bin C1 −0.0009 mean (1 of 18 bins > 0.01, max 0.011) and C2 +0.0016 (none > 0.01, max 0.0066). Deeper, C1 +0.045 (248 of 273 > 0.01, max 0.119) and C2 +0.044 (251 of 273, max 0.081). C2 also exceeds the δ of the one-event class of `mc` by +0.053 on average, so its excess is not caused by wide-angle light.
Impact: First size of the M term for β rows at HALO in liquid: about 1 % at τ < 1, 6 % at τ 1–2, 12 % at τ 2–3, with a range dependence. No variant or closure is adopted (§C.4.6). The evidence bears on Dep10 [O42] (paper closer), on tdts at HALO for dense liquid [O45], and on C1 vs C2 [O40] (both overestimate δ below the first bin by ≈ 0.04).

### 2026-11-20 — lidar_ms M12a: `mc` assigns a contribution to the class of the last scatterer, `pvc` to the backscatterer
**FOLDED 2026-12-02**
Type: OPEN-candidate
Refs: D33, O41, O43  Source: §C.2.7 local estimate (P_j(Θ_d) at the final collision); `src/lidar_ms/mc/estimator.py`; liquid stage-1 runs
Finding: The local estimate splits each contribution by the class j of the collision that sends light to the receiver. `pvc` (H08) splits by the class of the near-180° event. When light backscattered by one class is forward-scattered by another on the way back, `mc` books it under the forward scatterer. In the liquid set the molecular class in cloud therefore appears +69 % (up to +253 %) in `pvc` against `mc`. In liq_a10_r8_R9km at τ = 2.8 the `mc` molecular enhancement over single scattering is 3.0 against 7.8 for `pvc`, about its square root, as expected if only the outgoing half is kept. The liquid class is affected by ≤ 0.2 % (air β ≈ 0.2 % of liquid β). The total over classes is unaffected.
Impact: The per-class β and δ comparisons are unreliable wherever another class forward-scatters on the return path: liquid under ice (layered set) and both classes in the mixed set [O41, O43]. Also the HSRL molecular channel (an air backscatter event, whatever follows). Option (a), the default unless Joe decides otherwise: report the total return in the layered and mixed sets, with the per-class split marked as not comparable. Option (b): an extra `mc` tally keyed by the class of the (last) large-angle event, which requires each packet to carry that class. This is a change to the reference specification, so Joe's call; it would need the layered and mixed sets re-run (about 1–3 h at 12 workers). The layered and mixed runs are held until Joe answers.

### 2026-11-20 — lidar_ms: backscatter-class tally added to `mc` (Joe's decision, option (b) of the entry above)
**FOLDED 2026-12-02**
Type: fact
Refs: D33, D34, O41, O43  Source: `src/lidar_ms/mc/{transport,estimator,driver}.py`, `McConfig.backscatter_class`; `tests/lidar_ms/test_mc_backscatter_class.py`; `scripts/lidar_ms_{mcrun,report}.py`
Finding: (i) With `McConfig.backscatter_class=True`, `run_profile` also returns `backscatter` (N, J, 3, 2) and its batches. Each contribution is booked under the class of its last large-angle event (angle > theta_max), split by event class (0, 1, ≥ 2) and polarization. The packet carries its Stokes vector split by class: Sb[j] = (σ_j/σ) P_j L S / p_mix at a large-angle event; elsewhere the same linear map as S. So Σ_j Sb[j] = S, the polarization of each class is exact, and no random numbers are drawn. The §C.2.7 tallies are unchanged (bit-identical with the flag on), and `Returns` is unchanged. The flag costs ≈ 30 % more run time. (ii) Tests (7, all pass; suite 331 passed, 1 skipped):
- the existing tallies are bit-identical with the flag on;
- summed over classes, the split equals the bin total and the event classes to 1e-12, per batch;
- with one class it equals the last-collision split;
- on the lobe fixture with isotropic air (both classes flat near 180°), the one-event enhancement over order 1 of air and liquid agrees in every bin within the family-wise rule, with a floor of 1e-4 (residual ≤ 1e-5). The last-collision split fails the same check by > 20 SE.

(iii) On liq_a10_r8_R9km (HALO, Mie, 8e6 packets), the air enhancement in cloud by backscatter class is 1.75, 2.62, 3.70, 5.03 at τ = 0.5, 1.0, 1.4, 1.9 against `pvc` 1.68, 2.55, 3.68, 4.93 (last-collision split: 1.36, 1.66, 1.98, 2.32). The liquid class changes by ≤ 0.2 %. On lay_ice_over_liq the first liquid bin's enhancement is 11.8 by backscatter class, 5.3 by last collision and 8.8 from `pvc`. (iv) Light with two or more large-angle events goes to the class of the last one. That favours classes with a large wide-angle scattering share. `pvc` does not model this light. (v) The campaign runs the layered and mixed sets with the flag; the liquid and ice sets keep the last-collision split, which is equivalent there except for the air class in cloud (marked in the report). (vi) The report's `pvc+tdts` comparison is skipped where a lobe-forming class has ω g < 1/2 (§C.2.2), as for the synthetic ice fixture (g just under 0.5).
Impact: Per-class β and δ of the layered and mixed sets [O41, O43] are compared with `pvc` on the same split, which is also the HSRL molecular/particulate split. §C.2.7 could name the backscatter-class tally as the reference for per-class comparisons; for Joe and Fable at the next fold.

### 2026-11-21 — lidar_ms M12a step 5: first size of S_MS for β rows at HALO (all sets)
**FOLDED 2026-12-02**
Type: fact
Refs: O35, D33, D34  Source: `docs/reports/lidar_ms_validation.md` §2, `lidar_ms_validation_beta.csv`
Finding: 81 cases (48 liquid, 9 synthetic ice, 18 TAMUice2016 ice, 3 layered, 3 mixed), 17.5 h at 12 workers. 24 cases reached the cap, all with ice; liquid and mixed converge everywhere. `pvc` native against `mc`, β̂ bias of the particulate class, mean ± s.d. at one-way τ 0–0.5 / 0.5–1 / 1–2 / 2–3:
- liquid: −1.1 ± 1.5, −2.3 ± 3.2, −7.5 ± 5.2, −13.5 ± 6.2 %;
- synthetic ice: −1.3, −3.5, −4.8, −10.1 %;
- TAMU columns: −3.5, −11, −13, −17 to −21 %;
- TAMU plates: −7.7, −18.4, −17.7, −24.4 %;
- liquid in mixtures: −4, −7, −10, −17 %;
- ice under liquid: −33 % at τ 2–3.

`pvc` is low in almost every bin; the worst bin is −40 %. In liquid the bias depends on α R and a at fixed τ (two regimes, report §3).
Impact: For S4: the M term for β rows cannot be a single percentage. A first form is a function of τ and class, with a geometry dependence for liquid, and larger for ice than Asm4 suggests. Rows at τ > 2 under another layer carry −30 to −45 %. The bias is systematic, not random, so it belongs in M as a correlated term, or in a correction that Joe would have to approve (D34 forbids tuning F).

### 2026-11-21 — TAMUice2016 ice: `pvc` 2–4× more biased than on the synthetic fixture; intermediate-angle forward scattering outside the Asm4 lobe
**FOLDED 2026-12-02**
Type: OPEN-candidate
Refs: O44, O35, D34, G20  Source: report §4; bulk tables of `scripts/lidar_ms_cases.py` (exponential PSD, Rough050, 0.53 µm)
Finding: Mean |bias| of the total return at a = 20 µm is 7–15 % (TAMU) against 2–7 % (synthetic); ice class at τ 0.5–1 is −11 % (columns) and −18 % (plates) against −3.5 %. The bulk TAMU tables have g = 0.75–0.88 and put 7–13 % of the scattered energy between 2Θ and 0.1 rad, and 17–30 % between 2Θ and 0.3 rad (Θ = λ/πa). The synthetic fixture puts ≈ 1 % there. `mc` keeps this light in view at HALO's footprint; it is in the one-event class, since the wide-angle class is only 0.3–3.7 % of the return, and `pvc+tdts` changes the bias by ≤ 3 points. Example, 8_columns a = 20 µm, α = 1 km⁻¹, τ = 2.66: enhancement over single scattering 4.6 (`mc`) against 2.6 (`pvc`). The deficit orders with the intermediate-angle energy (plates worst). C2 δ is high by +0.02–0.05 for the same reason. `isotropic` as the near-180° descriptor lands closer than `table` in 13 of 18 TAMU cases, but only by offsetting this deficit. `yang` is worse than `table` in 31 of 32 ice cases.
Impact: Asm4 (half the energy in one Gaussian lobe of width λ/(πa)) does not describe rough-crystal forward scattering at 532 nm for HALO. Options for Joe (none taken):
(a) inflate M for ice rows by habit;
(b) a two-component forward lobe: a departure beyond Dep1–Dep11;
(c) an effective lobe width/energy derived from the table by a stated rule, not fitted to `mc`; fitting it to `mc` would breach D34;
(d) revisit with the S1 LUT design.

Bears on O44 (choice of descriptor) and on the S1 lidar LUT, which would need the forward energy distribution, not just a_eq.

### 2026-11-21 — Closures: C2 never materially worse than C1; both overestimate δ below the first bin
**FOLDED 2026-12-02**
Type: fact
Refs: O40, D26  Source: report §5, `lidar_ms_validation_delta.csv`
Finding: δ bias (closure − `mc`), converged bins, by set:
- **First liquid bin (liquid set):** both closures within 0.01 in 45 of 48 cases (C1 mean −0.0003, C2 +0.0027).
- **Deeper liquid:** C1 +0.043 (max 0.12), C2 +0.037 (max 0.08).
- **Liquid under ice, first bin:** C1 +0.097 (max 0.32), C2 +0.018.
- **Liquid in mixtures, deeper:** C1 +0.133 (max 0.33), C2 +0.059 (max 0.16).
- **Ice:** C2 +0.006 (synthetic), +0.023 to +0.028 (TAMU columns), +0.049 (plates); first bins ≤ 0.001.

C2 exceeds the one-event-class δ of `mc` by at least as much as it exceeds the total δ, so the excess is closure error, not wide-angle light. In no set is C2 worse than C1 by more than 0.003 in mean.
Impact: The evidence supports C2 for all profile types (the O40 question "C2 for liquid-only profiles"), which removes along-track closure switching. Joe's decision (§C.4.6). Both closures need an M term for δ rows of about 0.04 below the first liquid bin, more in mixtures and under ice.

### 2026-11-21 — Layered set: flag bit 2 never raised; ice under liquid −33 to −46 % with no flag
**FOLDED 2026-12-02**
Type: OPEN-candidate
Refs: O41, O43  Source: report §9, layered cases (backscatter-class split)
Finding: In the three layered cases, bit 2 (C1 increment negative) is never raised. At the top of the second layer C1 is too high, not negative: δ 0.139 against `mc` 0.068 in lay_two_liquid, 0.359 against 0.041 under ice. Bit 3 (C1 under another class's lobe) is raised in both liquid-under-ice bins, where C1 fails. Ice under thin liquid (lay_liq_over_ice) has the largest β̂ deficit of the campaign: −33 % at τ 2 and about −46 % at τ 3 (60 m blocks −28 ± 15 %). No flag is raised by either closure there.
Impact: Bit 2 does not mark the second-layer failure of C1 (O41). The narrow-lobe-under-wide-lobe composition in `pvc` is the weakest regime found. Candidates for Joe: a flag keyed on a narrow-lobe class lying below a wide-lobe class within the field of view, and/or a large M term for such rows. Mixtures show the same mechanism in their liquid class (next entry).

### 2026-11-21 — Mixed set: liquid class degrades with the ice share; single Gaussian lobe in mixtures
**FOLDED 2026-12-02**
Type: fact
Refs: O43  Source: report §10
Finding: Total 10 km⁻¹, liquid 8 µm + synthetic ice 50 µm. Liquid-class β̂ bias at τ 2–3 is −12 % (10:1), −19 % (1:1) and −20 % (1:10); at τ 1–2 it is −2, −11 and −16 %. The ice class stays within −4 % to τ 2 at all ratios. The total is worst at 1:1 (−15 % at τ 2–3). `yang` for the ice worsens the total to −8, −19 and −16 % mean. δ of liquid deeper: C2 +0.059, C1 +0.133.
Impact: O43: one combined Gaussian lobe is adequate for the ice class but not for the droplet return in ice-dominated mixtures. M for liquid rows in mixed-phase bins should grow with the ice extinction fraction.

### 2026-11-21 — Dep4 immaterial; Dep10-as-paper closer to `mc` in all 53 cases where it differs
**FOLDED 2026-12-02**
Type: fact
Refs: O42  Source: report §7, `pvc.variants(dep4="coded")`, `pvc.variants(dep10="paper")`
Finding: Over all 81 cases:
- Dep4-as-coded changes the mean |bias| by ≤ 0.33 points and is never closer to `mc`.
- Dep10-as-paper differs from native in 53 cases and is closer to `mc` in all 53, by 0.01–6.1 points (largest at 3 km range: liq_a30_r5_R3km 12.7 → 6.6 %). It is identical to native where the field-of-view clip does not act in the evaluated bins.
Impact: O42: evidence for adopting Dep10 as in the paper (reverting that departure from the C code) and for keeping Dep4 as is. Joe's decision; the default is unchanged.

### 2026-11-21 — Wide-angle light at HALO exceeds 2 % in most liquid cases, contrary to the §C.1 regime expectation
**FOLDED 2026-12-02**
Type: conflict-with-PK
Refs: O45, D24  Source: report §8; appendix C §C.1 "Regime" bullet
Finding: Wide-angle class (§C.2.7 rule 5, θ_max = 0.1 rad) share of the τ ≤ 3 return:
- liquid: 0.4–17.7 %, above 2 % in 34 of 48 cases (all α ≥ 30 km⁻¹; 10 km⁻¹ from 9 km; 5 km⁻¹ at 12 km), up to 39 % in one bin;
- synthetic ice: 0.1–1.0 %;
- TAMU ice: 0.3–3.7 % (> 2 % only at 3 km⁻¹);
- layered: 0.8–7.0 %;
- mixed: 3.4–4.3 %.

`pvc+tdts` cuts the mean |bias| where α ≥ 30 km⁻¹ (e.g. 14.7 → 6.5 %) and by ≤ 1–2.5 points elsewhere. §C.1 expected wide-angle light to "mostly leave the view" so that `pvc` alone suffices for NURTURE. The campaign refutes that for dense liquid.
Impact: D24 says `pvc` always and `pvc+tdts` for spaceborne geometry. The evidence suggests `pvc+tdts` for HALO liquid with α ≳ 30 km⁻¹ or α R ρ_fov ≳ 0.1. Its cost is Gate3 (M13). Its `wide_coarsen` accuracy is M12b. Joe's decision. The §C.1 bullet needs amending at the fold.

### 2026-11-21 — Ice reference bins miss rule 1 at the cap: proposal for the n-tuple local estimate
**FOLDED 2026-12-02**
Type: OPEN-candidate
Refs: D33, D25  Source: report §1; `cache_dir/lidar_ms_validation/run_ice_*.log`
Finding: 15–23 % of the τ ≤ 3 bins stay unconverged at the cap (2e9 packets or 1800 s per ε run) in each ice set and in the layered set (14.8 % synthetic, 17.7 % columns, 23.0 % plates, 20.1 % layered). The 5 % escalation threshold of the plan is exceeded. All of them fail rule 1(a) (SE ≤ 1 % of β̂) at τ 0.6–3.0, median ≈ 2.4. The cause is the thin 15 m ice bins (τ 0.005–0.05), as the pilot predicted. The 60 m blocks converge (35–50 of 49–50 per case).
Impact: The ice statistics at τ 2–3 rest on 15–101 bins per table. Options for Joe:
- the n-tuple (multiple-detector) local estimate (§C.4.6);
- a larger cap (≈ 10× for ice at a = 50 µm);
- accept 60 m blocks as the ice reference resolution (a change to rule 1 or to the evaluation grid).

### 2026-11-21 — TAMUice2016 Monte Carlo runs invalid in the first pass (NaN inverse CDF); fixed and re-run
**FOLDED 2026-12-02**
Type: fact
Refs: D33  Source: commit 2d6a26b; `src/lidar_ms/mc/tables.py`, `scripts/lidar_ms_cases.py`
Finding: When TAMU's native angle nodes were merged with the refined lobe grid, near-duplicate nodes (spacing ≈ 1e-18 rad) produced zero-width intervals and a NaN inverse CDF of P11. Every packet then died at its first collision, so `mc` showed no multiple scattering and `pvc` appeared up to +335 % high. The rule-1 checks passed because order 1 alone is self-consistent. Fix:
- grids are merged within 1e-9 rad;
- zero-width intervals integrate to 0;
- a non-finite inverse CDF raises `ValueError`;
- two tests added.

The 18 TAMU cases were re-run; the other 63 were unaffected.
Impact: §C.2.7 could add an acceptance check that the mean number of collisions per packet exceeds one in cloud, or that a ladder of orders is populated, so that a degenerate table cannot pass rule 1.

### 2026-11-21 — lidar_ms M13: all four gates pass; Gate3 needs `wide_coarsen` ≥ 2 and is superlinear in bin count
**FOLDED 2026-12-02**
Type: fact
Refs: D28, O45  Source: `scripts/lidar_ms_benchmark.py` → `docs/reports/lidar_ms_benchmark.{md,json}` (M5 Pro, 18 cores, NumPy 2.5.4, SciPy 1.18.1)
Finding: Gate1 0.045 s (limit 0.5 s); Gate2 1.19 s (limit 5 s); Gate3 1.47, 0.44 and 0.17 s at `wide_coarsen` 1, 2 and 4 (limit 0.5 s, met at ≥ 2); Gate4 8.1 s for 1e7 polarized packets on 18 cores (limit 2 h). On an 845-bin HALO-length profile, Gate1's case takes 0.18 s, but Gate3's takes 29, 7.1 and 1.9 s at 1, 2 and 4.
Impact: D28 holds: no compiled code is needed for `pvc`. The Gate3 verdict is provisional until M12b judges `wide_coarsen` accuracy. If `tdts` is switched on at HALO (handoff decision 2.1), it should run over the cloudy segment only; a full-profile `tdts` Jacobian exceeds 0.5 s.

### 2026-12-04 — M12c T12: TAMUice2016 reader verified independently; no bug; M12a TAMU numbers stand
Type: fact
Refs: G20, O43, O26, D18  Source: `scripts/lidar_ms_m12c_t12.py` → `docs/reports/lidar_ms_m12c_t12.{md,json}`; `tests/test_tamuice2016.py::test_rows_aligned_with_isca`
Finding: For 8_columns, single_column and plate (Rough050, 0.53 µm) a raw text reader sharing no code with `tamuice2016.py` returns blocks identical to the reader's, in all six elements and all isca columns, and the cache equals a fresh read. Rows are aligned: isca g equals ⟨cos θ⟩ of the same P11 row to ≤ 2.1e-4 (D ≤ 100 µm), and a one-row shift is 50–120× worse. Forward peaks agree with Fraunhofer diffraction of the projected area: HWHM/HWHM_Airy is 0.944–0.950 (8_columns), 0.79–0.94 (single_column, narrowing with aspect ratio) and 0.85–0.98 (plate); P11(0)/P11_diff(0) is 1.01–1.20 for D = 10–440 µm. No unit or factor errors. The bulk tables recomputed independently agree with `tamu_bulk` up to one renormalization factor of 1.0005–1.003 per table (quadrature of the normalization integral; the campaign's form matches how `mc` reads the table). The PSD end-node weight rule moves λ by ≈ 1 % and E(≤Θ) by ≤ 0.001. E(≤Θ) = 0.35–0.376, E(Θ–2Θ) = 0.06–0.08 and E(2Θ–0.1 rad) = 0.076–0.127 reproduce the M12a statement. All 18 rebuilt TAMU cases hash to the cached run keys. Legacy-notebook selection and de-normalization give identical numbers; the code differences are tabulated for review in the report.
Impact: The gate for session B is open: T6, T10b and T11 may use TAMU tables, and the 18 TAMU cases of M12a need no re-run. For T10a and `[O43]`: TAMU forward peaks are 5–21 % narrower than the area-equivalent disk that defines Θ = λ/(πa) in `pvc`.

### 2026-12-04 — TAMUice2016: the backscatter identity P44 = P11 − 2P22 fails by up to 0.16 P11 for D ≤ 100 µm
Type: fact
Refs: G20, O26  Source: `P22.dat`, `P44.dat`, 8_columns/single_column/plate Rough050, 0.53 µm, θ = 180°
Finding: At 180°, P33 = −P22 holds exactly for every size, but |P44 + 2P22 − P11|/P11 reaches 0.14, 0.09 and 0.16 (8_columns, single_column, plate) for D ≤ 100 µm, and is ≤ 6e-7 for D > 100 µm. For randomly oriented particles with a plane of symmetry, both identities hold.
Impact: None for linear-polarization lidar (`lidar_ms` uses P11, P12, P22, P33, P34; P44 only carries V). It is a caveat for any circular-polarization use of the small-size TAMU matrices.

### 2026-12-04 — M12c step 2(a): C2 is the default closure; no frozen value moved
Type: fact
Refs: D26  Source: `src/lidar_ms/schema.py` (`SolverConfig.closure = "near_backscatter"`), `src/lidar_ms/polarization.py`, `tests/lidar_ms/test_polarization.py`
Finding: The default closure is now C2. C1 stays available (`closure="hu"`) and is computed as a diagnostic by `diagnose_closures`. `"auto"` stays available but no default uses it. Two interpretation choices were needed:
- Where no present particulate class has a near-backscatter table, C2 has nothing to apply, so the profile's `closure_used` is `"none"`. Previously C2 fell back silently.
- C1's flag bits (0, 1, 3) are now set only when C1 is the active closure or `diagnose_closures=True`.
K2 (frozen C1 values) and K3 (`"auto"`) now name their closure explicitly. Their frozen values are unchanged. A new test checks the default. No other test or reference file depended on the old default: the `pvc`/`tdts` regressions and J1–J3 run with the default and pass unchanged.
Impact: Every δ row computed with default settings now uses C2. The M12a δ comparisons already reported both closures, so no number changes.

### 2026-12-04 — M12c step 2(b): flag bit 2 is LOBE_SCALE_PATH; its minimum optical depth has no default
Type: OPEN-candidate
Refs: O41, O43  Source: `src/lidar_ms/constants.py`, `src/lidar_ms/forward.py::lobe_path_flags`, `SolverConfig.lobe_path_tau_min`; K6 in `tests/lidar_ms/test_polarization.py`
Finding: Bit 2 (formerly C1_NEGATIVE) is raised in a bin when, on the path from the top to that bin (the bin included), at least two lobe-forming classes each have a cumulative one-way optical depth above `lobe_path_tau_min`, and the largest-to-smallest ratio of their Θ exceeds 3. Two interpretation choices:
- A class's Θ on the path is its extinction-weighted RMS, the second-moment rule of (C.1).
- The ratio 3 reuses `LOBE_MIXTURE_RATIO` (bit 4).
`lobe_path_tau_min` defaults to `None`, which leaves the bit off: per the brief, its value is Joe's decision (§C.4.6). Tests use 0.1 as a test value only. K6 is rewritten with a liquid-over-ice path case, plus a test showing the bit is never raised while the value is `None`.
Impact: Bit 2 is not raised in any run until `[O43]` sets the minimum. The values M12a saw (liquid over ice, ice under liquid) suggest it would mark the layered rows. **Decision not taken:** the minimum optical depth.

### 2026-12-04 — M12c step 2(c): McConfig.epsilon_ddis default 0.25; one test pinned
Type: fact
Refs: D33  Source: `src/lidar_ms/schema.py`; `tests/lidar_ms/test_mc_scalar.py::test_mc_returns_and_reproducibility`
Finding: The default DDIS probability is now 0.25 (was 0.1). The `McConfig` docstring now states that its defaults are not reference-grade: the campaign sets n_photons, the ε pair and seeds itself. Grep and full runs of the slow suite found one test that depended on the default: `test_mc_returns_and_reproducibility` compared a helper run (ε = 0.1) with a library-default run. It now passes ε = 0.1 explicitly. No frozen file, reference value or campaign number used the default; the campaign always passed ε explicitly (0.25/0.5).
Impact: None on reported numbers.

### 2026-12-04 — M12c step 2(d): orders ≥ 2 populated in every acceptance unit of all 81 cached M12a cases
Type: fact
Refs: D33  Source: `scripts/lidar_ms_mcrun.py::rule1_units` (`orders2`), `scripts/lidar_ms_m12c_units.py` → `docs/reports/lidar_ms_m12c_units.csv`; `tests/lidar_ms/test_mc_acceptance.py`
Finding: Rule 1 now also requires the class's tally of orders ≥ 2 to be non-zero in every unit in cloud. This is the degenerate-table check proposed after the TAMU grid bug of M12a. A test with zeroed order ≥ 2 tallies fails it. Applied to all 81 cached reference runs, the check fails in no unit.
Impact: The post-fix M12a reference runs carry multiple scattering throughout. The check is cheap and stays on in session B.

### 2026-12-04 — M12c step 2(e): 60 m ice blocks; M12a block SEs were per-batch, not quadrature; 67 of 81 cases fully converge under the new rule
Type: fact
Refs: D33, O21  Source: `scripts/lidar_ms_mcrun.py` (`acceptance_units`, `unit_stats`, `evaluate`, `run_case`), `scripts/lidar_ms_m12c_units.py` → `docs/reports/lidar_ms_m12c_units.csv`; `tests/lidar_ms/test_mc_acceptance.py`
Finding: The campaign runner now judges rule 1 and the packet stop rule on units:
- ice classes: 60 m blocks (four 15 m bins) aligned to each layer top within τ ≤ 3;
- liquid and other non-ice classes: 15 m bins;
- unit SE: from per-batch unit totals.
Three interpretation choices:
- A remainder of fewer than four bins joins the last full block of its layer; a layer shorter than four bins is one unit.
- Each unit is judged on its own class's tally (the backscatter-class split where present), not on the bin total.
- The unit spike is max(spike_k · total_k)/unit value.

The M12a "blocks" of the S_MS table were also per-batch block totals (so not quadrature). They were taken over consecutive evaluated bins from the first cloud top, not from each layer top, and judged β only.

On the cached runs: all 48 liquid cases and lay_two_liquid converge as before. Ice converges fully in 13 of 24 single-layer cases, against 4 of 24 on bins. Converged bins rise, e.g. ice_8_columns_a1_r20 from 142/198 to 190/198 and ice_plate_a1_r50 from 97/198 to 116/198. The layered ice cases converge fully: lay_liq_over_ice goes from 85/136 to 136/136. mix_10to1 and mix_1to10 lose one 15 m bin each (one minor-class unit, failing on SE and on spike respectively), because units are now judged per class. ice_synthetic_a1_r50 fails the τ ≤ 3 sum check (rule 3); it is examined in step 6.
Impact: The ice and layered rows of S_MS can be built from more bins (step 6). The remaining ice failures are mostly rule 1(a) at α = 1 km⁻¹ and a ≥ 50 µm; the M12a packet cap stopped those runs, which is what the session-B budget must cover if they are re-run.

### 2026-12-04 — M12c step 2(f), T13: `mc` tally of paths touched by a wide-lobe class
Type: fact
Refs: O43  Source: `McConfig.wide_classes`, `src/lidar_ms/mc/transport.py` (`launch`, `wide_mixture`, `redirect`), `mc/estimator.py::local_estimate`, `mc/driver.py`; `tests/lidar_ms/test_mc_touched.py`; `scripts/lidar_ms_mcrun.py::wide_tally`
Finding: `McConfig.wide_classes` (default `()`, off) names the class indices treated as wide-lobe. The packet carries St, the part of its Stokes vector (scalar mode: the intensity share) on paths scattered at least once by such a class. At each collision, St ← [P_mix L St + P_wide L (S − St)]/p_mix, with P_wide the wide classes' share of the mixture at the realised angle. It is then normalized by S_I like S. The local estimate books the contribution made with St as `touched` (N, J, 3, 2), by collision class, order and polarization; `beta − touched` is the narrow-only part. No random numbers are drawn. With the tally on, every other tally (beta, batches, events, backscatter, peak, total) is bit-identical in scalar and polarized mode (tested). Further tests:
- order 1 is never touched;
- touched lies within [0, total];
- with every class wide, touched equals beta for orders ≥ 2 in every batch;
- an empty wide class touches nothing.
Interpretation choice: "touched" refers to collisions before the backscattering one. The class of the backscattering collision is the index j, so the T13 table can be formed either way. The campaign runner reads the indices from `case["meta"]["wide_classes"]` and caches `touched_batches`.
Impact: Session B can run T6 and T11 with the tally on. Which classes count as wide in each case is set when the cases are built (session B).

### 2026-12-04 — M12c T8: Dep10-paper does not overshoot where native is ≥ 0 (passed)
Type: fact
Refs: O42  Source: `scripts/lidar_ms_m12c_dep10.py` → `docs/reports/lidar_ms_m12c_dep10.json`, `_dep10_t8.csv`
Finding: Over 5002 converged bins at τ ≤ 3 (amended rule 1, 81 cached cases; signed bias of total β against `mc`), native is ≥ 0 in 612 bins. In those bins the paper form never overshoots, by the rule fixed before the run: paper < −native − 2 SE in 0 bins, and in no case does its mean fall below minus the native mean. Mean signed bias is +0.93 % native and +0.93 % paper. Only 1 bin moves away by more than 2 SE. The paper form acts where native is < 0 (mean −7.68 → −7.26 %), so mean |bias| drops from 6.85 to 6.49 %.
Impact: Half of the Dep10 gate is met. T8 says little about overshoot, because in bins where native ≥ 0 the two forms barely differ.

### 2026-12-04 — M12c T9: Dep10 Δr convergence fails the gate in 2 of 53 judged cases; Dep10 stays as coded
Type: OPEN-candidate
Refs: O42, D24  Source: `scripts/lidar_ms_m12c_dep10.py` → `docs/reports/lidar_ms_m12c_dep10.json`, `_dep10_t9.csv`
Finding: `pvc` was run at Δr = 15, 7.5, 3.75 and 1.875 m (sub-bins share the bin's optics; averaged back to 15 m). The rule was fixed before the run:
- (i) the coded−paper gap at 1.875 m is ≤ ¼ of that at 15 m;
- (ii) the paper form's mean |error| at 15 m, measured against the Richardson limit, is smaller.
In 28 of 81 cases the two forms are identical (no clip). 51 of the other 53 pass: typically the gap shrinks at first order (0.33 → 0.045 %), the forms reach a common limit to ≤ 0.08 % (≤ 0.33 % in mixtures), and the paper form's 15 m error is 5–100× smaller. Two cases fail:
- **liq_a30_r12_R3km** fails (i), in its last bin (τ 2.93). The coded form converges late: gap 6.0, 5.0, 3.6 and 2.2 % from 15 to 1.875 m, then 1.20, 0.64 and 0.33 % at 0.94, 0.47 and 0.23 m, i.e. to the paper form's limit. The paper form is within 0.26 % at 15 m. This failure therefore points towards the paper form.
- **lay_two_liquid** fails (ii), in the bin at the top of the second liquid layer. At 15 m the paper form is 0.38 % from the converged value and the coded form 0.13 %. Over the case's 7 bins the mean |error| is 0.22 % against 0.18 %. Both converge (gap 0.50 → 0.009 %).
Per the brief, Dep10 is not switched and no regression is re-frozen.
Impact: `[O42]` (Dep10 part) stays open. **Decision not taken:** whether a 0.25-point loss at one layer-top bin outweighs gains of up to 5–7 points elsewhere, i.e. whether rule (ii) should be judged per case or pooled. See also the R4 entry below.

### 2026-12-04 — M12c: R4 would fail under Dep10-paper (11.38 % against 10 %); not re-toleranced, not switched
Type: fact
Refs: O42  Source: `tests/lidar_ms/test_pvc.py::test_r4_native_vs_h06` evaluated with `pvc.variants(dep10="paper")`
Finding: Against the Hogan (2006) references, the paper form leaves halo_liquid_30_iso unchanged (4.27 % at τ ≤ 1, 2.21 % at 1 < τ ≤ 3). For halo_liquid_10_iso it raises the 1 < τ ≤ 3 maximum from 8.55 % (coded) to 11.38 %, above R4's 10 %. H06 is itself the reference algorithm of the coded bookkeeping, so agreement with it does not judge consistency. Since T9 failed, nothing switched and R4 still passes.
Impact: If Joe adopts the paper form, R4 fails for halo_liquid_10_iso and must be reported, not re-toleranced (§C.4.0). **Decision not taken:** R4.

### 2026-12-04 — M12c T2: `tdts` and Dep10 are additive
Type: fact
Refs: O42, O45  Source: `scripts/lidar_ms_m12c_dep10.py --t2` → `docs/reports/lidar_ms_m12c_dep10.json` (`t2`), `_dep10_t2.csv`
Finding: In the 67 cases where `tdts` runs (ωg ≥ ½: liquid, TAMU ice, one layered case; 3371 converged bins at τ ≤ 3), the `tdts` increment of total β is the same under coded and paper Dep10 to 4e-14. Mean signed bias / mean |bias| of total β against `mc`, all bins:

| Form | `pvc` | `pvc+tdts` |
|---|---|---|
| coded | −7.58 / 7.89 % | −6.56 / 7.33 % |
| paper | −7.13 / 7.44 % | −6.12 / 6.90 % |

Liquid alone: `pvc` coded −7.51 / 7.73 %; paper with `tdts` −4.32 / 5.45 %.
Impact: Handoff decisions 2.1 (`tdts` at HALO) and 2.4 (Dep10) can be taken independently. **Decision not taken:** `tdts` at HALO.

### 2026-12-04 — M12c T1: `pvc` against the `mc` one-event class, and `tdts` β_w against the `mc` wide-angle class, by range (liquid set)
Type: fact
Refs: O45  Source: `scripts/lidar_ms_m12c_analyses.py` (t1) → `docs/reports/lidar_ms_m12c_analyses.json` (`t1`), `lidar_ms_m12c_t1_t3.csv`
Finding: 48 liquid cases, 840 converged bins at τ ≤ 3 (amended rule 1). `pvc` (C2, Dep10 as coded) against the one-event class (exactly one large-angle event, > 0.1 rad: the light `pvc` models), median at τ 0–0.5 / 2–3:

| Range | `pvc` / one-event − 1 | `tdts` β_w / `mc` wide-angle class (≥ 2 events) | Wide-angle share of total |
|---|---|---|---|
| 3 km | +0.5 % / −16.1 % | 0.49 / 0.46 | 0.6 % / 1.4 % |
| 6 km | +1.0 % / −11.4 % | 0.27 / 0.53 | 1.1 % / 3.0 % |
| 9 km | +1.1 % / −5.8 % | 0.21 / 0.53 | 1.5 % / 4.4 % |
| 12 km | +1.1 % / −4.7 % | 0.20 / 0.49 | 2.0 % / 5.9 % |

The `pvc` deficit grows with depth and shrinks with range, by 5.6 points per e-fold of αRρ_fov. That is the regime where Dep10 acts (T9: liq_*_R3km). `tdts` reproduces about half of the `mc` wide-angle class at depth at every range. The log-log slope of the ratio against αRρ_fov is −0.03, so the footprint dependence is about right. Near cloud top, at long range, `tdts` gives 0.2–0.3 of `mc`. The 90th percentile of the wide-angle share reaches 23 % (12 km, τ 2–3).
Impact: For handoff decision 2.1 (`tdts` at HALO): its footprint scaling is consistent with `mc`, but its level is about half of the `mc` wide-angle class. **Decision not taken:** `tdts` at HALO.

### 2026-12-04 — M12c T3: δ of the `mc` wide-angle class is 0.39 at HALO; `tdts` with δ_w = 1 raises the δ bias
Type: fact
Refs: O45, D34  Source: `scripts/lidar_ms_m12c_analyses.py` (t3) → `lidar_ms_m12c_analyses.json` (`t3`), `lidar_ms_m12c_t1_t3.csv`
Finding: In the liquid set (840 bins), the linear depolarization ratio of the `mc` wide-angle class (≥ 2 large-angle events at 0.1 rad) has a median of 0.39 (10–90 %: 0.35–0.46), the same in every τ cell. The total `mc` δ rises from 0.033 (τ 0–0.5) to 0.155 (τ 2–3). Against `mc`, the δ bias of `pvc` (C2) is +0.006, +0.024, +0.041 and +0.055 in the four τ cells (mean +0.035). With `pvc+tdts` at the default δ_w = 1.0 (H2) it is +0.009, +0.029, +0.049 and +0.071 (mean +0.044).
Impact: H2 at HALO: δ_w = 1 makes the δ rows worse. A δ_w near 0.39 would be a value chosen from `mc`, i.e. tuning `[D34]`. **Decision not taken:** δ_w. The C2 overestimate of δ in liquid (up to +0.055 at τ 2–3) belongs in the δ rows of S_MS.

### 2026-12-04 — M12c T4: windowed `tdts` is exact only with a one-bin margin above cloud top and no extinction above the window
Type: conflict-with-PK
Refs: O45  Source: `scripts/lidar_ms_m12c_analyses.py` (t4) → `lidar_ms_m12c_analyses.json` (`t4`), `lidar_ms_m12c_t4.csv`; appendix C §C.2.5 "HALO use" (ii)
Finding: §C.2.5 (ii) says that running `tdts` on a window from the first cloud top to the last row is exact for those rows. As coded it is not. The window was compared with the full profile on 49 liquid and layered cases and the M13 845-bin benchmark profile:
- **One-bin margin, no extinction above the window:** identical to ≤ 4e-14.
- **Window starting at the first cloudy bin:** differs by up to 1.1 % (lay_two_liquid), even with no extinction above. The first bin's boundary differs.
- **With the clear-air (molecular) column above:** the windowed β_w is high by exp(2τ_above) at cloud top (+10 % for the benchmark's one-way τ_above = 0.048). The excess decays with depth (to +6 %), so no single transmission factor corrects it (residual ≤ 5 %). The same factor applies to every row of `pvc`.
Jacobian (`jvp`, 300 tangents, `pvc+tdts`, all bins cloudy) on windows of 20, 40, 100 and 250 bins: 0.021, 0.067, 0.37 and 2.4 s at `wide_coarsen` 1; 0.009, 0.026, 0.12 and 0.61 s at 2. Gate3 (0.5 s) is met up to about 100 bins at 1 and about 200 at 2.
Impact: If `tdts` is ever used at HALO with a window, the window must start at least one bin above the first cloudy bin. The column above the window must then either be carried (for example by a transmission and source treatment that is exact for it) or its error accepted: ≈ 2τ_above of β_w at cloud top, i.e. ≈ 2τ_above × wide share (≲ 0.5 %) of total β. The §C.2.5 (ii) statement needs amending. No code was changed: `tdts` is not adopted at HALO.

### 2026-12-04 — M12c T7: in ice, C2 δ is within 0.004 of single-scatter δ_j; the `mc` split decides the comparison
Type: fact
Refs: D26, O33  Source: `scripts/lidar_ms_m12c_analyses.py` (t7) → `lidar_ms_m12c_analyses.json` (`t7`), `lidar_ms_m12c_t7.csv`
Finding: 4146 converged ice bins (32 cases). Single-layer ice (synthetic and TAMU, last-collision split only): `mc` δ of the ice class is below single-scatter δ_j by +0.025 on average (max 0.117), and below C2 by +0.024. C2 is closer in 67 % of bins, but only by 0.001 on average. In the layered and mixed sets, `mc` has the backscatter-class split, and both δ_j and C2 are within 0.0005 (layered) and 0.003 (mixed) of `mc`. The large single-layer offset is therefore the last-collision split, which books air-backscattered light later forward-scattered by ice as ice; it is not ice depolarization.
Impact: In ice, C2 adds at most 0.004 in δ over single-scatter δ_j. M12a's ice δ comparisons that used the last-collision split overstate the closure error. T11 (session B, `backscatter_class` on) gives the clean single-layer comparison.

### 2026-12-04 — M12c T10a: TAMU forward energy is diffraction of the projected areas; Asm4's Gaussian lobe misplaces it, with or without size dispersion
Type: fact
Refs: O43, G20  Source: `scripts/lidar_ms_m12c_analyses.py` (t10a) → `lidar_ms_m12c_analyses.json` (`t10a`), `lidar_ms_m12c_t10a.csv`
Finding: E(≤x), the share of scattered energy within x of forward, for Θ = λ/(πa), 2Θ and 0.1 rad. Three habits × a = 20, 50 µm, exponential PSD in D_max:
- **TAMU:** 0.354–0.377, 0.430–0.440, 0.515–0.561.
- **Fraunhofer diffraction of the TAMU projected areas** (Airy per size, half the energy): 0.369–0.381, 0.436–0.442, 0.490–0.496.
- **Asm4, monodisperse** (Gaussian lobe of 1/e half-width Θ, half the energy): 0.316, 0.491, 0.501.
- **Asm4, polydisperse** (one lobe per size, Θ_D = λ/(πa_D), same weights): 0.408–0.421, 0.479–0.482, 0.501.
Diffraction matches TAMU within 0.016 up to 2Θ. Beyond 2Θ, geometric optics adds 0.02–0.065 (most for plates). Size dispersion raises E(≤Θ) of the Gaussian lobe past TAMU's, but leaves E(≤2Θ) near the monodisperse value (0.48 against TAMU 0.44). The energy-weighted RMS of Θ_D is within 2 % of Θ.
Impact: The difference between synthetic and TAMU ice is mainly lobe shape (Airy core and wings against a Gaussian), not size dispersion. Prediction for T10b: the polydisperse fixture's `mc`−`pvc` deficit will lie near the synthetic one, i.e. crystal optics. For `[O43]`: a lobe-width or energy change taken from these numbers would be a descriptor change (Asm4), which is Joe's decision.

### 2026-12-04 — M12c T15: at HALO geometry, `mc`'s accumulated A_s lies 0.02–0.08 below Hu's relation at the same δ_acc
Type: fact
Refs: O48, D26  Source: `scripts/lidar_ms_m12c_analyses.py` (t15) → `lidar_ms_m12c_analyses.json` (`t15`), `lidar_ms_m12c_t15.csv`
Finding: 48 liquid cases, accumulated from cloud top (liquid class, last-collision split), 840 converged bins. Medians by τ cell 0–0.5 / 0.5–1 / 1–2 / 2–3:
- `mc`: A_s = 0.90 / 0.82 / 0.75 / 0.71 and δ_acc = 0.020 / 0.038 / 0.051 / 0.060 (max 0.142).
- A_s,mc − A_s,Hu(δ_acc,mc) = −0.017 / −0.040 / −0.059 / −0.064 (Hu et al. 2006 Eq. 3); the closed form gives the same to 0.001.
- At τ 2–3 the deviation shrinks with range: −0.076 (3 km), −0.072, −0.065, −0.060 (12 km).
- The accumulated output of `pvc` is high in both quantities. δ_acc exceeds `mc` by +0.017 at τ 2–3 for C1 and C2 alike, and A_s by +0.018 (+0.025 at 3 km, +0.009 at 12 km).
Impact: The LaRC heritage relation does not hold at HALO geometry: at a given δ_acc it overstates the single-scatter fraction by up to ≈ 9 % (relative) at τ 2–3. The trend with range is towards Hu's footprint (`[O48]`). Any NURTURE use of the accumulated relation, for example a layer lidar ratio, carries this bias. It is a fact for `[O48]` and S_MS, not a parameter to fit `[D34]`.

### 2026-12-04 — M12c T5: on 02-17 opaque liquid tops lie 8–11 km below HALO, the signal is lost ≈ 105 m in (τ ≈ 3), and αRρ_fov ≈ 0.07–0.25
Type: fact
Refs: G23, G17, G25, O45  Source: `scripts/lidar_ms_m12c_t5.py` → `docs/reports/lidar_ms_m12c_t5.{json,csv}`; C&S `CloudMask/Type`, `WaterExtinction532`, `altSurface`; Aerosol/WV `532_total_attn_bsc`, `gps_alt`
Finding: Definitions (stated in the script):
- 10 s cloud pixels: ≥ 50 % of the twenty 0.5 s mask sub-profiles in [t − 5 s, t + 5 s).
- Liquid top: the highest ≥ 3-bin Type-0 run, > 2.5 km below the aircraft.
- Signal loss: the first NaN of 10 s β′ below the liquid top.
- Opaque: the signal is lost within 2 bins of the run's base.
- α: `WaterExtinction532`; ρ_fov = 0.5 mrad.
- `altSurface` is NaN in 59 % of liquid profiles (the beam did not reach the surface). A first version filtered on it and so dropped most opaque cases; it is now applied only where the surface was detected.

10 s results, whole flight (1190 profiles with a liquid top, 29 % with cloud above):

| | Opaque (61 %) | Not opaque (39 %) |
|---|---|---|
| Range to liquid top, median (10–90 %) | 9.85 km (8.2–11.1) | 8.8 km (7.6–11.0) |
| Liquid top to signal loss, median (10–90 %) | 105 m (75–165) | 600 m (195–2890) |
| α, median (10–90 %) | 29 km⁻¹ (16–47) | 16 km⁻¹ (10–42) |
| αRρ_fov, median (10–90 %) | 0.14 (0.07–0.25) | 0.074 (0.045–0.18) |

The `tdts` window, first cloud top to signal loss plus one margin bin, has a median of 10 bins for opaque cases (90 %: 175, 99 %: 335) and 90 bins otherwise. The 15:30–16:00 segment is ice over liquid: R 7.5–10 km, 31 % opaque, windows with a median of 135 bins (90 %: 212). From the mask alone at 0.5 s, 24,168 profiles have a liquid top; the depth to the first NaN of `Type` has a median of 150 m. The undocumented class 5 ("NLM", `[G17]`) starts a median 120 m below the liquid top in 34 % of profiles. It is reported, not interpreted.
Impact: The M12a liquid set (R 3–12 km, α 5–60 km⁻¹) brackets NURTURE. The relevant cells are R ≈ 8–11 km and α ≈ 15–45 km⁻¹ at τ ≤ 3, i.e. the 9 and 12 km rows of T1 and T15. A `tdts` window would be short (≈ 10 bins) for single-layer liquid, but 135–335 bins under ice. That needs `wide_coarsen` ≥ 2 to meet Gate3 (T4), and the column above the window has to be handled (T4).

### 2026-12-04 — M12c step 6: S_MS sizing for β̂ regenerated on 60 m ice blocks with case counts; provisional M restated
Type: fact
Refs: O35, O43, D33, D34  Source: `scripts/lidar_ms_m12c_sms.py` → `docs/reports/lidar_ms_m12c_sms.{md,json,csv}`
Finding: Bias of `pvc` native against `mc`, by class (Dep10 as coded; T9 failed, so the liquid rows are unchanged), over converged acceptance units. A unit is a 60 m ice block aligned to its layer top or a 15 m liquid bin; its τ cell is the mean τ of its bins. Mean % (s.d.), with units / cases per cell:

| Regime | τ 0–0.5 | 0.5–1 | 1–2 | 2–3 |
|---|---|---|---|---|
| Liquid, single layer (15 m) | −1.1 (1.5) 144/48 | −2.3 (3.2) 132/36 | −7.5 (5.2) 276/48 | −13.5 (6.2) 288/48 |
| Ice, synthetic | −1.3 (0.9) 114/9 | −3.5 (1.7) 102/9 | −4.5 (2.8) 65/6 | −8.5 (4.5) 43/6 |
| Ice, TAMU 8_columns | −3.5 (3.0) 76/6 | −11.3 (6.0) 68/6 | −14.0 (10.0) 43/4 | −25.6 (15.6) 29/4 |
| Ice, TAMU single_column | −3.7 (2.9) 76/6 | −10.8 (5.6) 68/6 | −12.4 (9.6) 44/4 | −21.8 (15.5) 26/4 |
| Ice, TAMU plate | −7.7 (4.6) 76/6 | −18.4 (7.3) 67/6 | −19.0 (8.6) 40/4 | −29.5 (12.1) 15/3 |
| Ice under thin liquid | — | — | −16.2 (11.4) 16/1 | −41.3 (3.9) 16/1 |
| Liquid under ice | — | — | — | −20.1 (6.2) 2/1 |
| Liquid in mixed bins (15 m) | −4.2 (2.5) 9/3 | −7.3 (4.6) 12/3 | −9.7 (6.2) 18/3 | −17.3 (5.0) 19/3 |
| Ice in mixed bins | −3.6 (0.6) 3/3 | −3.2 (0.2) 3/3 | −2.3 (0.8) 3/3 | −7.8 (4.6) 6/3 |

Bin counts, and the ice-over-liquid, liquid-over-ice and two-liquid rows, are in the .md. The liquid row reproduces M12a exactly, which checks the machinery. On units, the ice rows keep their τ ≤ 1 values and deepen at τ 2–3 by 2–5 points (TAMU: −21.1, −17.1 and −24.4 % on 15 m bins become −25.6, −21.8 and −29.5 %). The 15 m subset had been biased towards the converging, less negative bins. Cells at τ > 1 hold only the α = 1 and 3 km⁻¹ cases: the α = 0.3 km⁻¹ cases end at τ ≈ 0.9.

Restated provisional M (§C.2.2):
- TAMU ice: −11 % (columns) and −18 % (plates) at τ 0.5–1, unchanged; −22 % to −30 % at τ 2–3, replacing "60 m blocks reach −23 %".
- Ice under thin liquid: −16 ± 11 % at τ 1–2 and −41 ± 4 % at τ 2–3, replacing a single −28 ± 15 %. Pooled over τ 1–3 this is still −29 ± 16 %, but its τ dependence is strong.
- First liquid bin under ice: −20 ± 6 %, replacing −24.5 %.
- Liquid in mixed bins: unchanged; ice in mixed bins: within −4 % to τ 2, −8 % at τ 2–3.
Also: ice_synthetic_a1_r50 fails the per-case τ ≤ 3 sum check (ε runs differ by 0.083 %, 3.5 SE). With 81 cases the family-wise limit is t* = 4.9, so this is consistent with chance and immaterial.
Impact: These are the M-term values for S4 (test configuration: case values are test values; TAMU rows rest on the verified reader, T12). The layered rows come from one case each, so their s.d. is within-case spread and does not cover case-to-case variation. T6 (session B) supplies the extension.

### 2026-12-04 — M12c session A: decisions not taken (§C.4.6), for Joe
Type: OPEN-candidate
Refs: O42, O43, O45, O48, D34, D28  Source: `docs/reports/lidar_ms_m12c_A.md` §7, `lidar_ms_m12c_A_handoff.md` §2
Finding: Session A left these to Joe; none is set in code.
1. The minimum optical depth of flag bit 2 (`lobe_path_tau_min`; no default, so the bit is off).
2. Dep10: T9 failed its per-case rule in 2 of 53 cases, so the coded form stays. Whether to judge the rule pooled is open.
3. R4 would be 11.38 % (limit 10 %) under the paper Dep10. It was not re-toleranced.
4. `tdts` at HALO.
5. δ_w (`mc` measures 0.39 for the wide-angle class, T3).
6. The `tdts` window design (margin bin, column above; T4 contradicts §C.2.5 (ii)).
7. Any lobe width or energy following T10a.
8. Which classes count as wide for the T13 tally in session B (proposal: liquid).

Not touched: a multi-population `pvc` or any departure beyond Dep1–Dep11, the n-tuple local estimate, the ice near-180° descriptor default, and new dependencies.
Impact: Session B can run without decisions 1–7. It needs decision 8, or the stated default.

### 2026-12-04 — M12c session B: the T13 wide class is liquid (Joe)
Type: fact
Refs: O43  Source: Joe in session, 2026-12-04; `docs/reports/lidar_ms_m12c_A_handoff.md` §2.5, `lidar_ms_m12c_B_prompt.md`
Finding: For the T13 tally in session B, `McConfig.wide_classes` holds the liquid class index. Its lobe is Θ ≈ 21 mrad at a = 8 µm, against 3.4–8.5 mrad for ice at 20–50 µm. Cases without liquid (T10b, T11) run with the tally off. This settles item 8 of the session-A decisions-not-taken entry.
Impact: T6 reports narrow-only against touched-by-liquid light for ice classes in layered and mixed cases.

### 2026-12-05 — M12c T6: with TAMU ice, `pvc` loses up to half of the ice signal under liquid of any τ ≥ 0.3; in mixed bins it misses the liquid-touched part
Type: fact
Refs: D26, D33, D34, O43  Source: `scripts/lidar_ms_m12c_b.py` (sets t6a, t6b), `scripts/lidar_ms_m12c_b_analyses.py t6`, `docs/reports/lidar_ms_m12c_b_t6.{md,csv}`, `_t6_touched.csv`, `_t6_bit2.csv`
Finding: Ten cases (test values [D32]) were run under the amended [D33] with the backscatter split and the T13 tally (liquid = wide class). They are the M12a layered and mixed cases with 8_columns ice (a = 50 µm), and liquid (8 µm, 10 km⁻¹) of τ 0.30, 1.05 and 1.95 directly over ice (1 km⁻¹) with synthetic and 8_columns ice. 345 of 366 units converged; three cases hit the cap. Biases are of the backscatter class, on units, mean (s.d.).
- **Ice in mixed bins (8_columns):** `pvc` −7 to −12 % at τ ≤ 2 and −12 to −18 % at τ 2–3 (synthetic M12a: −2 to −8 %). `pvc+tdts` −1 to −9 %. The T13 split puts the error in the liquid-touched light. `pvc` misses ice light that liquid never touched by only 0.3–3.5 points (6–8.5 at 1:10). It recovers 0.50–0.90 of the touched light whose last large-angle event is ice; `tdts` recovers 0.62–1.01. This confirms the §C.2.2 mechanism for TAMU ice.
- **Liquid in mixed bins (8_columns):** −1 to −17 % (`tdts` 0 to −14 %), as in M12a.
- **Ice under liquid:** −14 to −15 % at τ 0.5–1, −16 to −35 % at τ 1–2 and −19 to −47 % at τ 2–3, almost the same for synthetic and 8_columns ice. `tdts` does not help (within 1.5 points). Deep in the ice the touched share is ≤ 6 % for liquid τ 0.30 and 1.05, and 38–40 % for τ 1.95. Yet the touched part of the bias is −30 to −39 points. The deficit therefore lies in `pvc`, not in missing liquid-touched light. Direct check: `pvc`'s ice signal under liquid, divided by its liquid-free signal × ⟨e^(−2τ_liq)⟩, falls to 0.73 at ice τ 0.9, 0.59 at 2.0 and 0.51 at 3.4. The curve is nearly the same for liquid τ 0.30, 1.05 and 1.95, while `single` gives exactly 1. In `mc`, liquid above the ice only attenuates the light it never scatters. A plausible cause is `pvc`'s single scattered-light population: liquid's wide lobe sets its spatial variance, and the narrow ice light then leaves the field of view. That is not tested here.
- **Other layered cases:** liquid over ice is within ±1.2 % (`tdts` ≤ +1.8 %); ice over liquid is within ±1 % at τ ≤ 1 and −6.0 (4.4) % at τ 1–2; the first liquid units under ice are −24.8 (5.4) % (2 units).
- **Bit 2 at test values of `lobe_path_tau_min`** (report only, [O43]):
  - At 0.01–0.1 it flags every ice unit under liquid (bias −20 to −33 %) and every mixed-bin unit, and never a liquid-over-ice or ice-over-liquid unit (≤ ±3 %).
  - At 0.3 it misses all 76 ice units under liquid of τ 0.30 (−28.5 and −32.2 %).
  - At 1 it flags only the deepest units.
Impact: M rows for ice under liquid and in mixed bins (S4): one case per configuration, so the s.d. is within-case spread. The ice-under-liquid deficit does not depend on liquid τ ≥ 0.3, so it applies wherever the lidar sees ice through any liquid. Bit-2 threshold: Joe's decision. A multi-population `pvc` is a departure beyond Dep1–Dep11 and was not attempted (§C.4.6). The 14 recomputed M12a `lay_liq_over_ice` levels are bit-identical to the cache in every shared tally.

### 2026-12-05 — M12c T9 on the T6 cases: Dep10 Δr convergence passes in all 10 (report only)
Type: fact
Refs: Dep10, R4  Source: `scripts/lidar_ms_m12c_b_analyses.py t9x` (`lidar_ms_m12c_dep10.judge_t9`), `docs/reports/lidar_ms_m12c_b_t9x.csv`
Finding: T9 was run on the ten T6 cases (pvc only, converged bins, rule as in session A).
- The 15 m gap from the fine-grid limit is 1.0–8.1 % and shrinks to 0.14–1.33 % at 1.875 m (mix_1to10: 0).
- The paper form is closer in every case: mean error at 15 m is 0.04–0.20 % against 0.23–1.85 % coded.
- All 10 pass.
Session A's failures (2 of 53) were elsewhere.
Impact: None by itself: Dep10 stays as coded (session A: T9 failed; R4 would fail under the paper form). These cases add support for the paper form if Joe reopens it.

### 2026-12-05 — M12c T10b: a size-dispersed Gaussian-lobe fixture reproduces, and overshoots, the TAMU `pvc` deficit: the cause is dispersion, not crystal optics
Type: fact
Refs: Asm4, D26, D33, D34  Source: `scripts/lidar_ms_m12c_b.py` (set t10b, `poly_tables`), `scripts/lidar_ms_m12c_b_analyses.py t10b`, `docs/reports/lidar_ms_m12c_b_t10b.csv`, `lidar_ms_m12c_b_analyses.json` → t10b
Finding: The polydisperse Asm4 fixture of T10a was run in `mc` (backscatter split) at a = 20 and 50 µm × α = 0.3 and 1 km⁻¹ (test values); 191 of 198 units converged, and one case hit the cap.
- **The fixture:** one Gaussian lobe per TAMU 8_columns size node, Θ_D = λ/(π a_D), half the energy in the lobe, weights N(D) C_sca of the exponential PSD; energy fractions as in T10a.
- **Mean `pvc` bias of total β on units** (fixture / synthetic / TAMU 8_columns):

  | Case | τ 0.5–1 | τ 1–2 | τ 2–3 |
  |---|---|---|---|
  | a = 20 µm, α = 1 km⁻¹ | −10.0 / −3.5 / −7.7 % | −26.4 / −6.6 / −22.0 % | −42.7 / −12.2 / −37.1 % |
  | a = 20 µm, α = 0.3 km⁻¹ | −15.0 / −3.1 / −13.0 % | — | — |
  | a = 50 µm, α = 1 km⁻¹ | — | −12.2 / −3.9 / −5.4 % | −24.2 / −5.3 / −13.0 % |

- **The rule, fixed before the numbers:** x = (fixture − synthetic)/(TAMU − synthetic), per τ cell where |TAMU − synthetic| > 0.5 points, weighted by units; x < 0.5 means crystal optics.
- **Result:** the weighted mean x is 1.79 over 10 cells (median 1.31). The a = 20 µm cells give 1.0–1.5. At a = 50 µm the denominators are small (1.3–7.7 points), so x scatters from −0.8 to 5.6.
- **Verdict:** near TAMU, i.e. dispersion. A spread of lobe widths alone, with Gaussian lobes and the synthetic δ, produces the TAMU-sized `pvc` deficit. The fixture overshoots TAMU (x > 1), as T10a's energy placement suggests: Gaussian lobes put more energy at angles where `pvc`'s single lobe width fails. So the two hypotheses of the rule are not exhaustive. Dispersion is sufficient; how much crystal optics offsets it is not measured.
Impact: The TAMU ice M rows (S4) come from `pvc`'s one lobe width per class, so they should transfer to other habits and PSDs according to the PSD's spread of lobe widths rather than its mean size. Any change to the lobe description inside F(x) (e.g. a multi-width `pvc`) is beyond Dep1–Dep11 and [D34]; Joe's decision (§C.4.6). Not attempted.

### 2026-12-05 — M12c: the 18 TAMU cases on the backscatter split; the plate/column difference of the provisional M was a split artefact
Type: fact
Refs: D26, D33, O35  Source: `scripts/lidar_ms_m12c_b.py` (sets t11, tamu12), `docs/reports/lidar_ms_m12c_sms_b.md`, `lidar_ms_m12c_b_t11.csv`
Finding: All 18 TAMU single-layer ice cases of M12a were re-run with `backscatter_class` on (Joe, 2026-12-04). The runs used the same seeds and level cache. The M12a levels lacked the backscatter tally, so they were recomputed into separate `_xbk` files. All 258 recomputed levels (session B in total) are bit-identical to the cache in every shared tally, and 631 of 690 units converged.
- **`pvc` bias of the ice class on units, τ 0–0.5 / 0.5–1 / 1–2 / 2–3:**

  | Habit | Backscatter split (session B) | Last-collision split (session A, step 6) |
  |---|---|---|
  | 8_columns | −1.8 / −7.9 / −11.7 / −23.1 % | −3.5 / −11.3 / −14.0 / −25.6 % |
  | single_column | −1.5 / −6.3 / −9.3 / −18.9 % | −3.7 / −10.8 / −12.4 / −21.8 % |
  | plate | −2.1 / −7.8 / −11.9 / −24.3 % | −7.7 / −18.4 / −19.0 / −29.5 % |
  | all 18 pooled | −1.8 (2.3) / −7.3 (4.9) / −11.0 (9.6) / −21.8 (14.7) % | — |

- The last-collision split books air light that ice later forward-scatters as ice; `pvc` books it as molecular. That inflated the ice-class bias, most of all for plates.
- Rule 1 at the cap: 8 of 18 cases end at the cap with some units unconverged.
Impact: The provisional M for TAMU ice (§C.2.2, restated in session A step 6 as −11 % columns, −18 % plates at τ 0.5–1, −22 to −30 % at τ 2–3) should be replaced by the backscatter-split values: about −7 % at τ 0.5–1 for all three habits and −19 to −24 % at τ 2–3. The pooled s.d. at τ 1–3 (10–15 points) is mostly size and α spread (a = 50 µm: −0.1 to −6.4 %; a = 20 µm: −17.5 to −32.7 %, by habit and τ cell). M for S4 should be sized per a, not pooled. T10b was re-evaluated against these summaries: x = 1.78 (was 1.79), verdict unchanged.

### 2026-12-05 — M12c T11: HSRL β_p is nearly free of multiple scattering in TAMU ice; particulate and molecular enhancements agree within 3 %
Type: fact
Refs: O33, D22, D26  Source: `scripts/lidar_ms_m12c_b_analyses.py t11` → `lidar_ms_m12c_b_analyses.json` (`t11`), `lidar_ms_m12c_b_t11.csv`
Finding: The comparison used all 18 TAMU cases (T11's six plus the twelve re-runs), on the backscatter split and on converged 60 m ice units (631). The enhancement over single scattering is η = `mc` / single-scatter attenuated backscatter, taken per class.
- **The enhancements themselves:** η_p and η_m are 1.2–1.3 at τ 0–0.5, 1.6–1.8 at 0.5–1, 2.8–3.7 at 1–2 and 4.6–7.6 at 2–3. They are larger at a = 50 µm than at 20 µm.
- **The ratio:** η_p/η_m − 1 is the bias of a β_p retrieved by the HSRL ratio with single-scatter F(x). It is −0.1 to −1.2 % at τ ≤ 1 and −1.3 to −2.9 % at τ 1–3, with every habit and size within ±0.4 points of each other.
- **`pvc`'s ratio against `mc`'s:** −0.4 to −1.0 % at τ ≤ 1 and −1.4 to −2.9 % at τ 1–3. Its per-class biases are much larger (ice −0.1 to −33 %, molecular +2.7 to −31 %) but largely cancel.
Impact: For β_p rows (HSRL ratio), the multiple-scattering part of M is ≤ 3 % to τ 3 in single-layer TAMU ice at HALO geometry, whether F(x) uses `pvc` or single scattering. Attenuated-backscatter rows carry the full per-class bias (previous entry). This answers [O33] for ice at HALO; liquid and layered cases were not run with the molecular split here.

### 2026-12-05 — M12c T7 redone with the backscatter split: C2 δ is within 0.004 of `mc` in single-layer TAMU ice
Type: fact
Refs: O33, D26  Source: `scripts/lidar_ms_m12c_b_analyses.py t11` (T7 part) → `lidar_ms_m12c_b_t7.csv`, `lidar_ms_m12c_b_analyses.json` (`t11.t7`)
Finding: 2536 converged ice bins (18 TAMU cases), with `mc` δ of the ice backscatter class. C2 δ minus `mc` δ averages −0.0002 (mean |·| 0.0006, max 0.0043). Single-scatter δ_j minus `mc` δ averages +0.0015 (mean |·| 0.0016, max 0.0092). C2 is closer in 79 % of bins. Session A's +0.025 offset (last-collision split) is gone, as session A expected.
Impact: In single-layer ice, the closure error in δ is ≤ 0.004 (C2) and ≤ 0.009 (δ_j) at HALO. M for δ rows from closures is small next to other terms, and C2 is confirmed as the default.

### 2026-12-05 — M12c session B step 4: S_MS sizing with the session-B rows; provisional M restated again
Type: fact
Refs: O35, D26, D33, D34  Source: `scripts/lidar_ms_m12c_sms.py --session-b` → `docs/reports/lidar_ms_m12c_sms_b.{md,csv,json}`
Finding: The table keeps session A's unit-based sizing. It also covers:
- **Changed:** the 18 TAMU cases (backscatter split) and `lay_liq_over_ice` (re-run with the T13 tally; same numbers).
- **Added:** the T6 cases.
- **Listed but not an M row:** the T10b fixture.
- **New pooled rows** (`pvc` / `mc` − 1, mean (s.d.); units / cases per cell in the .md):

  | Regime | τ 0–0.5 | τ 0.5–1 | τ 1–2 | τ 2–3 |
  |---|---|---|---|---|
  | TAMU ice, 18 cases | −1.8 (2.3) % | −7.3 (4.9) % | −11.0 (9.6) % | −21.8 (14.7) % |
  | Ice under liquid of τ 0.30–1.95, synthetic and 8_columns, 6 cases | −0.7 (1.5) % | −14.3 (6.0) % | −25.4 (12.9) % | −33.7 (13.4) % |
  | Liquid over ice, 6 cases | −1.2 (0.3) % | +0.1 (0.6) % | −0.3 (1.7) % | — |
  | Ice in mixed bins, 8_columns, 3 ratios | −7.3 (0.6) % | −9.9 (1.8) % | −9.9 (2.2) % | −15.3 (4.3) % |
  | Liquid in mixed bins, 8_columns, 3 ratios | −3.4 (2.0) % | −6.2 (3.9) % | −8.0 (5.2) % | −14.5 (4.1) % |

- **Unchanged rows:** single-layer liquid and synthetic ice keep the M12a runs and the last-collision split.

Restated provisional M (§C.2.2), replacing session A's step-6 restatement:
- **TAMU ice:** about −7 % at τ 0.5–1 for all habits, and −19 to −24 % at τ 2–3. Size matters more than habit (a = 20 µm: −18 to −33 % at τ 1–3; a = 50 µm: ≥ −6.4 %).
- **Ice under liquid:** −14 % at τ 0.5–1, −25 ± 13 % at τ 1–2 and −34 ± 13 % at τ 2–3, for any liquid τ ≥ 0.3. This replaces the single-case −16 / −41 %. The deficit is `pvc`'s, not missing physics (T6 entry).
- **Ice in mixed bins:** −7 to −10 % at τ ≤ 2 and −15 % at τ 2–3 with TAMU ice (synthetic: −2 to −8 %).
- **Liquid in mixed bins:** −3 to −15 %, as before.
- **Liquid over ice:** within ±1.2 %.
- **First liquid bins under ice:** −20 to −25 % (2 units per case).
- **HSRL β_p rows:** ≤ 3 % (T11).
Impact: These are the M-term values for S4 (test configuration). Mean biases of −7 to −34 % are systematic, so they belong in M as correlated (range-correlated within a profile) terms, or as bias corrections if Joe chooses. Taking a mean bias as a correction inside F(x) would be [D34] tuning; Joe decides. The layered and mixed rows rest on one to six cases per configuration.

### 2026-12-05 — M12c session B: decisions not taken (§C.4.6), for Joe
Type: OPEN-candidate
Refs: O43, O42, O45, O35, D34, Dep10, R4  Source: `docs/reports/lidar_ms_m12c_B.md` §7, `lidar_ms_m12c_AB_handoff.md` §2
Finding: Session B left these to Joe; none is set in code.
1. **The minimum optical depth of bit 2** (`lobe_path_tau_min`, [O43]). T6 evidence: 0.01–0.1 flags every ice unit under liquid and every mixed unit, and no clean layer; 0.3 misses ice under τ_liq 0.30.
2. **A multi-population or multi-width `pvc`.** It is beyond Dep1–Dep11. T6 (ice under liquid: `pvc` alone loses up to half the signal) and T10b (dispersion of lobe widths drives the TAMU deficit) both point at it.
3. **Mean biases (S_MS, step 4): M or a correction?** They could enter M as range-correlated terms, or as bias corrections in F(x); a correction is [D34].
4. **Dep10.** T9 passes in all 9 judged T6 cases (session A: 51/53; together 60/62). R4 still fails under the paper form (11.38 %).
5. **`tdts` at HALO.** In T6 it improves ice in mixed bins by 2–11 points, liquid in mixed bins by ≤ 3, and ice under liquid by ≤ 1.5.
6. Unchanged from session A: δ_w, the `tdts` window, any lobe width or energy from T10a/T10b.
Not touched: the n-tuple local estimate, the ice near-180° descriptor default, new dependencies.
Impact: Items 1–3 decide how S4 builds M for scenes with supercooled liquid over ice.

# CLAUDE.md — nurture-oe

Python code for the NURTURE → FALCON optimal-estimation (OE) cloud retrieval framework: data readers, scattering-database tools, the lidar multiple-scattering package `lidar_ms`, and (later) the other forward models and the solver.

**Distilled from Project Knowledge** (claude.ai Project "OE Retrieval Frameworks: NURTURE → FALCON"): `index.md` **v1.17**, `appendix_A_nurture_datasets.md` (2026-11-16) and `appendix_C_lidar_multiple_scattering.md` (amended 2026-12-02). Project Knowledge is authoritative. If this file, `docs/data_map.md` or the code disagree with it, stop and flag the conflict to Joe. Do not resolve it yourself.

Joe is a capable scientist who is still learning OE: explain OE-relevant choices briefly as you make them.

## Read before working

- `docs/data_map.md` — every data source: paths, formats, structure, known metadata traps, open register items. **Required before touching any reader.**
- `config/paths.yaml` — all data locations. Never hard-code a path.
- `docs/pk_snapshot/` — read-only copies of the PK files (`index.md` v1.17, `appendix_A_nurture_datasets.md`, `appendix_B_stm_figures.md`, `appendix_C_lidar_multiple_scattering.md`, `handoff.md`, `team_followups.md`; refreshed by Joe from Project Knowledge after the v1.17 fold of 2026-12-02, which was written in PK directly). **Required before any `lidar_ms` work:** appendix C §C.2–C.4; for M12c also §C.2.2 (M12a evidence on the forward lobe), §C.2.6–C.2.7 (closures, acceptance rules and the amendments of 2026-12-02), §C.2.9 (Dep10), §C.3.3 (defaults, flag bit 2), §C.4.5 (the T table and the session A tasks), §C.5.8, §C.6.5 (M12a/M13 record) and §C.8. The originals are on OneDrive: never write there. Ask Joe to refresh the snapshot when PK moves on.

Environment: `mamba env create -f environment.yml` (conda-forge only), then `pip install -e .` in the `nurture-oe` env. Plots use ultraplot.

## Hard rules

1. **Never invent instrument or database specifications.** If a needed fact is missing, expose it as a parameter, tag it `[GAP]` in a comment or docstring, and record it in `docs/findings_for_pk.md`.
2. **Data stores are read-only.** Never write, rename or delete anything under the paths in `config/paths.yaml`. Caches go to `cache_dir`.
3. **Header governs README.** Where a product's file metadata and its README disagree, the reader follows the file. It also emits a `warnings.warn` naming the conflict. Never silently "fix" units, names or attributes.
4. **Readers do not interpret.** They return native grids, native units and native fill values (as `NaN` / masked), with all attributes attached. They do no regridding, no co-registration, no unit conversion beyond what the file declares, and no merging of products. Those steps belong to separate, explicit functions.
5. **`legacy/` is reference only.** Do not import from it or edit it. Port deliberately: each legacy notebook has known issues listed in `docs/data_map.md`. `legacy/multiscatter-1.2.11/` is Hogan's C source (Apache-2.0), the reference for the `lidar_ms` port; its departures from our formulation are listed in appendix C §C.2.9.
6. **No register numbers.** `[DECISION]`, `[GAP]` and `[OPEN]` numbering (D#, G#, O#) is owned by `index.md` §11. Cite existing IDs, but never create new ones. Record new findings in `docs/findings_for_pk.md` (template below); Joe and Fable fold them into Project Knowledge. Appendix C has its own local labels — departures Dep1–Dep11, gates Gate1–Gate4, assumptions Asm1–Asm9, milestones M0–M13 with campaign parts M12a, M12b, M12c (sessions A and B), tests ST0–ST4, A1–A9, N, R, J, K (incl. K5b), X (to X10), P (to P5), and the M12c follow-up analyses T1–T13 and T15 (there is no T14). They are not register numbers: cite them as written and never shorten Dep to D or Gate to G.
7. **Ask before adding a dependency** beyond numpy, scipy, xarray, h5py, netCDF4 and pandas. For `lidar_ms` that means NumPy and SciPy only — no Numba, JAX or GPU `[DECISION D28]`.
8. **`lidar_ms` never imports `nurture_oe`** `[DECISION D29]`. Its tolerances, reference files (`tests/lidar_ms/reference/`) and equations are fixed: if a test cannot be met, stop and record it in `docs/findings_for_pk.md` (appendix C §C.4.0). The amendments dated 2026-11-16 and 2026-12-02 in appendix C are part of that fixed specification. No switch inside $F(\mathbf{x})$ or in row selection may depend on the current state (appendix C §C.4.0 rule 10). **Never tune a parameter inside $F(\mathbf{x})$ to Monte Carlo results** `[DECISION D34]`: campaign results select between documented alternatives, set validity flags and size $\mathbf{M}$; anything else waits for Joe.

## Conventions

- Notation (match in names, docstrings and plots):
  - state $\mathbf{x}$, observations $\mathbf{y}$, forward model $F(\mathbf{x})$, Jacobian $\mathbf{K}$;
  - prior $\mathbf{x}_a$, $\mathbf{S}_a$; observation + forward-model error $\mathbf{S}_\epsilon = \mathbf{O} + \mathbf{M}$;
  - posterior $\hat{\mathbf{S}}$, averaging kernel $\mathbf{A}$.
  
  Size-spanning quantities ($Z_e$, $\beta$, $\alpha$, $q_v$, $N_0'$) enter $\mathbf{x}$ and $\mathbf{y}$ as natural logs.
- Epistemic tags in comments and docs: `[DECISION Dn]` settled, `[GAP Gn]` missing fact, `[OPEN On]` unresolved design question.
- Python with NumPy-style docstrings and minimal comments. Prefer small, runnable functions over frameworks.
- Package layout: one distribution, two import packages. `src/nurture_oe/` — `io/` (instrument readers), `ssp/` (scattering databases), later `forward/lidar_adapter.py`. `src/lidar_ms/` — lidar multiple-scattering model (file tree in appendix C §C.3.1). `tests/` (with `tests/lidar_ms/` and its frozen `reference/`), `notebooks/` (exploration only; nothing imports from it).
- Large files: open lazily (h5py, xarray `chunks=`, memory-mapped or line-indexed access). Never load a whole TAMUice2016 `P*.dat` (~600 MB of ASCII each) more than once. Convert the needed subset to netCDF in `cache_dir`, and record the source file, wavelength(s) and code version in its attributes.
- Tests run against the example flight (`nurture_example` in `config/paths.yaml`). Mark tests that read >100 MB as `@pytest.mark.slow`.

## Data facts that bite (v1.17)

- **Heights `[DECISION D23]`:** everything is on the HALO MSL datum (HALO `z`, `gps_alt`; `/State` on the same grid). CloudCube gate altitude is $z = \text{alt}_{\text{HALO}} - r\cos\theta$, with θ from `look_vector_ecef` and HALO altitude interpolated to ray times. Never use CloudCube `alt` (WGS84 ellipsoid) for altitude.
- **Ka sensitivity is per granule:** read `radar_sensitivity_ka_dbz` from each file (−16.32 dBZ for 15:13–18:59 on 02-17, −19.26 for 19:00–19:26). It is also the Ka admission threshold for the optional Ka block `[OPEN O15]`, condition 3 met.
- **The documented 1 km sensitivity is not the processor's detection threshold.** Delivered `zm` reaches 5–11 dB below $Z_{\min}(r)$ in every band `[GAP G24]`.
- **HALO 10 s window `[t − 5 s, t + 5 s)`** is a working convention; a ±10 s sweep could not resolve its offset `[GAP G23]`. In 10.5 s steps one sub-profile lies in no window.
- **Attitude:** never take incidence angle from HALO `imu_*`; use MetNav `[GAP G21]`. `imu_roll` has an unexplained timing/averaging offset; don't describe it as a shifted 10 s mean.
- **`h2o_mmr_v`:** the README's 100 m truncation above cloud top does not hold. Exclude in-cloud rows with our own cloud mask `[OPEN O32]`.
- **`1064_dep` rows** take their mask from the product, not from `_unc` `[GAP G22]`.
- **Co-registered radar rows** are censored means over detecting rays (bias ≥ 1.7 dB at detected fraction ≈ 0.5, ≲ 0.2 dB at ≥ 0.9) `[OPEN O21]`, and on the 15 m grid about one gate in three is duplicated `[OPEN O29]`. `*_all` is the unthresholded detecting-ray mean.
- **Ka, 19:00 granule:** the Ka range response changed (≈1 km skirt around strong echoes); mask Ka rows near strong echoes; Ka calibration is per granule `[GAP G24]`.
- **`look_vector_ecef`** is computed from attitude (body-fixed nadir beam assumed), so it can't test mounting `[GAP G27]`.
- **HALO 0.5 s cloud file** (`io/halo_cloud.py`): interim, no metadata. `bsc` is β_p,532 in m⁻¹ sr⁻¹ and `dep` is δ_p (both inferred, unscreened); `bsc1064` is not on the Aerosol/WV scale; `cp` ≡ C&S `CloudMask/Type`. No ATB and no uncertainty `[DECISION D22]`, `[OPEN O36]`.
- **Both beams are airframe-fixed** (HALO `offset_angle` = cos pitch · cos roll), so 0.5 s co-registration uses a body-fixed lidar (= ray-time matching). An empirical ≈1.1 s radar−lidar lag (radar earlier) is unexplained and not applied `[GAP G27]`.
- **The 0.5 s × 15 m co-registered file** is for display and diagnostics; 0.5 s β_p rows are D21-valid only where HSRL-valid.
- **HALO geometry for `lidar_ms` `[GAP G25]`:** `Instrument.from_full_angles(532e-9, 0.8e-3, 1.0e-3)` (divergence 0.8 mrad full angle at 1/e², field of view 1 mrad full angle). There is no F-Lidar preset: never invent one `[GAP G6]`.
- **TAMUice2016 `[GAP G20]`:** no native 532 nm (nearest 0.53 and 0.54 µm; the reader uses 0.53 µm with a warning); the README calls the fifth element P34 but the file is `P43.dat`, and $P_{34} = -P_{43}$; the 0.01° first angle step does not resolve the forward peaks of millimetre crystals ($\int P_{11}\sin\theta\,d\theta$ = 1.94 at 1 mm, 1.02 at 10 mm). Folder names are `TAMUice2016-1-0`, `TAMUoic2019-1-1`. The reader is under independent verification (M12c T12).

## Current work (updated 2026-12-02)

**Done: `lidar_ms` M0–M11** (branch `lidar-ms-build`) **and M12a + M13** (branch `claude/lidar-scattering-m12a-m13-3fbb1d`, based on `lidar-ms-build`; 333 tests pass, 1 skipped (P4); reports `docs/reports/lidar_ms_validation.md` (+ `_tables.md`, CSVs), `lidar_ms_benchmark.md`, `lidar_ms_m12a_handoff.md`). Folded into PK v1.17 on 2026-12-02: build record appendix C §C.6.5, decisions §C.5.8. Mark the findings of 2026-11-20 and 2026-11-21 in `docs/findings_for_pk.md` as `FOLDED 2026-12-02`. Work on the branch Joe names in the start-up prompt.

**Commissioned: M12c** — the follow-up of M12a in **two sessions, A then B** (appendix C §C.4.5: the T table and the session A tasks), under `[DECISION D26]` and `[DECISION D33]` as amended on 2026-12-02, `[DECISION D34]` (no tuning) and appendix C §C.4.0 rule 10: no switch inside $F(\mathbf{x})$ or in row selection may depend on the current state. One commit per step. Labels T1–T13 and T15 (there is no T14) are local to appendix C.

**Session A — deterministic analyses and the adopted code changes. No new Monte Carlo runs; use the cached M12a runs in `cache_dir/lidar_ms_validation/`.** Order:

1. **T12, TAMUice2016 reader verification — a gate.** Independent of the reader's code: (a) spot values of P11, P22, P33, P43, C_sca, projected area and g from the raw `.dat` files; (b) per-size forward-peak width against Fraunhofer diffraction of the projected area; (c) the bulk tables ($a = \sqrt{\langle A\rangle/\pi}$, g, $E(\le x)$, PSD weights) recomputed by a separate script; (d) the diff of `src/nurture_oe/ssp/tamuice2016.py` against Joe's original reader, reported for his review. If a bug is found: fix it, add a test, record a finding, and mark every TAMU-based M12a number as superseded; the 18 TAMU cases are re-run in session B.
2. **Code changes adopted on 2026-12-02** (appendix C §C.2.7, §C.3.3, §C.4.5):
   - (a) `SolverConfig.closure` default `"near_backscatter"` (C2); C1 stays as a diagnostic (`diagnose_closures`); `"auto"` stays available but unused. Re-run and report every test or frozen value that depended on the old default.
   - (b) Flag bit 2 becomes `LOBE_SCALE_PATH` (two or more lobe-forming classes with a $\Theta$ ratio above 3 on the path from the top to the bin, each above a minimum optical depth). The minimum is `[OPEN O43]`: make it a configuration parameter **without a default value** (`None` disables the bit) — do not invent a number. Rewrite K6.
   - (c) `McConfig.epsilon_ddis` default 0.25; the docstring states that the `McConfig` defaults are not reference-grade. Grep for tests and frozen values that use the default; re-freeze those that move and list them.
   - (d) Acceptance check that scattering orders ≥ 2 are populated in cloud (catches a degenerate table).
   - (e) Campaign runner: for ice classes, rule 1 and the packet stop rule act on 60 m blocks (four bins) aligned to each layer top; liquid classes stay at 15 m; block SE from per-batch block totals. State how the existing block SEs were computed; recompute them if they came from quadrature.
   - (f) **T13:** a new `mc` tally of whether a packet was ever scattered by a wide-lobe class (narrow-only against touched-by-wide), off by default; existing tallies bit-identical with it on; tests.
3. **Dep10:** T8 (per-bin signed bias, native vs Dep10-paper, where native ≥ 0) and T9 (`pvc` at Δr = 15, 7.5, 3.75, 1.875 m, fine grids averaged to 15 m, coded and paper). **Only if both pass:** make the paper form native, re-freeze the native regressions, and report R4 — if R4 fails, report it to Joe; do not change its tolerance. If either fails, stop this item and record a finding. Then T2 (Dep10-paper with `tdts`).
4. **Analyses from the cache:** T1 (per bin against range: `pvc` vs the `mc` one-event class; `tdts` $\hat\beta_w$ vs the `mc` wide-angle class), T3 ($\delta$ of the wide-angle class if stored; $\delta$ with `tdts` on, vs `mc`), T4 (windowed `tdts`, first cloud top to last row: identical to the full profile on those rows, to rounding; timed at 20/40/100/250 bins), T7 (single-scatter $\delta_j$ vs `mc` in ice, beside C2), T10a (energy fractions of a polydisperse Asm4 fixture and of Fraunhofer diffraction of the TAMU areas vs TAMU; after T12), T15 (accumulated $A_s$ vs $\delta_{acc}$ of `mc` at HALO geometry vs Hu's Eq. 3, the closed form, and the accumulated output of C1 and C2).
5. **T5 (flight data, 02-17):** range to liquid top; depth from liquid top to lidar signal loss — distributions, so that $\alpha R\rho_{fov}$ and `tdts` window lengths are known for NURTURE.
6. **$\mathbf{S}_{\text{MS}}$ table:** regenerate the ice and layered rows from the 60 m blocks with the number of cases and bins per $\tau$ cell; recompute the whole table if Dep10 changed. Restate the provisional $\mathbf{M}$ values of appendix C §C.2.2 from it.
7. **Report:** `docs/reports/lidar_ms_m12c_A.md`, findings entries (one per T item and per code change), and a handoff for the fold (as `lidar_ms_m12a_handoff.md` did).

If time runs short: steps 1, 2 and 3 come first (session B needs T12, the block rule and the T13 tally); say what slipped.

**Session B — Monte Carlo. Start only after Joe has read session A's report** (T12 passed or fixed; T13 built). Runs under the amended `[D33]` (ε pair 0.25/0.5; 60 m blocks for ice), `backscatter_class` and the T13 tally on:

1. **T6:** the layered and mixed cases with TAMU ice (8_columns), so that `pvc+tdts` can run there ($\omega g \ge \tfrac12$), **extended** with liquid $\tau$ = 0.3, 1 and 2 over ice, with synthetic and 8_columns ice.
2. **T10b:** `mc` vs `pvc` on the polydisperse Asm4 fixture, $a$ = 20 and 50 µm × $\alpha$ = 0.3 and 1 km⁻¹.
3. **T11:** TAMU subset with `backscatter_class`: 2 habits × $a$ = 20 µm × $\alpha$ = 0.3, 1, 3 km⁻¹ (particulate vs molecular enhancement, for $\beta_p$ rows).
4. If T12 found a reader bug: the 18 TAMU cases of M12a.
5. Report `docs/reports/lidar_ms_m12c_B.md`, findings, handoff. Budget ≈ 24–30 h at 12 workers; run long cases in the background and rely on the run cache to resume.

**Decisions you do not take** (appendix C §C.4.6; record each in `docs/findings_for_pk.md`): tolerance changes, incl. R4; the minimum optical depth of bit 2; `tdts` at HALO; any value of $\delta_w$ or of a lobe width or energy chosen from `mc` (`[D34]`); a multi-population `pvc` or any departure beyond Dep1–Dep11; the n-tuple local estimate; the ice near-180° descriptor default; any new dependency.

**Deferred (M12b, a later week):** the spaceborne fixtures, H1/H2, `wide_coarsen` accuracy (final Gate3 verdict), Dep8-only and Dep11-only variants, the cases 1–7 of Hu et al. (2006) (appendix C §C.7; `[GAP G29]`), one literature comparison at 532 nm, `[OPEN O48]`, the n-tuple estimate if spaceborne bins fail rule 1. Not in any build yet: `src/nurture_oe/forward/lidar_adapter.py` (waits for the S1 LUT schema) and any comparison with HALO data.

Earlier tasks (a), (c), (d), the follow-ups of Appendix A §A.8(5) and the HALO 0.5 s cloud file (reader + 0.5 s co-registration, §A.8(7)) are done and folded (reports in `docs/reports/`). Candidates awaiting approval are listed in Appendix A §A.8(6): dropsonde check of DIAL, radar pitch test, Ka skirt on other flights, rebuild of the 10 s cache, window test with the 0.5 s HALO file, the 1.1 s lag on other segments. When the CF-compliant cloud file arrives, re-run `scripts/check_halo_cloud.py` and `tests/test_halo_cloud.py`.

**Not current:** TAMUoic2019 (`[DECISION D19]`, data not yet downloaded); the radar and passive forward models, the HALO lidar adapter, the solver, $\mathbf{S}_\epsilon$ construction (execution sessions S1–S4 in Claude Chat first).

## `docs/findings_for_pk.md` template

Append entries; never edit past ones.

```
### <YYYY-MM-DD> — <short title>
Type: GAP-update | new-GAP-candidate | OPEN-candidate | conflict-with-PK | fact
Refs: <existing IDs, e.g. G22, O29>  Source: <file / variable / attribute>
Finding: <one or two sentences; numbers with units>
Impact: <which y rows, S_eps, presence masks, or sessions (S1–S10) it affects>
```

# `lidar_ms` M12c, session A — report

Claude Code, 2026-12-04, branch `claude/lidar-ms-m12c-a` (from `lidar-ms-build` at 0a0498a). Scope: appendix C §C.4.5, session A (steps 1–7 of CLAUDE.md). No new Monte Carlo was run. Every `mc` number comes from the cached M12a runs in `cache_dir/lidar_ms_validation/`. Full suite: **392 passed, 1 skipped (P4)**, up from 376 + 1 skipped at the start.

| Step | Commit | Result |
|---|---|---|
| 0 | 59cc85b, a01a8ff | CLAUDE.md v1.17 committed; findings of 2026-11-20/21 marked FOLDED 2026-12-02 |
| 1, T12 (gate) | b98e233 | **Passed, no reader bug.** M12a TAMU numbers stand; session B need not re-run the 18 TAMU cases |
| 2, adopted code changes | 7140231 | (a)–(f) built and tested; one test pinned (ε); no frozen value moved |
| 3, Dep10 | 3963b13 | T8 passed; **T9 failed in 2 of 53 cases → Dep10 stays as coded**; R4 would fail under the paper form (11.38 %); T2: `tdts` and Dep10 are additive |
| 4, cache analyses | c1c263a | T1, T3, T4, T7, T10a, T15. **T4 contradicts §C.2.5 (ii)** (window not exact as coded) |
| 5, T5 | 9f68cd1 | Opaque liquid on 02-17: R ≈ 8–11 km, signal lost ≈ 105 m into the cloud (τ ≈ 3), αRρ_fov 0.07–0.25 |
| 6, S_MS | da8ceb0 | Table regenerated on 60 m ice blocks with counts; provisional M restated |
| 7 | this commit | This report, decisions-not-taken entry, fold handoff (`lidar_ms_m12c_A_handoff.md`) |

Every T item and code change has its own entry, dated 2026-12-04, in `docs/findings_for_pk.md`.

## 1. T12 — TAMUice2016 reader verification (gate)

Details in `lidar_ms_m12c_t12.md`. A raw-text reader that shares no code with the package returns identical blocks, and the rows are aligned: isca g matches ⟨cos θ⟩ of the same P11 row to 2e-4, and a one-row shift is 50–120× worse. Forward peaks agree with Fraunhofer diffraction of the projected area (HWHM ratio 0.79–0.98, peak 1.01–1.20). The bulk tables and all 18 case keys are reproduced. The legacy-notebook diff changes no value. One database fact: P44 = P11 − 2P22 at 180° fails by ≤ 0.16 P11 for D ≤ 100 µm. This does not matter for linear-polarization lidar.

## 2. Adopted code changes (2026-12-02)

| Item | What changed | Tests and frozen values |
|---|---|---|
| (a) C2 default | `SolverConfig.closure = "near_backscatter"`; C1 via `"hu"` or `diagnose_closures`; `"auto"` kept. Where no present class has a table, `closure_used = "none"` | K2 (C1 frozen values) and K3 (`auto`) now name their closure; values unchanged. New `test_default_closure_is_c2`. No regression moved |
| (b) Bit 2 `LOBE_SCALE_PATH` | ≥ 2 lobe-forming classes, each with path τ > `lobe_path_tau_min`, with a path-RMS Θ ratio > 3 (`forward.lobe_path_flags`). **`lobe_path_tau_min` has no default (`None` = off)**, `[O43]` | K6 rewritten (liquid-over-ice path; `None` never raises; C1 bits only with C1 or diagnostics) |
| (c) ε default 0.25 | `McConfig.epsilon_ddis = 0.25`; docstring says the defaults are not reference-grade | Only `test_mc_returns_and_reproducibility` depended on it; it now passes ε = 0.1 explicitly. No frozen value used the default |
| (d) Orders ≥ 2 | Rule 1 requires the class's order ≥ 2 tally to be non-zero in every unit | Degenerate-table test. Applied to all 81 cached cases: no unit fails |
| (e) 60 m ice blocks | `scripts/lidar_ms_mcrun.py`: ice on 4-bin blocks from each layer top (remainder < 4 merged into the last block), liquid on 15 m, unit SE from per-batch unit totals; the stop rule acts on units | 5 tests (`test_mc_acceptance.py`). **M12a's blocks** were also per-batch totals (not quadrature), but from the first cloud top, not each layer top, and judged β only |
| (f) T13 tally | `McConfig.wide_classes`: the packet carries St, the Stokes part on paths scattered at least once by a wide class; `touched` (N, J, 3, 2) and per batch; no RNG draws; runner reads `case["meta"]["wide_classes"]` | 8 tests (`test_mc_touched.py`). Other tallies bit-identical, scalar and polarized; order 1 untouched; all-wide ⇒ touched = β for orders ≥ 2; an empty class touches nothing |

**Re-judged cached runs** (`lidar_ms_m12c_units.csv`):
- 67 of 81 cases converge in every unit; orders ≥ 2 never fail.
- All liquid cases are unchanged.
- Ice now converges fully in 13 of 24 single-layer cases, against 4 of 24 on bins.
- lay_liq_over_ice now converges in 136/136 bins, against 85/136.
- Two mixed cases lose one 15 m bin each, because units are now judged per class.
- The remaining failures are rule 1(a) at α = 1 km⁻¹, a ≥ 50 µm, where the M12a packet cap stopped the runs.

*OE note.* Judging ice on 60 m blocks is a statement about the observation-error model, not about `pvc`. The S_MS term must be sized at the resolution at which the retrieval will treat ice rows as correlated. Per-bin noise in the reference would otherwise inflate the spread we attribute to the forward model.

## 3. Dep10 (T8, T9, R4, T2)

Pass rules were fixed in the script before the numbers were read (the brief gives none). They are stated in `scripts/lidar_ms_m12c_dep10.py`.

- **T8, passed:** over 5002 converged bins, native is ≥ 0 in 612. In those bins the paper form never overshoots, and its mean equals native's (+0.93 %). It acts where native is negative (−7.68 → −7.26 %), so mean |bias| falls from 6.85 to 6.49 %.
- **T9, failed in 2 of 53 judged cases.** 51 cases converge at first order to a common limit, and the paper form's 15 m error is 5–100× smaller.
  - *liq_a30_r12_R3km* fails "converges by 1.875 m". The coded form converges late: 2.2 % at 1.875 m, then 0.33 % at 0.23 m, to the paper limit. The paper form is within 0.26 % at 15 m.
  - *lay_two_liquid* fails "paper closer at 15 m" at the second layer top: 0.38 % from the limit against 0.13 % (means 0.22 against 0.18 %).
  - Per the brief, **nothing was switched or re-frozen**.
- **R4 under the paper form** (information only): halo_liquid_10_iso at 1 < τ ≤ 3 rises from 8.55 % to 11.38 % (limit 10 %). It would have to be reported, not re-toleranced.
- **T2:** the `tdts` increment is identical under both Dep10 forms (4e-14). Mean |bias| over 3371 bins:

  | Form | `pvc` | `pvc+tdts` |
  |---|---|---|
  | coded | 7.89 % | 7.33 % |
  | paper | 7.44 % | 6.90 % |

*OE note.* T9 asks whether the paper form is the consistent discretization, i.e. whether the M term would shrink with Δr rather than encode a grid artefact. It largely is: the gap shrinks ∝ Δr. The one genuine counter-example is a 0.25-point loss at one layer-top bin, against gains of 5–7 points elsewhere. Whether that blocks adoption is a decision about the gate's rule, so it is left to Joe.

## 4. Analyses from the cache

**T1** (liquid, 840 bins), medians at τ 2–3:

| Range | `pvc` / one-event − 1 | `tdts` β_w / `mc` wide class |
|---|---|---|
| 3 km | −16 % | 0.46 |
| 6 km | −11 % | 0.53 |
| 9 km | −5.8 % | 0.53 |
| 12 km | −4.7 % | 0.49 |

- Near cloud top `pvc` is +0.5 to +1.1 %. The deficit falls by 5.6 points per e-fold of αRρ_fov.
- `tdts` scales with footprint like `mc` (log-log slope −0.03), but at about half its level; 0.2–0.3 near cloud top at long range.
- The wide-angle share is 1.4–5.9 % at τ 2–3 (90th percentile 23 %).

**T3:**
- δ of the `mc` wide-angle class: median 0.39 (0.35–0.46), the same in every τ cell.
- δ bias against `mc`, `pvc` C2: +0.006 → +0.055 from τ 0–0.5 to τ 2–3 (mean +0.035).
- With `tdts` at δ_w = 1: +0.009 → +0.071 (mean +0.044). So H2 = 1 worsens δ. Choosing δ_w ≈ 0.39 would be `[D34]` tuning, and was not done.

**T4:** a window from the first cloud top to the last row is **not** exact as coded. It is identical (≤ 4e-14) only with one margin bin above the first cloudy bin **and** no extinction above the window.
- Without the margin: up to 1.1 % off.
- With the molecular column above (benchmark τ_above = 0.048): β_w is too high by exp(2τ_above) = +10 % at cloud top, decaying to +6 % at depth. No scalar transmission factor fixes it.
- `jvp` timings (300 tangents): 0.02 / 0.07 / 0.37 / 2.4 s at 20 / 40 / 100 / 250 bins (`wide_coarsen` 1); 0.009 / 0.026 / 0.12 / 0.61 s at `wide_coarsen` 2.
- §C.2.5 (ii) needs amending; no code was changed (`tdts` is not adopted at HALO).

**T7** (4146 ice bins):
- With the backscatter-class split (layered, mixed), single-scatter δ_j and C2 both lie within 0.0005–0.003 of `mc`.
- In single-layer ice (last-collision split only), both are +0.025 above `mc`. This is the split misbooking air light as ice, not depolarization.
- C2 adds ≤ 0.004 over δ_j in ice. T11 (session B, split on) gives the clean single-layer comparison.

**T10a**, energy fractions E(≤Θ / 2Θ / 0.1 rad):

| Source | E(≤Θ) | E(≤2Θ) | E(≤0.1 rad) |
|---|---|---|---|
| TAMU | 0.35–0.38 | 0.43–0.44 | 0.52–0.56 |
| Fraunhofer diffraction of the TAMU areas | 0.37–0.38 | 0.44 | 0.49–0.50 |
| Asm4, monodisperse | 0.32 | 0.49 | 0.50 |
| Asm4, polydisperse | 0.41–0.42 | 0.48 | 0.50 |

- TAMU's forward energy is diffraction of the projected areas.
- The Gaussian lobe misplaces it, and size dispersion does not repair E(≤2Θ).
- Prediction for T10b: the polydisperse fixture behaves like the synthetic one, i.e. the TAMU deficit is crystal optics (Airy shape plus refraction). This is not a parameter choice.

**T15** (liquid, accumulated from cloud top):
- At HALO geometry `mc` gives A_s = 0.90 → 0.71 and δ_acc = 0.020 → 0.060 over τ 0–3.
- At the same δ_acc, Hu's Eq. 3 (and the closed form, within 0.001) overstates A_s by 0.017, 0.040, 0.059 and 0.064 across the four τ cells. At τ 2–3 the overstatement shrinks with range: 0.076 at 3 km, 0.060 at 12 km.
- `pvc`'s accumulated δ_acc is +0.017 too high, for C1 and C2 alike, and its A_s is +0.009 to +0.025 too high.
- The LaRC heritage relation therefore carries a ≈ 9 % relative bias in A_s at HALO at τ 2–3 (`[O48]`).

## 5. T5 — 02-17 flight

10 s profiles with a liquid top: 1190, of which 61 % are opaque.

| Opaque liquid | Median (10–90 %) |
|---|---|
| Range to liquid top | 9.85 km (8.2–11.1) |
| Liquid top to signal loss | 105 m (75–165), i.e. τ ≈ 3 at α = 29 km⁻¹ (16–47) |
| αRρ_fov | 0.14 (0.07–0.25) |
| `tdts` window | 10 bins (90 %: 175; 99 %: 335) |

- The 15:30–16:00 segment (ice over liquid) has windows with a median of 135 bins (90 %: 212).
- `altSurface` is NaN in 59 % of liquid profiles, because the beam does not reach the surface. A first version of the script filtered on it and was corrected.
- Class 5 ("NLM", `[G17]`) begins about 120 m below the liquid top in 34 % of 0.5 s profiles. It is reported, not interpreted.

The M12a liquid set brackets NURTURE. The relevant rows of T1 and T15 are those at 9 and 12 km.

## 6. S_MS table (step 6)

`lidar_ms_m12c_sms.md`; values and restated M in the findings entry of step 6. The liquid row reproduces M12a exactly. On 60 m blocks:
- TAMU ice at τ 2–3 deepens: 8_columns −25.6 %, single_column −21.8 %, plates −29.5 %, against −21.1 / −17.1 / −24.4 % on 15 m bins.
- Synthetic ice at τ 2–3: −8.5 %.
- Ice under thin liquid: −16 ± 11 % at τ 1–2 and −41 ± 4 % at τ 2–3. The single −28 ± 15 % hid a strong τ dependence.
- First liquid bin under ice: −20 ± 6 %.
- Counts of units, cases and bins are given for every cell. Cells at τ > 1 contain only the α = 1 and 3 km⁻¹ cases.

*OE note.* These are biases, so in S_ε they belong in M as a correlated (systematic) term, not as diagonal noise. Within an ice layer the 60 m-block values are the natural correlation length. The τ dependence under liquid (−16 → −41 %) means a single scalar M would be wrong in both cells.

## 7. Decisions not taken (each recorded in `findings_for_pk.md`)

1. The minimum optical depth of bit 2 (`lobe_path_tau_min`, `[O43]`). No default; the bit is off.
2. Dep10: whether T9's rule (ii) is judged per case or pooled. Dep10 stays as coded.
3. R4 under the paper form (11.38 % against 10 %). Not re-toleranced.
4. `tdts` at HALO (T1, T2, T4, T5 inform it).
5. δ_w (T3: `mc` gives 0.39; choosing it would be `[D34]`).
6. The window design for `tdts` (margin bin, column above): T4 contradicts §C.2.5 (ii).
7. Any lobe width or energy from T10a (an Asm4 change).
8. Not touched: a multi-population `pvc`, the n-tuple local estimate, the ice near-180° descriptor default, any new dependency.

## 8. Files

- **Scripts:** `scripts/lidar_ms_m12c_{t12,units,dep10,analyses,t5,sms}.py`.
- **Outputs:** `docs/reports/lidar_ms_m12c_*` (JSON, CSV, md).
- **Code:** `src/lidar_ms/{constants,schema,forward,polarization}.py`, `src/lidar_ms/mc/{transport,estimator,driver}.py`, `scripts/lidar_ms_mcrun.py`.
- **Tests:** `tests/lidar_ms/{test_polarization,test_mc_scalar,test_mc_acceptance,test_mc_touched}.py`, `tests/test_tamuice2016.py`.

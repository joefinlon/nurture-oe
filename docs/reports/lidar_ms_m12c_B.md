# `lidar_ms` M12c, session B — report

Claude Code, 2026-12-04 to 2026-12-05. Branch `claude/lidar-ms-m12c-b`, made from `claude/lidar-ms-m12c-a` at f649920.

**Scope:** appendix C §C.4.5, session B, plus two additions Joe made on 2026-12-04:
- all 18 TAMU cases are re-run with the backscatter split;
- T9 runs on the new T6 cases.

**How the Monte Carlo was run:**
- 32 case runs in five sets, run in sequence: 15.5 h wall time at 12 workers, on an 18-CPU Mac.
- Rules: the amended `[D33]` (ε pair 0.25/0.5; rule 1 and the stop rule on units, i.e. 60 m ice blocks aligned to layer tops and 15 m liquid bins; orders ≥ 2 check; rule 4 cap 2e9 packets or 30 min per run).
- `backscatter_class` is on everywhere. The T13 tally is on, with liquid as the wide class, wherever liquid is present.

All cloud values are test values `[D32]`. Full suite: see §8.

| Step | Commit | Result |
|---|---|---|
| 0 | 4988fc6 | Session-B case sets (`scripts/lidar_ms_m12c_b.py`). The runner now recomputes a cached level that lacks a requested tally into a separate `_x<tags>.npz` and checks that the shared tallies are bit-identical. Two tests |
| 1, T6 + T9 | fab3eab | **Ice under liquid of any τ ≥ 0.3: `pvc` loses up to half of the ice signal, by itself.** Mixed bins confirm the §C.2.2 mechanism. Bit 2 is reported at five test thresholds. T9 passes in all 9 judged cases (the tenth has no gap) |
| 2, T10b | 5409390 | **Dispersion, not crystal optics:** the size-dispersed Gaussian-lobe fixture reproduces and overshoots the TAMU deficit (x = 1.78) |
| 3, T11 + 18 TAMU + T7 | f2199f3 | **On the backscatter split, TAMU biases shrink** (plates −18 → −8 % at τ 0.5–1). HSRL β_p is within 3 % of single scattering. C2 δ is within 0.004 of `mc` |
| 4, S_MS | 4f7f1bc | Table with the session-B rows and pooled M candidates; provisional M restated |
| 5 | this commit | This report, decisions-not-taken entry, A+B fold handoff (`lidar_ms_m12c_AB_handoff.md`) |

**Cache:** 258 M12a levels were recomputed to add tallies, and all are bit-identical in every shared tally. No M12a file was overwritten. Session-B summaries are in `<cache>/lidar_ms_validation/summary_b/`.

## 1. T6 — layered and mixed cases with TAMU ice, and the liquid-over-ice extension

Tables: `lidar_ms_m12c_b_t6.md`; per unit: `_t6.csv`, `_t6_touched.csv`, `_t6_bit2.csv`.

**Cases (10):**
- (a) M12a's `lay_ice_over_liq`, `lay_liq_over_ice`, `mix_10to1`, `mix_1to1` and `mix_1to10`, with 8_columns ice (a = 50 µm).
- (b) Liquid (8 µm, 10 km⁻¹) of τ 0.30, 1.05 or 1.95 directly over ice (1 km⁻¹, a = 50 µm) to τ ≥ 4, at R = 9 km, with synthetic and with 8_columns ice.
- (a)'s `lay_liq_over_ice` is (b)'s τ 1.05 case with 8_columns ice.
- M12a's synthetic `lay_liq_over_ice` was recomputed with the T13 tally; its 14 levels are bit-identical.

**Convergence:** 345 of 366 units. Three cases hit the cap: `lay_liq_over_ice_8col` 34/39, `mix_1to10_8col` 22/25, `lay_liq0.30_over_ice_8col` 35/46.

**`pvc+tdts`** runs only with TAMU ice. Synthetic ice has ωg = 0.5 and fails `tdts`'s check (ωg ≥ ½ for lobe-forming classes).

**`pvc` (and `pvc+tdts`) against `mc`, backscatter class, units (mean %):**

| Regime | τ 0–0.5 | 0.5–1 | 1–2 | 2–3 |
|---|---|---|---|---|
| Liquid over ice (τ_liq 0.3–1.95) | −1.2 (−0.8) | +0.1 (+1.3) | −0.2 (+1.8) | — |
| Ice under liquid τ_liq 0.30, 8_columns | −1.7 (−0.5) | −14.8 (−14.3) | −35.3 (−35.0) | −47.4 (−47.0) |
| Ice under liquid τ_liq 1.05, 8_columns | — | — | −17.1 (−16.2) | −39.5 (−38.9) |
| Ice under liquid τ_liq 1.95, 8_columns | — | — | −7.2 (−0.7) | −20.6 (−19.2) |
| (same three, synthetic ice) | +0.3 | −13.9 | −35.5 / −16.2 / −4.6 | −46.2 / −41.3 / −19.4 |
| Ice over liquid, 8_columns | −0.6 (−0.1) | +0.8 (+1.4) | −6.0 (−5.4) | — |
| Liquid under ice, 8_columns | — | — | — | −24.8 (−23.0) |
| Ice in mixed bins 10:1 / 1:1 / 1:10 | −6.6 / −7.6 / −7.7 | −7.9 / −10.6 / −11.3 | −7.5 / −10.8 / −11.6 | −16.3 / −17.6 / −12.0 |
| (`tdts`) | −4.2 / −5.2 / −5.4 | −1.9 / −5.0 / −6.2 | +0.7 / −3.7 / −5.6 | −5.0 / −8.5 / −5.1 |
| Liquid in mixed bins 10:1 / 1:1 / 1:10 | −1.7 / −4.1 / −4.5 | −1.2 / −7.5 / −9.9 | −1.6 / −8.6 / −13.7 | −11.9 / −16.5 / −15.6 |

**The narrow-only / touched-by-liquid split** (T13, ice collision class).

*Definitions:*
- **Narrow-only** `mc` light reached its ice backscattering collision without any earlier liquid scattering.
- **`pvc`'s counterpart** is its ice class on the profile with the liquid removed, × ⟨e^(−2τ_liq)⟩ over the bin. For `single` this construction is exact (ratio 1.0000).
- **The touched remainder** is compared within the backscatter class. In the last-collision split, the touched share also holds liquid-backscattered light that ice forward-scatters on the way back, and `pvc` books that as liquid.
- The ice-class bias then splits additively into a narrow part and a touched part, in points of `mc`.

*Mixed bins:* the narrow part is −0.3 to −3.5 points (−6 to −8.5 at 1:10). The touched part carries the rest. `pvc` recovers 0.50–0.90 of `mc`'s touched light and `pvc+tdts` 0.62–1.01. This is the §C.2.2 mechanism, now with TAMU ice: wide liquid lobes broaden ice-lobe light, and a single lobe width misses it.

*Ice under liquid — a different mechanism:*
- Deep in the ice, `mc`'s touched share is small: ≤ 6 % for τ_liq 0.30 and 1.05, 21–40 % for τ_liq 1.95. Yet the touched part of `pvc`'s bias is −30 to −39 points.
- In other words, `pvc`'s ice signal with liquid above is below its own liquid-free signal × ⟨e^(−2τ_liq)⟩. The ratio is 0.73 at ice τ 0.9, 0.59 at 2.0 and 0.51 at 3.4. The curve is nearly the same for τ_liq 0.30, 1.05 and 1.95, and the same for synthetic and TAMU ice.
- In `mc`, liquid above only attenuates the light it doesn't scatter.
- So the deficit is a property of `pvc`, not missing wide-angle physics, and `tdts` cannot fix it.
- A plausible cause: `pvc` carries one population of scattered light, whose spatial variance is set by liquid's wide lobe, so narrow ice light is treated as leaving the field of view. This is not tested. A multi-population `pvc` is beyond Dep1–Dep11 and was not attempted.

*OE note.* For a retrieval through supercooled liquid into ice, this is the dominant forward-model error: −14 % at τ 0.5–1, falling to about −34 % at τ 2–3. It does not depend on the liquid's τ. It is systematic and range-correlated, so it enters M as a correlated block, not as diagonal noise. If it were left diagonal, the retrieval would over-trust deep ice rows below liquid, which are exactly the rows that pull ice extinction down.

**Bit 2 at test values of `lobe_path_tau_min`** (report only, `[O43]`):

| τ_min | Ice under liquid | Mixed-bin units | Clean layers (liquid over ice, ice over liquid) |
|---|---|---|---|
| 0.01–0.1 | every unit flagged (bias −20 to −33 %) | flagged | never flagged (≤ ±3 %) |
| 0.3 | misses all 76 units under τ_liq 0.30 (−28.5 and −32.2 %) | — | — |
| 1 | only the deepest units | — | — |

The figures are in `_t6_bit2.csv` and the tables.

## 2. T9 on the T6 cases (Joe's addition)

`lidar_ms_m12c_b_t9x.csv`. This uses session A's rule and `judge_t9`, `pvc` only.
- The 15 m gap to the fine-grid limit is 1.0–8.1 %, shrinking to 0.14–1.33 % at 1.875 m (`mix_1to10`: no gap).
- The paper form is closer in every case: mean 15 m error 0.04–0.20 % against 0.23–1.85 % for the coded form.
- **All 9 judged cases pass**; `mix_1to10` has no 15 m gap and is not judged (its row says passed). Report only. Dep10 stays as coded, and nothing was re-frozen.

## 3. T10b — polydisperse Asm4 fixture

`lidar_ms_m12c_b_t10b.csv`; `scripts/lidar_ms_m12c_b.py` `poly_tables`.

**The fixture:**
- One Gaussian lobe per TAMU 8_columns size node, Θ_D = λ/(π a_D), each lobe holding half the energy.
- Weights N(D) C_sca of the exponential PSD with √(⟨A⟩/π) = a; nodes below 1e-8 of the largest weight dropped.
- Synthetic δ.
- Energy fractions as in T10a (0.419 / 0.480 / 0.501).

**Runs:** 4 cases, 191/198 units.

**Rule, fixed before the runs:** x = (fixture − synthetic)/(TAMU − synthetic) of the mean total-β unit bias per τ cell, where |TAMU − synthetic| > 0.5 points, weighted by units; x < 0.5 means crystal optics.

| a, α | τ 0.5–1 (fixture / synthetic / TAMU) | τ 1–2 | τ 2–3 |
|---|---|---|---|
| 20 µm, 0.3 km⁻¹ | −15.0 / −3.1 / −13.0 | — | — |
| 20 µm, 1 km⁻¹ | −10.0 / −3.5 / −7.7 | −26.4 / −6.6 / −22.0 | −42.7 / −12.2 / −37.1 |
| 50 µm, 0.3 km⁻¹ | −10.5 / −3.1 / −7.1 | — | — |
| 50 µm, 1 km⁻¹ | −1.4 / −0.4 / +0.9 | −12.2 / −3.9 / −5.4 | −24.2 / −5.3 / −13.3 |

**Result:**
- x = 1.78 (median 1.31) over 10 cells. The a = 20 µm cells give 1.0–1.5; the a = 50 µm cells are noisy because their denominators are small.
- **Verdict: dispersion.** A spread of lobe widths with smooth Gaussian lobes is enough to give TAMU's `pvc` deficit.
- **Correction to session A:** its handoff said "cause (ii), crystal optics, is favoured; T10b confirms it". T10b does not confirm it.
- **What T10a still shows:** TAMU's forward energy is Fraunhofer diffraction of the projected areas, and a single Gaussian misplaces it.
- **What T10b adds:** for `pvc`'s bias, the spread of widths is what matters. The fixture overshoots TAMU (x > 1), so the rule's two hypotheses are not exhaustive; how much the true lobe shape offsets the dispersion effect is not measured.

## 4. T11 and the 18 TAMU cases on the backscatter split

**Re-run TAMU cases** (`lidar_ms_m12c_sms_b.md`): 631/690 units converged; 8 of 18 cases end at the cap with some units unconverged.

**`pvc` ice-class bias, backscatter split (session A's last-collision value in brackets):**

| Habit | τ 0–0.5 | 0.5–1 | 1–2 | 2–3 |
|---|---|---|---|---|
| 8_columns | −1.8 (−3.5) | −7.9 (−11.3) | −11.7 (−14.0) | −23.1 (−25.6) |
| single_column | −1.5 (−3.7) | −6.3 (−10.8) | −9.3 (−12.4) | −18.9 (−21.8) |
| plate | −2.1 (−7.7) | −7.8 (−18.4) | −11.9 (−19.0) | −24.3 (−29.5) |

- The plate/column difference in the provisional M came from the last-collision split, which books ice-forward-scattered air light as ice.
- At τ 1–3, size dominates habit: a = 20 µm gives −17.5 to −32.7 %, a = 50 µm gives −0.1 to −6.4 %.

**T11, HSRL β_p** (all 18 cases, `lidar_ms_m12c_b_t11.csv`):
- The enhancement over single scattering is η = `mc` / single-scatter, per class. η_p ≈ η_m: both are 1.2–1.3 at τ 0–0.5 and rise to 4.6–7.6 at τ 2–3.
- **The ratio η_p/η_m − 1** is the bias of β_p from an HSRL ratio with single-scatter F(x). It is −0.1 to −1.2 % at τ ≤ 1 and −1.3 to −2.9 % at τ 1–3.
- **`pvc`'s ratio against `mc`'s:** −0.4 to −2.9 %.
- `pvc`'s per-class errors (up to −33 %) cancel in the ratio.

*OE note.* For β_p rows the multiple-scattering M term is ≤ 3 % to τ 3 in ice, so these rows carry the cloud information almost free of forward-model error. Attenuated-backscatter rows carry the full per-class bias. This answers `[O33]` for single-layer ice at HALO.

## 5. T7 with the backscatter split

`lidar_ms_m12c_b_t7.csv`: 2536 converged ice bins, 18 cases.

| Estimate | Mean bias | Mean \|bias\| | Max \|bias\| |
|---|---|---|---|
| C2 δ − `mc` δ | −0.0002 | 0.0006 | 0.0043 |
| δ_j − `mc` δ | +0.0015 | 0.0016 | 0.0092 |

C2 is closer in 79 % of bins. Session A's +0.025 offset was the split, as A expected.

## 6. S_MS table (step 4)

`lidar_ms_m12c_sms_b.md`. Pooled M candidates (mean (s.d.) %; counts per cell in the file):

| Regime | τ 0–0.5 | 0.5–1 | 1–2 | 2–3 |
|---|---|---|---|---|
| TAMU ice, 18 cases | −1.8 (2.3) | −7.3 (4.9) | −11.0 (9.6) | −21.8 (14.7) |
| Ice under liquid, τ_liq 0.3–1.95, 6 cases | −0.7 (1.5) | −14.3 (6.0) | −25.4 (12.9) | −33.7 (13.4) |
| Liquid over ice, 6 cases | −1.2 (0.3) | +0.1 (0.6) | −0.3 (1.7) | — |
| Ice in mixed bins, 8_columns, 3 cases | −7.3 (0.6) | −9.9 (1.8) | −9.9 (2.2) | −15.3 (4.3) |
| Liquid in mixed bins, 8_columns, 3 cases | −3.4 (2.0) | −6.2 (3.9) | −8.0 (5.2) | −14.5 (4.1) |

- Single-layer liquid and synthetic ice keep session A's rows (M12a runs, last-collision split).
- The T10b fixture is listed but is not an M row.
- The restated provisional M is in the step-4 finding.

## 7. Decisions not taken (recorded in `findings_for_pk.md`, entry of 2026-12-05)

1. The minimum optical depth of bit 2 (`[O43]`). T6 gives the evidence (§1); no default is set.
2. A multi-population (or multi-width) `pvc`. Both the ice-under-liquid deficit (T6) and the dispersion result (T10b) point at `pvc`'s single scattered population or single lobe width. This is beyond Dep1–Dep11.
3. Whether the mean biases of §6 enter M as correlated terms or as corrections in F(x). A correction would be `[D34]`.
4. Dep10: T9 passes in all 9 judged new cases. Whether that, with session A's 51/53 (60/62 together), reopens the paper form is Joe's call. R4 still fails under it.
5. `tdts` at HALO. T6 adds that `tdts` helps ice in mixed bins (2–11 points; liquid there ≤ 3) but not ice under liquid (≤ 1.5).
6. Session A's open items 4–7 are unchanged (δ_w, `tdts` window, lobe width/energy from T10a/T10b).

## 8. Tests and files

**Tests:** full suite **394 passed, 1 skipped (P4)**: session A's 392 + 1 skipped, plus `tests/lidar_ms/test_mcrun_cache.py` (2).

**Files:**
- **Scripts:** `scripts/lidar_ms_m12c_b.py` (cases, runner CLI), `scripts/lidar_ms_m12c_b_analyses.py` (T6, T9x, T10b, T11/T7), `scripts/lidar_ms_m12c_sms.py --session-b`; runner changes in `scripts/lidar_ms_mcrun.py`.
- **Outputs:** `docs/reports/lidar_ms_m12c_b_*` and `lidar_ms_m12c_sms_b.*`.
- **Cache:** `<cache>/lidar_ms_validation/runs/*/…_xbk.npz` (244) and `…_xbkt13.npz` (14), the M12a levels with the added tallies, `summary_b/`, `logs_b/queue.log`.

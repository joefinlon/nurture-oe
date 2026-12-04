# Handoff: `lidar_ms` M12c session A → Project Knowledge fold

Claude Code, 2026-12-04, for the Project-attached Claude Chat session that folds this work into appendix C (and `index.md` §11 where Joe approves). Branch `claude/lidar-ms-m12c-a`, not merged.

**Read with:**
- `docs/reports/lidar_ms_m12c_A.md` (the evidence);
- `lidar_ms_m12c_t12.md`;
- `lidar_ms_m12c_sms.md`;
- the entries dated 2026-12-04 in `docs/findings_for_pk.md`.

**Suggested order:**
1. Joe takes the decisions in §2.
2. Then fold §1, amended by them.

Session B can start before the fold, after Joe has read the report. Nothing here mints register numbers; *candidate* marks where an item may be warranted.

## 1. Draft change list for appendix C

| Section | Change |
|---|---|
| §C.2.2 (M12a evidence) | Add T10a: TAMU's forward energy is Fraunhofer diffraction of the projected areas (E(≤Θ) and E(≤2Θ) within 0.016). The Asm4 Gaussian misplaces it, and size dispersion does not repair E(≤2Θ). Cause (ii), crystal optics, is favoured; T10b (session B) confirms it. Replace the provisional M values: TAMU −11 % (columns) and −18 % (plates) at τ 0.5–1, −22 to −30 % at τ 2–3; ice under thin liquid −16 ± 11 % (τ 1–2) and −41 ± 4 % (τ 2–3), instead of −28 ± 15 %; first liquid bin under ice −20 ± 6 %. |
| §C.2.5 "HALO use" (ii) | **Amend:** a window is exact only with one margin bin above the first cloudy bin and no extinction above the window (T4). The molecular column above makes β_w too high by up to exp(2τ_above). Add the window timings. |
| §C.2.5 / H2 | T3: δ of the `mc` wide-angle class is 0.39 at HALO; δ_w = 1 worsens δ (mean bias +0.044 against +0.035 without `tdts`). Record it as a fact; any choice is `[D34]`. |
| §C.2.6 heritage note | T15: at HALO geometry, Hu's Eq. 3 overstates A_s at a given δ_acc by 0.02–0.08 (≈ 9 % at τ 2–3), shrinking with range. `pvc` accumulated δ_acc is +0.017 high for C1 and C2. |
| §C.2.6 selection | Record step 2(a) as built. `closure_used = "none"` where C2 has no table. |
| §C.2.7 (b), rule 1 | As built: units (60 m ice blocks from each layer top, remainder merged into the last block, liquid 15 m), unit SE from per-batch unit totals, per-class judgment, orders ≥ 2 check. |
| §C.2.7 `mc` | T13 tally (`McConfig.wide_classes`, `touched`), definition as built: touched = scattered by a wide class *before* the backscattering collision. ε default 0.25 as built. |
| §C.2.9 Dep10 | T8 passed; T9 failed in 2 of 53 cases (§3 of the report); kept as coded pending decision 2.1. Add the R4 information (11.38 % under the paper form). T2: additive with `tdts`. |
| §C.3.3 flags | Bit 2 `LOBE_SCALE_PATH` as built (path-RMS Θ, ratio 3, `lobe_path_tau_min` without default). |
| §C.4.3 tests | K6 as rewritten; new acceptance and T13 tests; suite 392 + 1 skipped. |
| §C.4.5 | Mark session A done; T12 passed (no TAMU re-run in B). |
| §C.6.5 | Replace the S_MS ice and layered rows with the unit-based table (counts per cell). Add T5 (NURTURE regime) and T1 by range. Note ice_synthetic_a1_r50's sum check at 3.5 SE (chance at 81 cases). |

**§C.5.2, proposed status of each open item:**

| Item | Proposed status |
|---|---|
| `[O35]` | Sizing regenerated on blocks; to S4 |
| `[O42]` | Dep10 still open: T9 failed under its stated rule (decision 2.1) |
| `[O43]` | T10a points to crystal optics; T13 built; bit-2 threshold still open (2.2) |
| `[O45]` | T1 (`tdts` scales right, about half of `mc`'s wide class), T3 (δ_w), T4 (window); HALO decision open (2.3) |
| `[O48]` | T15 adds the HALO-geometry counterpart: Hu's relation biased by ≈ 0.06 in A_s at τ 2–3 |
| `[O33]` | T7: C2 ≈ single-scatter δ_j in ice (≤ 0.004); T11 in B |

**Candidates:** a GAP or OPEN for the `tdts` window boundary (T4), if `tdts` is ever adopted at HALO.

## 2. Decisions for Joe

**2.1 Dep10.**
- Options:
  - (a) Keep as coded.
  - (b) Adopt the paper form, judging T9 rule (ii) pooled rather than per case: 51 of 53 cases pass, and one failure is late convergence of the coded form itself. R4 then fails at 11.38 % and is reported (§C.4.0).
  - (c) Run T9 on more layered cases first (session B could add pvc-only grids at no MC cost).
- Recommendation: none. The evidence favours the paper form on consistency, but the gate's rule is Joe's.

**2.2 Bit 2 minimum τ** `[O43]`. No default was set. T6 (session B) with the T13 tally is the intended evidence.

**2.3 `tdts` at HALO.**
- T1: footprint scaling right, level about half of `mc`'s wide class.
- T4: a window needs a margin bin and a treatment of the column above.
- T5: windows of about 10 bins for single liquid, 135–335 under ice.
- T2: improves mean |bias| by about 0.5 points either way.

**2.4 δ_w** (H2). T3 measured 0.39. Adopting it would be `[D34]` tuning unless justified independently.

**2.5 T13 classes for session B — decided (Joe, 2026-12-04): the liquid class is the wide class.** Its lobe is Θ ≈ 21 mrad (8 µm droplets), against 3.4–8.5 mrad for 20–50 µm ice, so `touched` isolates ice-lobe light that met droplets, which is the mechanism of §C.2.2. Cases without liquid run with the tally off. The session B prompt is `lidar_ms_m12c_B_prompt.md`.

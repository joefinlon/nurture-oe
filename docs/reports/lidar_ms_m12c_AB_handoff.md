# Handoff: `lidar_ms` M12c sessions A and B → Project Knowledge fold

Claude Code, 2026-12-05. This is for the Project-attached Claude Chat session that folds both M12c sessions into appendix C (and into `index.md` §11 where Joe approves).

**Branch:** `claude/lidar-ms-m12c-b`. It holds all of session A (`claude/lidar-ms-m12c-a`) plus session B, and is pushed but not merged.

**Replaces:** `lidar_ms_m12c_A_handoff.md` for the fold. Where they differ, this file wins. §3 lists each difference.

**Evidence:**
- `lidar_ms_m12c_A.md` and `lidar_ms_m12c_B.md` (reports);
- `lidar_ms_m12c_t12.md` and `lidar_ms_m12c_b_t6.md` (tables);
- `lidar_ms_m12c_sms_b.md` (S_MS, superseding `lidar_ms_m12c_sms.md`);
- the entries dated 2026-12-04 and 2026-12-05 in `docs/findings_for_pk.md`.

**Suggested order:**
1. Joe takes the decisions in §2.
2. Then fold §1, amended by them.

Nothing here mints register numbers; *candidate* marks where an item may be warranted. All case values are test values `[D32]`.

## 1. Draft change list for appendix C

| Section | Change |
|---|---|
| §C.2.2 (evidence on the forward lobe) | **Cause of the TAMU `pvc` deficit: dispersion of lobe widths** (T10b, x = 1.78), not crystal optics. T10a stays as a fact: TAMU's forward energy is Fraunhofer diffraction of the projected areas, and Asm4's single Gaussian misplaces it. **Mechanism in mixed bins confirmed with TAMU ice** (T6 + T13): `pvc` gets the narrow-only ice light right (within 0.3–3.5 points) and recovers 0.50–0.90 of the liquid-touched light (`tdts` 0.62–1.01). **New, ice under liquid:** `pvc`'s ice signal under liquid falls to 0.5–0.6 of its liquid-free signal × e^(−2τ_liq) at ice τ 2–3, for any τ_liq ≥ 0.3 and any ice optics. `mc` shows plain attenuation. So it is a `pvc` property (single scattered population, untested), and `tdts` does not help. **Provisional M:** replace with the step-4 restatement of session B (§1.1 below). |
| §C.2.5 "HALO use" (ii) | (A) A window is exact only with one margin bin above the first cloudy bin and no extinction above the window (T4). Add the window timings. (B) T6: `tdts` helps ice in mixed bins by 2–11 points and not ice under liquid. |
| §C.2.5 / H2 | (A) T3: δ of the `mc` wide-angle class is 0.39 at HALO; δ_w = 1 worsens δ. A fact only; any choice is `[D34]`. |
| §C.2.6 heritage note | (A) T15: Hu's Eq. 3 overstates A_s at a given δ_acc by 0.02–0.08 at HALO geometry. `pvc` accumulated δ_acc is +0.017 high for C1 and C2. |
| §C.2.6 selection | (A) Step 2(a) as built; `closure_used = "none"` where C2 has no table. (B) T7 with the backscatter split: C2 δ is within 0.004 of `mc` in single-layer TAMU ice (2536 bins), δ_j within 0.009. C2 is confirmed as the default. |
| §C.2.7 (b), rule 1 | (A) Units as built: 60 m ice blocks from each layer top, 15 m liquid, unit SE from per-batch unit totals, orders ≥ 2 check. (B) The session-B runs used them throughout: 32 runs, 15.5 h at 12 workers. |
| §C.2.7 `mc` | (A) T13 tally as built: touched means scattered by a wide class *before* the backscattering collision; ε default 0.25. (B) The liquid class is the wide class (Joe). Use T13 on the ice collision class and compare the touched remainder within the backscatter class: in the last-collision split, the touched share also holds liquid-backscattered light forward-scattered by ice on return. The runner recomputes cached levels that lack a tally into `_x<tags>.npz`; 258 such levels are bit-identical. |
| §C.2.9 Dep10 | (A) T8 passed. T9 failed in 2 of 53 cases, so the coded form is kept. R4 is 11.38 % under the paper form. T2: additive with `tdts`. (B) T9 passes in all 9 judged T6 cases (report only; 60 of 62 judged over A and B). |
| §C.3.3 flags | (A) Bit 2 `LOBE_SCALE_PATH` as built; `lobe_path_tau_min` has no default. (B) T6 evidence on thresholds (§2.1). |
| §C.4.3 tests | Suite 394 passed + 1 skipped: A's 392, plus `test_mcrun_cache.py` (2). |
| §C.4.5 | Mark sessions A and B done: T12 passed; T6, T10b and T11 run; all 18 TAMU cases re-run with the backscatter split (Joe's addition); T9 added on T6 (Joe's addition). |
| §C.6.5 | (A) T5, T1 by range, the sum-check note. (B) Replace the S_MS table with `lidar_ms_m12c_sms_b.md`, including the pooled rows. TAMU rows now use the backscatter split. Add T11: HSRL β_p is within 3 % of single scattering to τ 3 in ice; η_p ≈ η_m (1.2 to 7.6). |

### 1.1 Provisional M (§C.2.2), as restated in session B step 4

`pvc` / `mc` − 1 on units at HALO geometry:

| Regime | τ 0.5–1 | τ 1–2 | τ 2–3 |
|---|---|---|---|
| TAMU ice, all habits | −7 % | −11 % | −19 to −24 % |
| Ice under liquid, any τ_liq ≥ 0.3 | −14 % | −25 ± 13 % | −34 ± 13 % |
| Ice in mixed bins (TAMU) | −7 to −10 % (τ ≤ 2) | | −15 % |
| Liquid in mixed bins | −3 to −15 % | | |

- **TAMU ice:** size matters more than habit. At a = 20 µm it is −18 to −33 % at τ 1–3; at a = 50 µm it is no worse than −6.4 %. Size M per a.
- **Liquid over ice:** within ±1.2 %.
- **First liquid bins under ice:** −20 to −25 %.
- **HSRL β_p rows:** ≤ 3 %.

**§C.5.2, proposed status:**

| Item | Proposed status |
|---|---|
| `[O33]` | **Answered for single-layer ice at HALO:** β_p ≤ 3 % (T11); C2 δ ≤ 0.004 (T7). Liquid and layered cases are open |
| `[O35]` | Sizing regenerated with session-B rows and pooled candidates; to S4 |
| `[O42]` | Dep10 open: T9 now passes in 60 of 62 judged cases (§2.4) |
| `[O43]` | T13 built and used. Cause: dispersion (T10b), plus `pvc`'s loss under liquid (T6). Bit-2 threshold open (§2.1) |
| `[O45]` | `tdts` at HALO still open. T6 adds mixed-bin gains and no gain under liquid |
| `[O48]` | T15 (A) |

**Candidates:**
- an OPEN for `pvc`'s loss of ice signal under liquid (T6), with its cause, as a structural limit of single-population `pvc`;
- a GAP or OPEN for the `tdts` window boundary (T4), if `tdts` is ever adopted at HALO.

## 2. Decisions for Joe

**2.1 Bit 2 minimum τ** (`[O43]`). Evidence (T6, test values):
- 0.01–0.1 flags every ice unit under liquid (−20 to −33 %) and every mixed-bin unit, and never a liquid-over-ice or ice-over-liquid unit (≤ ±3 %).
- 0.3 misses ice under τ_liq 0.30 (−28 to −32 %).
- 1 flags only the deepest units.

The cases are few (one per configuration), so choosing a value from them is a judgment, not a fit.

**2.2 Multi-population (or multi-width) `pvc`.**
- T6: `pvc` loses ice signal under liquid of any τ ≥ 0.3.
- T10b: a spread of lobe widths drives the TAMU deficit.
- Both point at `pvc` carrying one scattered population with one width. This is beyond Dep1–Dep11.
- Options:
  - (a) accept and carry it in M;
  - (b) commission a design note;
  - (c) first check the ice-under-liquid behaviour against Hogan's C code (`legacy/multiscatter-1.2.11/`) to rule out a port issue. This is cheap and needs no new Monte Carlo.
- Recommendation: (c) before (b). The T6 ratio test (`pvc` with/without liquid, `single` = 1.0000 exactly) can be re-run against the C code directly.

**2.3 M terms or corrections.** The S_MS mean biases (−7 to −34 %) are systematic and range-correlated.
- As M: correlated blocks over ice rows (below liquid in particular).
- As corrections in F(x): `[D34]`.

**2.4 Dep10.**
- (a) Keep the coded form.
- (b) Adopt the paper form: T9 passes in 60 of 62 judged cases (B: 9 judged, all pass; mix_1to10 has no gap and is not judged), and R4 then fails at 11.38 % and is reported (§C.4.0).
- Recommendation: none; the gate's rule is Joe's.

**2.5 `tdts` at HALO** (A §2.3, plus T6). It helps ice in mixed bins and does nothing under liquid. With TAMU ice it runs (ωg ≥ ½); with synthetic ice it refuses.

**2.6 Unchanged from A:** δ_w (H2), the `tdts` window design, any lobe width or energy (now also informed by T10b).

## 3. What supersedes `lidar_ms_m12c_A_handoff.md`

| A's handoff said | Now |
|---|---|
| §C.2.2: "Cause (ii), crystal optics, is favoured; T10b (session B) confirms it." | T10b finds dispersion (x = 1.78). T10a's diffraction fact stands; its causal reading does not. |
| §C.2.2 provisional M: TAMU −11 % columns, −18 % plates at τ 0.5–1; −22 to −30 % at τ 2–3 | Last-collision split. On the backscatter split, about −7 % for all habits and −19 to −24 %. The plate/column difference was the split. |
| Ice under thin liquid −16 ± 11 % (τ 1–2), −41 ± 4 % (τ 2–3), one case | Six cases (τ_liq 0.3–1.95, two ice optics): −25 ± 13 %, −34 ± 13 %. The cause is `pvc` itself, not missing light. |
| `[O33]`: "T11 in B" | Answered for single-layer ice (§1.1). |
| `[O43]`: "T10a points to crystal optics" | Dispersion (T10b), plus T6's under-liquid loss. |
| Suite 392 + 1 skipped | 394 + 1 skipped. |

## 4. Not done, deferred

- M12b is unchanged.
- Liquid and layered β_p (`[O33]` beyond ice) were not run with the molecular split.
- `pvc` has not been checked against Hogan's C code for ice under liquid (§2.2 (c)).

## 5. For the Claude Chat fold session

**Attach** (from `docs/reports/` unless noted; PK files are already in the Project):
1. `lidar_ms_m12c_AB_handoff.md` (this file)
2. `lidar_ms_m12c_A.md`
3. `lidar_ms_m12c_B.md`
4. `lidar_ms_m12c_sms_b.md`
5. `lidar_ms_m12c_b_t6.md`
6. `lidar_ms_m12c_t12.md`
7. `docs/findings_for_pk.md` (the entries dated 2026-12-04 and 2026-12-05 are the new ones)

**Start-up prompt:**

```
Fold lidar_ms M12c sessions A and B into Project Knowledge. Attached: the A+B fold handoff
(lidar_ms_m12c_AB_handoff.md, which supersedes the session-A handoff), both session reports, the S_MS table
(sms_b), the T6 tables, the T12 report and docs/findings_for_pk.md (new entries dated 2026-12-04 and
2026-12-05). First walk me through the decisions in handoff §2 one at a time and record my answers. Then
propose the change list of handoff §1, amended by those answers, for appendix C (and index.md §11 where I
approve new register items; you mint the numbers), as one list for approval. After I approve, write it in
one concise batch. Note handoff §3: several session-A statements are superseded by session B. Finally,
list the findings entries to mark FOLDED and draft the CLAUDE.md "Current work" update for the next phase.
```

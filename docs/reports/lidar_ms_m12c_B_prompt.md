# Start-up prompt for `lidar_ms` M12c session B

Written at the end of session A (2026-12-04). Paste the block below into a fresh Claude Code session started from branch `claude/lidar-ms-m12c-a`. Alternatively, merge that branch into `lidar-ms-build` first and start from `lidar-ms-build`; then change the first line of the prompt.

**Case values.** The T6 values below are M12a's `layered_cases()` / `mixed_cases()` values (test values), so B is directly comparable with M12a. To use other values, edit the T6 paragraph before pasting. The values that matter:
- the liquid droplet radius a (µm);
- the liquid extinction α (km⁻¹), which with τ sets the layer depth;
- the ice α, a and depth;
- the range to cloud top.

T5 found opaque liquid on 02-17 at α ≈ 16–47 km⁻¹ (segment 15:30–16:00: median 16 km⁻¹) and R ≈ 7.5–11 km.

```
Read CLAUDE.md, docs/pk_snapshot/handoff.md, appendix C §C.4.5 (T table, session B), §C.2.2 and §C.2.7, then
docs/reports/lidar_ms_m12c_A.md and lidar_ms_m12c_A_handoff.md, and the findings dated 2026-12-04. Task:
M12c session B only (CLAUDE.md "Current work", session B). Work from branch claude/lidar-ms-m12c-a: create
claude/lidar-ms-m12c-b from it. One commit per step. Joe has read the session A report.

State from session A: T12 passed (no TAMU re-run). T13 is built: McConfig.wide_classes; the campaign runner
(scripts/lidar_ms_mcrun.py) reads case["meta"]["wide_classes"] and caches touched_batches. Decided (Joe,
2026-12-04): the liquid class is the wide class; set case["meta"]["wide_classes"] to the index of the
liquid class in every case that contains liquid; cases without liquid run with the tally off. Dep10 stays
as coded (T9 failed); do not change it.

Runs follow the amended [D33]: ε pair 0.25/0.5, rule 1 and the stop rule on units (60 m ice blocks aligned
to layer tops, 15 m liquid; run_case/evaluate), orders >= 2 check, backscatter_class on, T13 tally on where
liquid is present. Seeds and caching as in M12a (scripts/lidar_ms_validation.py, lidar_ms_cases.py).

Steps:
1. T6. (a) Rebuild the M12a layered and mixed cases with TAMU 8_columns ice (a = 50 um) in place of the
   synthetic ice: lay_ice_over_liq, lay_liq_over_ice, mix_10to1, mix_1to1, mix_1to10 (all other values as in
   lidar_ms_cases.layered_cases/mixed_cases; lay_two_liquid has no ice and is skipped). (b) Extension: liquid
   (8 um, 10 km-1, 15 m bins) of tau 0.3, 1, 2 (2, 7, 13 bins: tau 0.3, 1.05, 1.95) directly over ice
   (1 km-1, a = 50 um) to tau >= 4, range to cloud top 9 km, with synthetic ice and with 8_columns ice.
   The tau 1.05 case with 8_columns is case (a) lay_liq_over_ice: build it once. The tau 1.05 synthetic case
   is M12a's lay_liq_over_ice: its cached levels lack touched_batches, so run_level recomputes them; check
   that every other tally is bit-identical to the cache. All values are test values; label them so.
   Report pvc and pvc+tdts (omega g >= 1/2 with TAMU) against mc by class on units, the narrow-only vs
   touched-by-liquid split of the ice class (the §C.2.2 mechanism), and the path flag bit 2 evaluated at
   several lobe_path_tau_min test values (report only; the threshold is Joe's decision).
2. T10b. Build the polydisperse Asm4 fixture as in T10a (scripts/lidar_ms_m12c_analyses.py t10a): one
   Gaussian lobe per TAMU size node, Theta_D = lambda/(pi a_D), a_D = sqrt(A_D/pi), half the energy,
   exponential-PSD weights N(D) C_sca of the 8_columns tables. Run mc vs pvc at a = 20 and 50 um x
   alpha = 0.3 and 1 km-1, backscatter_class on. T10a predicts a deficit near the synthetic one (crystal
   optics); report which it is.
3. T11. TAMU subset with backscatter_class: 8_columns and plate x a = 20 um x alpha = 0.3, 1, 3 km-1. Report
   particulate against molecular enhancement for beta_p rows ([O33]), and redo T7 (single-scatter delta_j
   and C2 against mc delta) with the backscatter split.
4. Regenerate the S_MS rows the new cases add or change (scripts/lidar_ms_m12c_sms.py), with unit, case and
   bin counts per tau cell.
5. Report docs/reports/lidar_ms_m12c_B.md, findings entries (one per T item), and a fold handoff covering
   sessions A and B together (Joe will fold A and B in one Claude Chat session).

Budget about 24-30 h at 12 workers. Estimate the cost per set first and say it before launching. Run long
sets in the background, rely on the run cache to resume, and keep the Mac awake. Do not change Dep10, the
bit-2 threshold, delta_wide, tdts at HALO or any tolerance. Record anything under "Decisions you do not
take" in docs/findings_for_pk.md and continue. Explain OE-relevant choices briefly. In a worktree run Python
as PYTHONPATH=src mamba run -n nurture-oe python ...; no pytest-xdist; pk_snapshot is read from the main
checkout.
```

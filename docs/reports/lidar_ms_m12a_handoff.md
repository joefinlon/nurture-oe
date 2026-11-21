# Handoff: `lidar_ms` M12a + M13 → Project Knowledge fold

Claude Code, 2026-11-21, for the Project-attached Claude Chat session that folds this work into appendix C (and `index.md` §11 where Joe approves). Branch `claude/lidar-scattering-m12a-m13-3fbb1d`, not merged.

**Read with:**
- `docs/reports/lidar_ms_validation.md` (the evidence; section numbers below refer to it);
- `docs/reports/lidar_ms_benchmark.md` (M13);
- the entries dated 2026-11-20 and 2026-11-21 in `docs/findings_for_pk.md`;
- `docs/lidar_ms_overview.md` (a summary for other readers).

**Suggested order:**
1. Joe takes the decisions in §2.
2. Then fold the change list in §1, amended by those decisions.
3. Then condense §C.4 to a build record (§C.4.7).

Nothing here mints register numbers. Where a new D/G/O item seems warranted, it is marked *candidate*.

## 1. Draft change list for appendix C

| Section | Change |
|---|---|
| §C.1, "Regime" bullet | Replace the expectation that `pvc` alone suffices at HALO with the M12a result. Wide-angle light (rule 5 class) exceeds 2 % of the τ ≤ 3 return in 34 of 48 liquid cases: all with α ≥ 30 km⁻¹; 10 km⁻¹ from 9 km; 5 km⁻¹ at 12 km. In ice it stays ≤ 3.7 %. Wording depends on decision 2.1. |
| §C.2.2 (Asm4) | Add the evidence that Asm4 fails for rough crystals at 532 nm (report §4). TAMUice2016 columns and plates put 7–13 % of their energy between 2Θ and 0.1 rad, and `pvc` is 2–4× more biased than on the Asm4-conforming fixture. Wording depends on decision 2.5. |
| §C.2.6 (closures) | Record that bit 2 never fired in the layered set and that C1 is too high (not negative) at a second layer top; bit 3 marks the liquid-under-ice failure. Wording depends on decisions 2.2 and 2.6. |
| §C.2.7 (`mc`) | (a) Name `McConfig.backscatter_class` (class of the last large-angle event) as the reference split for per-class comparisons, and note that the last-collision split misbooks air in cloud. (b) Add a table guard: angle grids are merged within 1e-9 rad, and a non-finite inverse CDF raises. Consider an acceptance check that orders ≥ 2 are populated in cloud (finding of 2026-11-21, TAMU bug). (c) Record ε pair 0.25/0.5 as the reference pair; default 0.1 unchanged unless decision 2.3 changes it. |
| §C.2.9 (departures) | Dep4: immaterial at HALO (≤ 0.33 points). Dep10: the paper version is closer to `mc` in all 53 of 81 cases where it differs. Verdict text depends on decision 2.4. |
| §C.4.5 | Mark M12a done. Keep M12b as listed. Add to M12b anything decision 2.7 defers. |
| §C.5.2 | Status per open item (table below). |
| new §C.6.5 (or §C.8) | M12a/M13 build record: case list, cap and convergence (report §1), the S_MS sizing table (§5 below), the gate timings, and commits. |
| §C.6.4 | Point to `lidar_ms_benchmark.md` for the M13 numbers. |

**§C.5.2, proposed status of each open item:**

| Item | Proposed status | Evidence |
|---|---|---|
| `[O35]` (narrowed) | Answered for HALO at first order; the S_MS table goes to S4 | report §2, §5 below |
| `[O40]` | Evidence for C2 everywhere; close if Joe adopts it (2.2) | report §5 |
| `[O41]` | Answered (bit 2 does not mark the failure); replace with a flag decision (2.6) | report §9 |
| `[O42]` | Answered: Dep4 immaterial, Dep10-as-paper closer; close on decision 2.4 | report §7 |
| `[O43]` | Answered for the ice class (≤ 4 % to τ 2); open for the droplet return in ice-rich mixtures | report §10 |
| `[O44]` | Narrowed: `yang` is worse than `table` in 31 of 32 ice cases. The descriptor is secondary to the forward-lobe issue (2.5). Still tied to `[O26]` and S1 | report §4 |
| `[O45]` | HALO part answered: wide-angle light is not negligible for dense liquid (2.1). H1/H2/`wide_coarsen` stay M12b | report §8 |
| `[O46]`, `[O47]`, `[O48]` | Unchanged | — |

## 2. Decisions for Joe (§C.4.6), with options

Each option lists what it costs. A recommendation is given only where the evidence is one-sided; none of these has been taken in code.

**2.1 `tdts` at HALO** `[OPEN O45]`, `[D24]`
- Options:
  - (a) Keep `pvc` only and carry the deficit in M.
  - (b) Use `pvc+tdts` for HALO liquid where α R ρ_fov ≳ 0.1 or α ≳ 30 km⁻¹.
  - (c) Use `pvc+tdts` always.
- Costs: Gate3 passes at `wide_coarsen` ≥ 2 on 200 bins (0.44 s; 0.17 s at 4), but a full 845-bin HALO profile costs 1.9 s even at 4 (`lidar_ms_benchmark.md`). So (b) means applying `tdts` to the cloudy segment only. M12b's verdict on `wide_coarsen` is still needed.
- Recommendation: (b) or (c), subject to Gate3. `tdts` removes most of the dense-liquid deficit (e.g. 14.7 → 6.5 %) and costs almost nothing in accuracy elsewhere.

**2.2 Closure** `[OPEN O40]`, `[D26]`
- Options:
  - (a) Keep `"auto"` (C1 for liquid-only, C2 otherwise).
  - (b) Use C2 everywhere.
- Recommendation: (b). C2 is never worse than C1 by more than 0.003 in mean, is much better under ice (+0.018 vs +0.097) and in mixtures (+0.059 vs +0.133), and removes along-track switching.

**2.3 ε_ddis default** (§C.2.7)
- Options: keep 0.1, or change it to 0.25.
- The pilot showed 0.1 is −34 % (15.6 SE) wrong in a thin slab while 0.25 is within 2 SE. The default affects only non-reference use of `mc`.
- Recommendation: 0.25.

**2.4 Dep4 / Dep10** `[OPEN O42]`
- Options:
  - Keep Dep4 native (the evidence is neutral).
  - For Dep10, keep the code version (native) or adopt the paper version.
- Recommendation: adopt Dep10-as-paper. It is closer in 53 of 53 cases where it differs. Adopting it changes the native formulation (a §C.2.9 amendment) and the frozen native regressions, which would need re-freezing on Joe's approval.

**2.5 Ice forward lobe (Asm4)** `[OPEN O44]`, `[D34]`
- Options:
  - (a) Inflate M for ice rows by habit (report §2 table).
  - (b) A two-component forward lobe (diffraction + refraction): a departure beyond Dep1–Dep11, so a design question for a Chat session.
  - (c) An effective lobe derived from each table by a stated rule (e.g. energy within a fixed angle), not fitted to `mc`.
  - (d) Defer to S1, where the lidar LUT is designed.
- Note: fitting the lobe to `mc` is ruled out by D34.
- Recommendation: (a) now, with (b)/(c) as a design item for S1.

**2.6 Narrow lobe under wide lobe** (ice under liquid; liquid in ice-rich mixtures) `[OPEN O41]`, `[OPEN O43]`
- Options:
  - (a) A new flag bit for a class with a narrower lobe lying below a class with a wider lobe in view.
  - (b) A large M term for such rows.
  - (c) Both.
- The deficit is −33 to −46 % at τ 2–3 with no flag. A new flag bit would be a schema change (bits 0–7 of the uint16 `flags` field are in use).
- Recommendation: (c).

**2.7 Unconverged ice bins** (§C.2.7, `[D33]`)
- Options:
  - (a) Accept 15–23 % unconverged ice bins as is.
  - (b) Implement the n-tuple local estimate (§C.4.6).
  - (c) Raise the cap about 10× for ice (≈ 2–3 days of compute at 12 workers).
  - (d) Accept 60 m blocks as the ice reference resolution (a rule-1 change).
- Recommendation: (d) for M12a's purpose (sizing M), with (b) only if 15 m ice references are needed later.

**2.8 Candidate register items** (Joe decides whether they become register entries; no numbers minted):
- an OPEN candidate on the ice forward lobe (2.5);
- an OPEN candidate on narrow-under-wide lobes (2.6);
- a possible amendment to `[D24]` (2.1).

## 3. Changes beyond the commissioned specification (built, tested, for ratification)

- **`McConfig.backscatter_class`** (Joe's option (b), 2026-11-20). An extra `mc` tally keyed by the class of the last large-angle event. Bit-identical existing tallies; 7 tests in `tests/lidar_ms/test_mc_backscatter_class.py`. About 30 % more run time when on.
- **`pvc.variants(dep4=..., dep10=...)`.** A private context manager for the Dep4-as-coded and Dep10-as-paper variants. Not in `SolverConfig`; the default is bit-identical (tests).
- **`mc` table guard** (commit 2d6a26b). `cumulative_sphere_integral` gives 0 on zero-width intervals; `inverse_cdf` raises on non-finite output. The campaign case builder merges angle grids within 1e-9 rad. Two tests.
- **Report-level choices:**
  - per-class rows of a class absent from the bin (delayed light) are excluded;
  - `pvc+tdts` is skipped where ω g < 1/2;
  - 60 m blocks are added (Joe's request).

## 4. Limits of the evidence

- **Capped cases.** 24 of 81 cases reached the cap (all with ice). Their τ 2–3 ice statistics rest on 15–101 bins per table.
- **Wall times.** They are not comparable across all cases. The two TAMU 8_columns α = 0.3 cases ran at 6 workers under shared load. The cap counts cached level seconds, so the worker count affects where a capped case stops. Two time-capped 6-worker cases were discarded for that reason (`cache_dir/lidar_ms_validation/discarded_6workers/`).
- **Invalid first TAMU pass.** It was discarded (NaN inverse CDF; finding of 2026-11-21). Orphaned summaries remain in the cache under old keys.
- **Test configuration, not facts.**
  - Ice: exponential PSD in D_max (μ = 0), a = √(⟨A⟩/π), Rough050, 0.53 µm for 532 nm `[GAP G20]`.
  - Synthetic ice: δ_π = 0.4.
  - Mixed set: 8/50 µm, total 10 km⁻¹.
  - Liquid: Mie m = 1.334, v_eff = 0.1.
  - Two liquid layers 300 m apart.
  - HALO geometry `[GAP G25]`.
- **Not tested:** horizontal inhomogeneity, off-nadir pointing (`[OPEN O46]`), anything spaceborne (M12b), Hu et al. (2006) (`[GAP G29]`).

## 5. First S_MS sizing for β rows at HALO (for S4)

`pvc` native / `mc` − 1, in %, as mean (s.d.) over converged bins, by one-way τ. Systematic, not random: treat as a correlated M term.

| Regime | τ 0–0.5 | τ 0.5–1 | τ 1–2 | τ 2–3 |
|---|---|---|---|---|
| Liquid, single layer | −1.1 (1.5) | −2.3 (3.2) | −7.5 (5.2) | −13.5 (6.2) |
| Ice, Asm4-like (synthetic) | −1.3 (0.9) | −3.5 (1.7) | −4.8 (2.9) | −10.1 (4.1) |
| Ice, TAMU columns | −3.5 (2.9) | −11 (6) | −13 (10) | −17 to −21 (13) |
| Ice, TAMU plates | −7.7 (4.5) | −18.4 (7.1) | −17.7 (8.5) | −24.4 (8.1) |
| Liquid in mixed-phase bins | −4.2 (2.4) | −7.3 (4.4) | −9.7 (6.0) | −17.4 (4.8) |
| Ice under thin liquid | — | — | about −10 to −33 | −33 to −46 |

For δ rows, the absolute bias (closure − `mc`):

| Case | C2 | C1 |
|---|---|---|
| First liquid bin | +0.003 (max 0.016) | |
| Deeper liquid | +0.037 (max 0.08) | +0.043 |
| Liquid in mixtures | +0.059 | |
| Ice, synthetic | +0.006 | |
| Ice, TAMU columns | +0.02–0.03 | |
| Ice, TAMU plates | +0.05 | |

In liquid the β bias also depends on geometry (report §3), so an S4 parametrization needs α R ρ_fov and a, not τ alone.

## 6. Code state

| Commit | Step |
|---|---|
| 59a36fc | Step 1: rule-5 tally, P5, X10, K5/K5b, scalar δ NaN, family-wise rule |
| c2bcaf6 | Step 2: kick-off prints |
| 6760f2a | Step 3: ε pilot, timing, case builders, cached runner |
| c4aa45e | Step R: TAMUice2016 reader, bulk ice tables |
| d714b1b | Step 4: liquid stage 1, Dep variants hook, report generator |
| aeb7322 | Backscatter-class tally (Joe's option (b)) |
| 2d6a26b | `mc` table guard, angle-grid merge (TAMU fix) |
| cf0e51c | Step 5: ice/layered/mixed runs analysed, validation report, this handoff, findings, overview |
| (next commit) | Step 6: M13 benchmark and report; this table |

- **Tests:** `pytest tests/lidar_ms -m "slow or not slow"` → 333 passed, 1 skipped (P4, reported in M12b), 61 s. `tests/test_tamuice2016.py` → 8 passed.
- **Branches.** `claude/lidar-scattering-m12a-m13-3fbb1d` is based on `lidar-ms-build` and not merged. The scratch branch `claude/mc-backscatter-class` (scratchpad worktree `bkcls`) is fully cherry-picked into it and can be deleted.

## 7. Asks for Joe

1. Take the decisions in §2. They can go into the Chat session.
2. Refresh `docs/pk_snapshot/` after the fold. The main checkout has it; worktrees do not.
3. Update the "Current work" section of `CLAUDE.md`:
   - M12a and M13 done;
   - the M12b scope plus whatever §2 defers;
   - any adopted decisions (e.g. C2 everywhere, Dep10-as-paper, ε default, `tdts` at HALO) as implementation tasks for a later Code session.
4. Decide whether to merge the branch into `lidar-ms-build` (or `main`).

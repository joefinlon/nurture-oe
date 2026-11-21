# `lidar_ms` M13 — performance gates

Claude Code, 2026-11-21. These are the gates of appendix C §C.4.4, timed by `scripts/lidar_ms_benchmark.py`; the raw numbers are in `lidar_ms_benchmark.json`.

**Machine.**
- Apple M5 Pro, 18 cores, 24 GB, macOS 26.7.1 (arm64).
- Python 3.12.15, NumPy 2.5.4, SciPy 1.18.1, `lidar_ms` 0.1.0.
- Run on an idle machine, after the M12a campaign had finished.

**Method.**
- Each timing is the median of repeats after one warm-up. Gate1 has 5 repeats, Gate2 and Gate3 have 3.
- **Profiles.** HALO geometry `[GAP G25]` with 15 m bins and four classes: liquid `droplet`, ice `yang`, other `isotropic`, and molecular. The cloud is ice (1 km⁻¹, 50 µm) over liquid (20 km⁻¹, 8 µm), with test values.
- **Gates 1 and 3.**
  - Timed on the literal case: 200 bins, all cloudy.
  - Also timed on 845 bins of which 200 are cloudy, i.e. the length of a HALO profile.
  - 300 random tangents in α, a_eq, β and δ of every class.
  - Closure C1 (`hu`), so the closure cost is included.
- **Gate4.** Polarized `mc` with ε = 0.25 and all 18 workers, on two M12a cases: liq_a30_r8_R9km and lay_ice_over_liq.

## Results

| Gate | Case | Limit | Measured (literal case) | Verdict | 845-bin profile |
|---|---|---|---|---|---|
| Gate1 | `jvp`, `pvc`, 200 bins × 300 tangents | 0.5 s per profile | **0.045 s** | pass (11× margin) | 0.18 s |
| Gate2 | `simulate`, `pvc`, 3,600 × 845 | 5 s | **1.19 s** | pass (4× margin) | — |
| Gate3 | `jvp`, `pvc+tdts`, 200 bins × 300 tangents, `wide_coarsen` = 1 | 0.5 s per profile | 1.47 s | over the limit | 29.2 s |
| | `wide_coarsen` = 2 | | **0.44 s** | pass (12 % margin) | 7.1 s |
| | `wide_coarsen` = 4 | | **0.17 s** | pass (3× margin) | 1.9 s |
| Gate4 | `mc`, 1e7 packets, polarized, 18 cores | 2 h | **8.1 s** (liquid), 6.0 s (layered) | pass | — |

The build-time proxies of §C.6.4 were 0.036 s, 1.07 s and 1.45/0.39/0.13 s. The M13 numbers are 1–28 % slower, plausibly because of the closure and the four-class profile.

## Verdicts

- **Gate1, Gate2, Gate4: pass.** NumPy and SciPy suffice for `pvc` in $F(\mathbf{x})$ and for its Jacobian `[DECISION D28]`. Gate4 passes by a factor of about 900. M12a's reference runs took up to 2e9 packets per ε run, about 30 min each at 12 workers, because rule 1 asks for a 1 % SE in thin bins, not because of the gate.
- **Gate3: pass with `wide_coarsen` ≥ 2 (provisional).** As §C.4.4 allows, `wide_coarsen` ≤ 4 is the first remedy, and it is enough. The verdict stays provisional until M12b has judged the accuracy of `wide_coarsen` 2 and 4 against 1 (§C.4.5).
- **Gate3 caveat for HALO, which bears on decision 2.1 of `lidar_ms_m12a_handoff.md`.**
  - The gate is defined on 200 bins. A full HALO profile of 845 bins costs 1.9 s even at `wide_coarsen` = 4, about 11× the 200-bin time, because the `tdts` cost grows faster than linearly with bin count.
  - If `tdts` were switched on at HALO for dense liquid (M12a report §8), it would be applied to the cloudy segment only, or it would need a coarser grid or a compiled kernel.
  - A compiled kernel needs Joe's approval `[DECISION D28]`. No gate has failed, so nothing is proposed here.

# lidar_ms M12a — ε pilot, timing and campaign estimate (step 3)

Appendix C §C.2.7 rule 2 (`[D33]`). Produced by `scripts/lidar_ms_validation.py pilot | timing | estimate`
on 2026-11-20 (Apple M5 Pro, 18 cores). Raw numbers: `lidar_ms_validation_{pilot,timing,estimate}.json`;
cached Monte Carlo levels under `<cache_dir>/lidar_ms_validation/runs/`. The library default
`epsilon_ddis = 0.1` is unchanged.

## Cases

- **HALO liquid**: 30 km⁻¹, $a_{eq}$ = 8 µm (Mie, $v_{eff}$ 0.1, size-parameter step 0.02), cloud top at
  9 km range, 15 m bins to one-way τ = 4.05, constant molecular extinction 1.04×10⁻⁵ m⁻¹. Polarized,
  4×10⁷ packets per run, two seeds per ε, 16 workers. 7 evaluated bins (in cloud, τ ≤ 3).
- **X8 slab**: `halo_thin_slab` on the Gaussian-lobe fixture (2 % isotropic, the rest absorbed). Scalar,
  2×10⁸ packets per run, two seeds per ε. The truth is the A5 integral: the order-2/order-1 ratio per slab
  bin rises from 0.07 % to 2.2 %.

**Evaluated bins.** Rule 1 is applied to *in-cloud* bins with one-way τ ≤ 3 at the bin centre. Clear-air
bins above the cloud are single scattering only; at 15 m their molecular τ is 1.6×10⁻⁴, so a 1 % SE there
would cost about 10³ times the packets of a cloud bin, for no multiple-scattering information. This reading
is to be confirmed by Joe.

## Results

| ε | s per run (HALO) | max rel. SE of β̂ (HALO) | max SE of δ (HALO) | spike max (HALO) | packets for rule 1(a) (HALO) | figure of merit 1/(SE²·t) | slab: median SE of order-2 ratio | slab: worst \|bias\|/SE |
|---|---|---|---|---|---|---|---|---|
| 0.10 | 29.4 | 0.68 % | 0.0026 | 0.0014 | 3.0×10⁷ | 746 | 11.4 % | **15.6** |
| 0.25 | 26.1 | 0.54 % | 0.0021 | 0.0007 | 1.9×10⁷ | **1309** | 7.9 % | 2.1 |
| 0.50 | 21.3 | 0.64 % | 0.0023 | 0.0022 | 2.5×10⁷ | 1136 | 5.6 % | 1.9 |
| 0.75 | 17.1 | 1.38 % | 0.0052 | 0.0072 | 1.2×10⁸ | 306 | 4.5 % | 2.1 |

Mean of two seeds. At 4×10⁷ packets every ε except 0.75 meets rule 1(a) and 1(b) in all 7 HALO bins
(0.75: 6 of 7).

- **Rule 1(c), rule 3.** Every pair of ε values agrees, with different seeds, in both cases: β̂ and δ per bin,
  and the τ ≤ 3 sum. The worst bin is at 0.45–0.78 of t*. The ε = 0.1 slab run nevertheless has one bin
  15.6 batch SEs from the A5 truth (bin 2, −34 %). This is the heavy-tailed return-lobe error of §C.6.2,
  which batch SEs understate. Rule 1(c) catches it only if the other run of the pair is accurate.
- **Deep-bin thinning.** The predicted SE growth $(1-\varepsilon)^{-n/2}$ is not seen at τ ≤ 3 in the HALO
  case. Fitted $n_{eff}$ from SE(ε)/SE(0.1) is −3 to 1.6, and the ε = 0.75 penalty is uniform with depth: it
  is weight variance, not thinning.
- **Timing.** `halo_liquid` polarized at ε = 0.5, 2×10⁷ packets:

  | workers | s | packets/s |
  |---|---|---|
  | 8 | 13.5 | 1.49×10⁶ |
  | 12 | 11.0 | 1.82×10⁶ |
  | 16 | 11.1 | 1.81×10⁶ |

  Throughput saturates at 12 workers. The event-class tally of step 1 is included.

## Verdict

**Use the pair ε = 0.25 and 0.5** (a factor of two apart, as rule 1(c) asks):
- They are the two most efficient values on the HALO case.
- Both are unbiased against A5 on the slab, within about 2 SE.
- ε = 0.1 is ruled out as the reference value by the slab: a 15-SE error that its own batch SEs do not show.
- ε = 0.75 costs about 4× the packets of 0.25 for the same β̂ precision.

## Campaign estimate

The estimate probes every case at both ε with 4×10⁶ packets. It scales the worst evaluated bin's SE to rule
1(a), then doubles from 1.6×10⁷ pooled packets until rule 1(a) holds, capped at 2×10⁹ packets or 30 min per
run. It is a **lower bound**: SEs at 4×10⁶ packets understate heavy tails.

| set | cases | est. time at 16 workers | at the cap |
|---|---|---|---|
| liquid, stage 1 | 18 | 0.85 h | none |
| ice, synthetic | 9 | 3.9 h | 6 (all a = 150 µm; a = 50 µm at 1 and 3 km⁻¹; a = 20 µm at 1 km⁻¹) |
| ice, TAMUice2016 (a = 20, 50 µm; assumed to cost as synthetic) | 6 | 2.4 h | about 3 |
| layered | 3 | 1.5 h | ice over liquid, liquid over ice |
| mixed | 3 | 0.45 h | none |
| **total** | 39 | **≈ 9.0 h** (12 workers: 8.9 h; 8 workers: 10.9 h) | |

Stage 2 of the liquid set, if needed, adds about 2 h.

**Why ice hits the cap.** The ice bins are 15 m deep at 0.3–3 km⁻¹, so τ per bin is 0.0045–0.045,
against 0.45 for a 30 km⁻¹ liquid bin. Rule 1(a) per 15 m bin then needs 10⁹–3×10¹⁰ packets. At the cap
those bins are reported as unconverged and excluded from the bias statistics (rule 1). The > 5 % trigger for
the n-tuple local estimate (rule 4) refers to the liquid set, which converges.

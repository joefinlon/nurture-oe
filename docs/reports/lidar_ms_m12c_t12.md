# M12c session A, step 1 — T12: TAMUice2016 reader verification (gate)

Script `scripts/lidar_ms_m12c_t12.py` → `lidar_ms_m12c_t12.json`. 2026-12-04, branch `claude/lidar-ms-m12c-a`.
Scope: the three habits of M12a (`8_columns`, `single_column`, `plate`), `Rough050`, at the native wavelength used (0.53 µm, `[GAP G20]`).
The script shares no code with `nurture_oe.ssp.tamuice2016`. It parses `isca.dat` as text, selects rows with the legacy rule (`isclose(λ, 0.532, atol=5e-3)`), and reads the P-file rows by sequential line iteration (no seek, no line index).

**Verdict: passed, no reader bug.** The M12a TAMU numbers stand, and session B does not need to re-run the 18 TAMU cases.

## (a) Spot values and internal consistency

| Check | 8_columns | single_column | plate |
|---|---|---|---|
| Reader block = raw block, all six elements, all 189 × 498 values | identical | identical | identical |
| isca columns (D, V, A, Q_ext, ω, g), angle header | identical | identical | identical |
| netCDF cache = fresh read | identical | identical | identical |
| Native λ, first data row | 0.53 µm, row 5103 | same | same |
| max \|g(isca) − ⟨cos θ⟩ of raw P11\|, D ≤ 100 µm | 1.4e-4 | 1.7e-4 | 2.1e-4 |
| Row-shift test, D ≤ 100 µm: mean \|Δg\| at shift −1 / 0 / +1 | 3.9e-3 / **6.1e-5** / 3.8e-3 | 8.8e-3 / **7.3e-5** / 6.6e-3 | 6.0e-3 / **6.2e-5** / 4.1e-3 |
| P22/P11 range | 0.10–1.00 | 0.19–1.00 | 0.21–1.00 |
| \|P33/P11\|, \|P44/P11\| ≤ 1 | yes | yes (1 + 2e-7) | yes (1 + 1e-7) |
| At 0°: \|P22/P11 − 1\|, \|P33 − P44\|/P11 | ≤ 3.4e-4 | ≤ 6.4e-4 | ≤ 4.0e-4 |
| At 180°: \|P33 + P22\|/P11 | 0 | 0 | 0 |
| At 180°: \|P44 + 2P22 − P11\|/P11, D > 100 µm / D ≤ 100 µm | 4e-7 / **0.14** | 5e-7 / **0.09** | 6e-7 / **0.16** |
| ∫P11 sin θ dθ (raw, trapezoid) at D = 300 µm / 1.5 mm / 10 mm | 1.994 / 1.871 / 1.023 | 1.994 / 1.944 / 1.447 | 1.992 / 1.846 / 1.025 |

The full spot table (10 sizes × 10 angles × P11, P22, P33, P43, raw ratios and physical values; C_sca = Q_ext·A·ω, A, V, g per size) is in the JSON under `a[*].spot_values` and `a[*].spot_sizes`. Two examples (8_columns): at D = 40 µm, A = 563.6 µm², Q_ext = 2.028, C_sca = 1143 µm², g = 0.7471. At D = 300 µm, A = 3.170e4 µm², C_sca = 6.354e4 µm², g = 0.7514 (isca) against 0.7507 from P11.

Reading:
- Rows are aligned. The isca `g` matches the integral of the same row's P11 to 2e-4, and a one-row shift is 50–120 times worse. This also confirms that `P11.dat` holds P11 itself and not a ratio, and that the header angles are in degrees.
- Where the forward peak is unresolved (D ≳ 0.5 mm), the table `g` falls below the isca `g` (8_columns at 10 mm: 0.51 against 0.75). This is the known `[G20]` grid limit, not the reader.
- The one identity that fails is the backscatter identity P44 = P11 − 2P22 at 180°, which holds for randomly oriented particles with a symmetry plane. It fails by up to 0.16·P11, and only for D ≤ 100 µm (the sizes computed with the numerically exact method). For D > 100 µm it holds to 5e-7. Linear-polarization lidar uses P11, P22, P33 and P12, P34 only, so this does not touch `lidar_ms`. It is recorded as a database fact (finding).

## (b) Forward peak against Fraunhofer diffraction of the projected area

For a disk of the same orientation-averaged projected area (a = √(A/π), k = 2π/λ): HWHM_Airy = 1.6163/(k a) and P11_diff(0) = k²A²/(π C_sca). Sizes from 10 µm up to where the HWHM spans ≥ 5 native steps of 0.01°:

| Habit | Sizes (D) | HWHM / HWHM_Airy | P11(0) / P11_diff(0) |
|---|---|---|---|
| 8_columns | 10–438 µm (64) | 0.944–0.950 | 1.03–1.16 |
| single_column | 10–400 µm (61) | 0.79–0.94 (falls as the aspect ratio grows) | 1.01–1.06 |
| plate | 10–375 µm (59) | 0.85–0.98 | 1.01–1.20 |

The peak heights are 0–20 % above pure diffraction. That is the expected sign, because forward-transmitted geometric light adds to the diffraction peak. The widths are 5–21 % narrower than an area-equivalent disk. That is the expected effect of non-circular projections averaged over orientation: the longest projected dimension sets a narrow core, and it narrows most for long columns. A factor-of-two or unit error (D against a, µm² against mm², radians against degrees) would show up as a ratio of 2, 4 or 57, and none appears.

Beyond ≈ 1.5 mm the HWHM is under two native steps. Both ratios then lose meaning (P11(0) is 0.2–0.9 of diffraction): this is the `[G20]` resolution limit.

*For `[O43]` (not part of the gate):* `pvc`'s lobe width Θ = λ/(πa) uses the area-equivalent radius. TAMU peaks are narrower than that disk by the factors above: by 5 % for 8_columns, and by up to about 20 % for columns and plates at the sizes that dominate the a = 20–50 µm PSDs. This enters T10a.

## (c) Bulk tables recomputed independently

Exponential PSD in D_max on the 189 native nodes, λ from a = √(⟨A⟩/π) by bisection, weights N(D)·C_sca, all six elements de-normalized (ratio × P11) and renormalized to ∫P11 sin θ = 2. The script was run with two node-weight rules: `trapezoid` (my choice) and `gradient` (`np.gradient(D)`, the campaign's rule).

| Habit, a | λ [µm⁻¹] (trap / campaign) | ω | g (table; isca-weighted) | δ_π | S [sr] | E(≤Θ) | E(≤2Θ) | E(≤0.1 rad) | campaign E(≤Θ / 2Θ / 0.1) |
|---|---|---|---|---|---|---|---|---|---|
| 8_columns, 20 µm | 0.0243 / 0.0241 | 1.000 | 0.7497; 0.7499 | 0.576 | 60.27 | 0.375 | 0.440 | 0.515 | 0.376 / 0.440 / 0.515 |
| 8_columns, 50 µm | 0.0096 / 0.0095 | 1.000 | 0.7498; 0.7508 | 0.572 | 58.57 | 0.374 | 0.437 | 0.520 | 0.376 / 0.439 / 0.521 |
| single_column, 20 µm | 0.0329 / 0.0326 | 1.000 | 0.7870; 0.7871 | 0.556 | 71.83 | 0.367 | 0.436 | 0.521 | 0.368 / 0.437 / 0.521 |
| single_column, 50 µm | 0.0104 / 0.0104 | 1.000 | 0.8013; 0.8018 | 0.532 | 83.19 | 0.352 | 0.428 | 0.528 | 0.353 / 0.429 / 0.529 |
| plate, 20 µm | 0.0278 / 0.0275 | 1.000 | 0.8515; 0.8516 | 0.486 | 165.1 | 0.364 | 0.436 | 0.544 | 0.365 / 0.437 / 0.544 |
| plate, 50 µm | 0.0102 / 0.0102 | 1.000 | 0.8789; 0.8795 | 0.408 | 236.5 | 0.365 | 0.432 | 0.559 | 0.367 / 0.434 / 0.560 |

- **With the campaign's node weights, every element agrees with `tamu_bulk` up to one scalar factor per table** of 1.0005–1.003. That factor comes from the renormalization quadrature only. This script integrates P11·sin θ with the trapezoid rule; the campaign integrates P11 linear in θ with exact sin weights (`fixtures.sphere_integral`), which is how `mc` interprets the table, so the campaign's form is the consistent one. P12 and P43 agree to 1e-9 of max P11.
- **The node-weight rule** (gradient end weights are twice the trapezoid ones) changes λ by ≈ 1 %, the forward value of the bulk P11 by ≤ 1.5 %, E(≤Θ) by ≤ 0.001, S by ≤ 0.4 sr and g by ≤ 2e-4. This is a quadrature choice of the test configuration and no bug. The smallest node (D = 2 µm) holds 1.2–3.2 % of the number concentration, and the PSD is truncated at the database's 2 µm.
- **The table `g` that `tdts` receives** (from the renormalized table) is within 7e-4 of the C_sca-weighted isca `g`.
- **E(≤x) reproduces the M12a statement:** 0.35–0.375 within Θ, 0.06–0.08 between Θ and 2Θ, and 7.6–12.7 % between 2Θ and 0.1 rad.
- **Case keys:** all 18 TAMU ice cases rebuilt now hash to the keys of the cached M12a runs (`cache_dir/lidar_ms_validation/runs/ice_<habit>_a*_r*_<key>`). The cached reference runs therefore used exactly the tables verified here.

## (d) Reader against `legacy/parse_yang_db.ipynb`

The selection rule of the legacy notebook, applied to the raw isca file, selects exactly the reader's 189 rows (0.53 µm, rows 5103–5291). The legacy de-normalization (ratio × P11) and cross-sections (C_ext = Q_ext·A, C_sca = C_ext·ω) are the reader's `denormalize` and `tamu_bulk` formulas, and the numbers above are identical.

Code differences, for Joe's review:

| Item | Legacy notebook | `nurture_oe.ssp.tamuice2016` | Effect |
|---|---|---|---|
| Wavelength selection | `np.isclose(λ, target, atol=5e-3)`, no count check | nearest native λ within 0.01 µm; asserts 396 × 189 rows, wavelength-major, size fastest; warns when the native λ ≠ the requested one | same rows at 0.532 µm; the reader refuses mixed blocks |
| Reading P-files | `pd.read_csv` of the whole 600 MB file per element per roughness | fixed-width seek to the 189 rows (byte-index fallback cached in `cache_dir`) | same numbers (equality above); ≈ 1000× less I/O |
| Roughness | stacks all three into one Dataset | one roughness per call | API only |
| Fifth element | stored and labelled `P43` ("Linear to Circular Conversion"), no sign rule | kept as `P43` (rule 3) with a README-conflict warning; `mueller_elements` returns P34 = −P43, checked against Mie | legacy users who read `P43` as P34 would flip the sign of P34 |
| Cross-sections | adds C_ext, C_sca, C_abs | not in the reader; computed in `tamu_bulk` (same formulas) | none |
| Caching | optional netCDF per habit (all roughness) | netCDF per (habit, roughness, λ) in `cache_dir`, with source files, native λ and code version | provenance |
| Paths | hard-coded (`/home/jfinlon/...`) | `config/paths.yaml` | — |
| Failure mode | prints and fills NaN on a bad file | raises | — |

No difference changes a value that M12a used.

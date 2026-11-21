# `lidar_ms` — lidar multiple-scattering model: overview (2026-11-21)

Status: milestones M0–M11 built and tested; M12a (validation at HALO geometry) complete,
`docs/reports/lidar_ms_validation.md`; M13 benchmark in `docs/reports/lidar_ms_benchmark.md`.
Specification: appendix C of Project Knowledge (`docs/pk_snapshot/`), which is authoritative. The campaign
results below await Joe's decisions and the PK fold (`docs/reports/lidar_ms_m12a_handoff.md`).

## 1. The approach in one paragraph (for remote sensing readers who know OE)

In an optimal-estimation (OE) retrieval, the forward model $F(\mathbf{x})$ maps a cloud state $\mathbf{x}$
to the measurements $\mathbf{y}$. The solver also needs the Jacobian $\mathbf{K} = \partial F/\partial\mathbf{x}$
at every iteration, and $F$'s own error must enter the error budget $\mathbf{S}_\epsilon = \mathbf{O} + \mathbf{M}$.
For a cloud lidar, single scattering (the Beer–Lambert lidar equation) is a poor $F$. Inside liquid
clouds, photons scattered a little forward on the way in and out stay in the receiver's view. That raises
the attenuated backscatter several-fold within a few optical depths, and it creates almost all of the
depolarization measured in liquid. `lidar_ms` is the lidar part of $F$ for the NURTURE → FALCON
framework. It uses a fast, deterministic, smooth approximation: the photon variance–covariance (PVC)
method of Hogan (2008), with a time-dependent two-stream term for spaceborne footprints. It returns
particulate co- and cross-polarized and molecular backscatter for each backscattering class, which is what an HSRL
measures. Derivatives for $\mathbf{K}$ come exactly from the same code by complex-step differentiation,
so no separate tangent-linear model has to be maintained. A polarized Monte Carlo model is kept beside it,
never inside the retrieval. It is the judge of the fast model's approximations, and its comparisons size the
multiple-scattering part of $\mathbf{M}$ as a function of cloud type and optical depth. Nothing in $F$ is
tuned to the Monte Carlo `[D34]`.

## 2. The approach in one paragraph (for readers who know multiple scattering)

The operator has interchangeable solvers behind one interface (`simulate`).
- **`single`** is Beer–Lambert with exact bin means.
- **`pvc`** (always on inside $F$) is a native NumPy port of Hogan's (2008) small-angle model, using the
  equivalent-medium theorem. It carries the energy, lateral variance, direction variance and covariance of
  the outgoing photon distribution, for both the combined and the "reduced" (in-view) distributions, in one
  $O(N)$ pass. Each particulate class has a Gaussian forward lobe of width $\Theta_j = \lambda/(\pi a_j)$
  holding half the scattered energy (Asm4). The receiver is a top-hat field-of-view clip.
- **Near-180° anisotropy** of the backscatter phase function is handled by per-class factors $F_j$, with
  descriptors `droplet`, `yang`, `isotropic` or a tabulated `table`.
- **`pvc+tdts`** adds the Hogan & Battaglia (2008) time-dependent two-stream term for wide-angle light
  (needed from orbit).
- **Departures** from `multiscatter` 1.2.11 are listed one by one as Dep1–Dep11, so the port can be
  checked against the C code (`compat` mode, regressed to its frozen outputs) and against the papers
  (`native` mode). Examples: molecular returns get $F = 1$ rather than the particulate factor (Dep2); class
  weighting is by backscatter (Dep3). Where the paper and the C code differ, the coangle-clip correlation
  follows the paper (Dep4), the second-Gaussian energy bookkeeping keeps the code (Dep10), and both have
  test variants that the campaign judges against `mc`.
- **Depolarization.** `pvc` is scalar, so δ comes from two closures `[D26]`.
  - **C1** follows Hu et al. (2006): it uses the accumulated single-scatter fraction and is valid for liquid only.
  - **C2** is a near-backscatter Mueller closure, consistent with PVC's coangle statistics. It assumes the
    depolarization is created at the backscattering event, at $\pi-\gamma$ (Asm8), so it covers ice and
    mixed phase.
- **Derivatives:** `jvp` takes complex-step directional derivatives through the whole operator `[D27]`.
- **Implementation:** NumPy and SciPy only, no Numba, JAX or GPU `[D28]`. The package never imports the
  rest of the framework `[D29]`.
- **The reference `mc` `[D25]`.**
  - It is a forward Monte Carlo with local estimates, a full Stokes vector and detector-directional
    importance sampling (DDIS; Buras & Mayer 2011).
  - Each contribution is tallied by apparent range, class, polarization, scattering order, and the number
    of scattering events beyond `theta_max`. The one-event class is the light `pvc` models.
  - An optional tally books light by the class of the last large-angle event (the backscatterer), so
    per-class comparisons with `pvc` and an HSRL are like for like.
  - Reference runs are accepted only under explicit rules `[D33]`: standard error, spike and family-wise
    agreement between two independent DDIS settings (ε = 0.25 and 0.5).
- **Validation and verification** are layered:
  - analytical limits (A1–A9);
  - regression against frozen C outputs (R1–R7);
  - independent Jones-vector and Lorenz–Mie checks of the polarized kernels (P1–P5);
  - the M12a campaign: `pvc` against `mc` over liquid, ice, layered and mixed clouds at HALO geometry.
- **Campaign evidence (M12a, 81 cases at HALO geometry):**
  - `pvc` is almost always low. In liquid it is −1 to −2 % at τ < 1, −7.5 % at τ 1–2 and −13.5 % at τ 2–3,
    with a range dependence through the footprint against the lobe spread and the mean free path.
  - On a synthetic ice fixture built to satisfy Asm4, `pvc` is within 5 % to τ 2. On TAMUice2016 rough
    crystals it is two to four times worse (−11 to −18 % at τ 0.5–1), because 7–13 % of their energy is
    scattered between the diffraction lobe and 0.1 rad, which Asm4 omits.
  - Wide-angle light exceeds the 2 % criterion in 34 of 48 liquid cases, so leaving `tdts` off at HALO
    needs revisiting for dense liquid.
  - C1 and C2 both overestimate δ below the first liquid bin by about 0.04; C2 is much better under ice
    and in mixtures and never materially worse.
  - The weakest regime is a narrow-lobe class under a wide-lobe one: ice beneath thin liquid is −33 to
    −46 % at τ 2–3, with no flag raised.
  - Dep10 as in the paper is closer to `mc` wherever it differs; Dep4 is immaterial.

## 3. Walk-through of the code

**Package `src/lidar_ms/`** (public API: `simulate`, `jvp`, `check_jvp` and the schemas)
- `schema.py` — Frozen dataclasses for every input and output (`Instrument`, `RangeGrid`, `OpticalProfile`,
  `NearBackscatter`, `PhaseTables`, `SolverConfig`, `McConfig`, `Returns` and the tangents), with all
  shape and value checks.
- `forward.py` — `simulate()`: validates inputs, dispatches to `single`, `pvc`, `pvc+tdts` or `mc`, applies
  the closures and flags, and assembles `Returns`.
- `single.py` — Single-scattering (Beer–Lambert) returns with exact bin-mean attenuation, the baseline every
  solver reduces to.
- `pvc.py` — The Hogan (2008) photon variance–covariance recursion (propagate, field-of-view clip, two
  Gaussians, multiple-scattering factor), plus the `variants()` hook for the Dep4 and Dep10 alternatives.
- `mixing.py` — Turns per-class optics into per-bin quantities for `pvc` (extinction-weighted lobe variance,
  lobe masks).
- `anisotropy.py` — Near-180° anisotropy factors $F_j$ for the `droplet`, `yang` and tabulated descriptors.
- `tdts.py` — The Hogan & Battaglia (2008) time-dependent two-stream solver for the wide-angle return, with
  optional coarsening of its grid (`wide_coarsen`).
- `polarization.py` — Depolarization closures C1 (Hu-type, liquid) and C2 (near-backscatter matrix), the
  automatic selection rule and the closure flags.
- `derivatives.py` — Complex-step Jacobian–vector products (`jvp`) through the whole operator, and a
  central-difference checker.
- `grid.py` — Range-bin geometry: bin widths, half-levels, regularity tests and conservative coarsening.
- `constants.py` — Fit constants, thresholds and the flag-bit table (e.g. bit 2 "C1 negative", bit 3
  "C1 under another lobe").
- `io.py` — netCDF/xarray round trip of inputs and `Returns`, with provenance and CF flag attributes (the
  only module that touches xarray).
- `compat.py` — Everything that reproduces `multiscatter` 1.2.11 exactly (its input format, its factor and
  source-width conventions), used only for regression.

**Reference Monte Carlo `src/lidar_ms/mc/`** (offline only)
- `driver.py` — Builds the sampling tables, runs packets in chunks and batches across worker processes,
  and returns tallies with batch standard errors (`run_profile`, `simulate_mc`).
- `transport.py` — Packet launch, exponential free paths, scattering with DDIS and the per-class Stokes
  split, and Russian roulette.
- `estimator.py` — Local estimate toward the receiver, field-of-view test, time of flight, and the tallies
  by order, event class and backscatter class.
- `geometry.py` — Vector algebra, scattering-plane construction and Stokes-vector rotations.
- `tables.py` — Inverse CDFs of $P_{11}$, the DDIS envelope, the layered medium and its optical-depth
  inversion, and the lobe-resolution check.
- `fixtures.py` — Analytic phase-matrix fixtures for tests: Henyey–Greenstein, Rayleigh, isotropic, and
  Gaussian forward lobes with a set δ.

**Tests `tests/lidar_ms/`**
- `test_structure.py` (ST0, ST3) — Import boundary (`lidar_ms` never imports `nurture_oe`) and the
  inventory of the frozen reference files.
- `test_schema.py` (ST1, ST2) — Schema validation and grid behaviour.
- `test_io.py` (ST4) — Lossless netCDF round trip of `Returns` and of the inputs.
- `test_single.py` (A1, R1) — Beer–Lambert, and single scattering against the C code.
- `test_pvc.py` (A2–A6, N3, R2–R5) — Analytic limits of PVC, regression against `multiscatter` 1.2.11
  in compat and native modes and against H06, and the Dep4/Dep10 variant checks.
- `test_tdts.py` (A7–A9, R6–R7, J5) — Two-stream energy budget, symmetry and spreading, regression
  against the C code, and derivatives.
- `test_anisotropy.py` (N1, N2) — Anisotropy factors against quadrature and tables.
- `test_polarization.py` (K1–K6, J4) — Closure identities, C1 on HALO liquid, C1 under ice, the frozen
  K5 regression of C2, the K5b diagnostic, and the flags.
- `test_derivatives.py` (J1–J3) — Complex-step `jvp` against `simulate` and central differences, and
  its linearity.
- `test_mc_tables.py` (X1–X4) — Sampling tables, Mie optical theorem, rotations, free paths, and the
  near-coincident-node guard.
- `test_mc_scalar.py` (X4–X10) — Scalar Monte Carlo: order 1 equals `single`, time of flight, DDIS is
  unbiased, thin-slab double scattering, the wide-field limit, and the event-class tallies.
- `test_mc_polarized.py` (P1–P4) — Polarized Monte Carlo against Rayleigh and Mie double-scattering
  quadrature and rotated polarization; P4 (Hu Table 1) is skipped until M12b.
- `test_mc_p5.py` (P5) — The polarized kernels composed along prescribed paths of orders 3–5, against
  an independent Jones-vector product.
- `test_mc_backscatter_class.py` — The backscatter-class tally: other tallies unchanged, the class split
  sums to the total, and the class physics check.
- `mie_fixture.py` — Test-only Lorenz–Mie code for droplet phase matrices `[D32]`.
- `jones_double.py` — Independent quadrature of polarized double scattering, used by P2.
- `mc_cases.py` — Shared Monte Carlo cases and the family-wise comparison rule of §C.2.7.
- `msref.py`, `conftest.py`, `make_refs.py` — Loaders and the generator of the frozen `multiscatter`
  references in `reference/`.
- `reference/` — Frozen `.in`/`.ref` files from `multiscatter` 1.2.11 (Apache-2.0, with licence) and
  `pvc_port.py`, the design-session check script.

**Campaign and benchmark scripts `scripts/`**
- `lidar_ms_validation.py` — Entry point for M12a: `kickoff`, `pilot`, `timing`, `estimate`, `run <set>`
  and `report`.
- `lidar_ms_cases.py` — Builds every campaign case: Mie droplets, synthetic and TAMUice2016 ice (with an
  exponential PSD), molecular air, layered and mixed profiles on 15 m bins.
- `lidar_ms_mcrun.py` — Cached Monte Carlo reference runs: a packet-doubling ladder, pooling, and the
  acceptance rules of `[D33]`.
- `lidar_ms_report.py` — Compares `pvc` (native, variants, alternative descriptors, `tdts`) with `mc` per
  bin, class and polarization.
- `lidar_ms_benchmark.py` — M13 timing of the four performance gates.

**Related, outside `lidar_ms`**
- `src/nurture_oe/ssp/tamuice2016.py` — Reader of the TAMUice2016 ice database (native wavelength block,
  native units, netCDF cache), used by the campaign scripts only.
- `legacy/multiscatter-1.2.11/` — Hogan's C source (reference only), the origin of the port and of the
  regression files.
- `docs/reports/lidar_ms_validation*.{md,csv}`, `docs/findings_for_pk.md` — Campaign outputs and the
  findings that return to Project Knowledge.

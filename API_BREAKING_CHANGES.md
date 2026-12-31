# Public interface and numerical contracts

WannierNLQG 1.3.0 provides the grouped task API described in
[Public API](docs/PUBLIC_API.md), the [TOML contract](docs/TEXT_INPUT.md), and
[numerical controls](docs/NUMERICAL_CONTROLS.md). Unknown or inapplicable inputs
are errors. Removed interfaces have no compatibility aliases or automatic input
conversion. Supported external file formats retain their actual adapter contracts.

## Physical and algorithm names

The Wannierization expert API uses `ExternalOverlapProjectionMatrices` and
`ProjectionRepresentationAlgorithmInfo`. Symmetrization exposes
`qualify_response_symmetry_wannier_frame`. Text TB output uses the boolean
`WannierizationOutputConfig.write_model_tb` option or `:model_tb` in
`tb_output_formats`; the shared file writer is `IO.write_wannier_tb`.
The character-reduction profile records its algorithm name, parameters and owned
implementation identity. An identity does not establish material qualification.

## Breaking changes and migration in 1.3.0

1. **Unified single-energy `KSlice` contract across all 17 K-slice tasks**:
   every K-slice task (`AHCK`, `LORK`, `LTK`, `OMK`, `BCDCK`, `BCQCK`, `SHCK`,
   `ACSHCK`, and the optical/nonlinear K-slice tasks) requires a single energy
   point (one Fermi energy or one photon energy). Passing multiple energies in
   a K-slice task raises an explicit `ArgumentError` (for example
   `INTRINSIC_HALL_KSLICE_REQUIRES_SINGLE_FERMI_ENERGY`,
   `LINEAR_OPTICAL_KSLICE_REQUIRES_SINGLE_PHOTON_ENERGY`,
   `BERRY_MULTIPOLE_KSLICE_REQUIRES_SINGLE_FERMI_ENERGY`,
   `SPIN_HALL_KSLICE_REQUIRES_SINGLE_FERMI_ENERGY`, or
   `AC_SPIN_HALL_KSLICE_REQUIRES_SINGLE_PHOTON_ENERGY`). Migrate multi-energy
   slice runs to one single-energy task per energy value or to a `BZMesh`
   integral task.
2. **Normalized `LORK` and `AHCK` output filenames**: `LORK` writes
   `linear_optical_response_{drude,quantum_metric,berry_curvature,total}.dat`
   and `model_dielectric_increment_<term>_integrand.dat` without redundant
   `_w1` suffixes, and `AHCK` writes `intrinsic_ahc_total.dat`. Update
   downstream readers that hardcoded previous `LORK` `_w1` slice filenames.
3. **Single-process Wannier construction and removed retired solver fields**:
   Wannier construction supports `:serial` and `:threads` execution only (MPI
   Wannier construction is not supported; MPI applies to response `BZMesh`/
   `KSlice` sampling). The legacy `iteration_observer` keyword and the retired
   solver fields
   `WannierizationSolverConfig.smv_fletcher_reeves_two_stage_audit_thresholds`
   and `WannierizationSolverConfig.smv_fletcher_reeves_two_stage_audit_manifest`
   are removed; supplying any of them raises `ArgumentError`.
4. **Retired mid-solve restart and periodic dump controls**:
   `initialization = "restart"`, `recovery = "export"`, and
   `num_dump_cycles > 0` are rejected at preflight on the active fast-engine
   Wannierization path (`num_dump_cycles` defaults to `0`). Only terminal
   `checkpoint_hdf5` snapshots are written after solve completion. Migrate
   existing TOML/Julia workflows by removing `restart` / `recovery = "export"`
   and keeping `num_dump_cycles = 0`.
5. **Retired star-covariant PAW gauge and legacy PAW-SCDM preparation entry**:
   `StarCovariantPAWGauge`, `wavefunction_gauge_hdf5`, and
   `prepare_paw_scdm_input_artifact` are removed. Use the supported native
   projection/Wannierization entry points (`construct_wannier_functions` with
   `ProjectabilityDisentanglementInitialization`, `PAWSCDMInitialization`, or
   `AMNInitialization`).

## Current mathematical data

Packed real-space models use schema `3.0`. Embedded and referenced Wannierization
checkpoints use `3.0` and `3.1`; referenced checkpoints require their explicit source
root. Projection-search data use `4.0`. These identifiers are independent of the
software version. Ordinary readers require the documented current contract and
complete mathematical definitions. Unsupported data are not relabeled or silently
converted. See [storage contracts](docs/STORAGE_SCHEMAS.md).

## Occupation and degeneracy

Intrinsic Hall response uses the actual zero-temperature occupation `E <= mu`.
Occupied/empty links use every nonzero floating-point energy difference directly;
no occupation grouping, group-mean energy, geometric width or threshold substitutes
for that gap. Nonfinite operations are explicit errors. AHC does not accept
`degeneracy_threshold`. The orthogonal Conventional and Projector routes and the
nonorthogonal Conventional route retain their supported model scopes.

ISC/SSC and orbital magnetization require a finite positive
`denominator_regularization`. Their smooth vertices and complementary contributions
are documented in their theory chapters. ISC/SSC reject an explicit
`degeneracy_threshold`; OM rejects `gap_tolerance`. At a zero-temperature OM Fermi
boundary, the two complete occupied-subspace limits receive equal weight. This is
not a fractional projector. Nonorthogonal Projector OM remains unsupported.

Jerk and THG reject `degeneracy_threshold`. Jerk uses the same occupation helper
as ordinary injection current, including the established zero-temperature equality
convention. Positive-temperature results near the Fermi level can differ from the
former low-temperature step approximation.

## Geometric and optical scopes

Quantum Metric defaults to internal contributions. `include_external=true` requires
the documented additional orthogonal-model operators; it is unsupported for the
nonorthogonal route. Applicable zero-width scalar-geometry tasks use their explicit
supported branch; this does not open a zero-width mode for every response.

Conventional nonorthogonal linear optics requires positive geometric regularization.
SHG requires finite positive geometry and intermediate widths. Its nonorthogonal
widths remain independent, and nonorthogonal `eta_correction=true` is unsupported.
The optional cutoff optical vertices preserve the separate roles of the bare and
regularized endpoints and generalized derivative. Other consumers retain their
existing shared-geometry prescription.

Geometric Loop Quantum Hermitian Connection is unsupported and reports an error.
Geometric Loop shift current, photon-drag shift current and shift vector retain
their supported implementations. No fallback between methods is implied.

These changes require new result identity metadata. Preserved filenames, units and
columns do not imply equality with older numerical results. Software regression,
mathematical validation and material qualification remain separate.

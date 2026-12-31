# WannierNLQG v1.3.0

Compared with public v1.2.0, this release lets you generate task-specific inputs, import ABACUS models, select Wannier bands by projectability and calculate DC and AC spin Hall conductivity. Before upgrading, split multi-energy slices into separate tasks and review the Wannier construction and checkpoint changes below.

## New features

### Discover tasks and generate inputs

- **Registry queries**: `julia --project=. scripts/wanniernlqg.jl list-tasks` and Julia's `list_tasks` show the methods, sampling choices and operators available for a task.
- **TOML templates**: Use `julia --project=. scripts/wanniernlqg.jl init input.toml --task SHC` or `init_template`. Refine the request with `--method`, `--sampling`, `--source` and `--symmetry`. The read-only `--from-model` probe inspects metadata and leaves unknown physical inputs for you to supply. Model files, companions and symmetry inputs are protected even when replacing a template is explicitly allowed.

### Nonorthogonal atomic-orbital inputs

- **ABACUS sparse CSR**: Set `source = "abacus"` for `nspin = 1`, `2` or `4`. The reader checks `STRU`, orbital shell headers (`.orb`) and the sparse operator files. Hamiltonian-and-overlap-only data (`position_r = nothing`) support Band on `KPath`. Calculations requiring position matrix elements reject missing data.
- **Shared normalization**: The Julia standard-library `LocalizedNAONormalization` pipeline handles units, orbital order and translation partners. The unified OpenMX `.scfout` binary core reads scalar `3.8` and scalar, collinear or spinor `scfout_v3`. Spinful inputs require explicit magnetic and spin-orbit declarations.
- **Memory use**: `TaskConfig` shares a `NonorthogonalLocalizedInput` read-only by default. Select `copy_model = true` for an independent copy. Compact `retain_raw = false` keeps effective operators and omits raw arrays and their per-point diagnostics.

### Projectability-disentangled Wannier functions (PDWF)

- **Initialization**: PDWF requires `initialization = "amn"` and valid external AMN or native PAW projections. Choosing `"random"` triggers `PROJECTABILITY_INPUT_PRECONDITION`.
- **Band selection**: For ordinary external EIG/MMN/AMN or native PAW projections, compute $p_{n\mathbf{k}}=\sum_j |A^{(\mathbf{k})}_{nj}|^2$ before Löwdin orthogonalization. The outer window is $O=E_{\mathrm{out}}\cap P_{\mathrm{out}}$ and the frozen window is $F=E_{\mathrm{froz}}\cup X_{\mathrm{froz}}\cup P_{\mathrm{froz}}$. Every point must satisfy $F\subseteq O$ and $|F|\le N_w\le |O|$.
- **Automatic thresholds**: `dis_proj_auto = true` selects deterministic three-class multi-Otsu thresholds in pure Julia using 256 bins, with a two-class fallback for two occupied bins. The resolved values are saved in `effective_config.toml`. Symmetry-adapted Wannier functions (SAWF) require native input and representation closure without automatic `band_block_labels` expansion.
- **Methods**: See Qiao, Pizzi, & Marzari, *npj Comput. Mater.* **9**, 208 (2023), and Souza, Marzari, & Vanderbilt, *Phys. Rev. B* **65**, 035109 (2001).

### DC and AC spin Hall conductivity

- **Independent scans**: `spin_hall_conductivity` (`SHC`/`SHCK`, `SpinHallParameters`) scans chemical potential. `ac_spin_hall_conductivity` (`ACSHC`/`ACSHCK`, `ACSpinHallParameters`) scans photon energy at fixed chemical potential with positive broadening. `read_spin_hall_result` validates table names, axes, units, dimensions and counts.
- **Operator choice**: The default `:complete_spin_velocity` requires all six operators, including the spin-weighted products with the Hamiltonian, position and their product. Choose `:defined_finite_model` only for a closed model with Hamiltonian, position and spin.
- **Magnetic symmetry**: The intrinsic `i-type` channel is $\mathcal{T}$-even and the magnetic `c-type` channel is $\mathcal{T}$-odd. At `spatial_dimension = 2`, spin polarization $\gamma=3$ remains available independently of the two spatial axes.
- **Units**: The integral reports $\hbar/2e$ times $\mathrm{S\cdot m}$ in 1D, $\mathrm{S}$ in 2D and $\mathrm{S/m}$ in 3D. For a slab, $\sigma^{\mathrm{2D}}=L_z\sigma^{\mathrm{3D}}$. The bulk conversion is $1\,(\hbar/e)(\Omega\cdot\mathrm{cm})^{-1}=200\,(\hbar/2e)\,\mathrm{S/m}$.
- **Methods**: See Qiao et al., *Phys. Rev. B* **98**, 214402 (2018), and Ryoo, Park, & Souza, *Phys. Rev. B* **99**, 235113 (2019).

### Symmetry and execution

- **Magnetic k meshes**: Symmetry handling covers 66 of 67 registered task combinations. Eligible integrals can use orbit reduction. Slices provide symmetry reports without projecting the map. Band paths are excluded.
- **Workspace reuse**: Shared `ESKernel` spectral and Fourier workspaces reduce temporary storage. Selected warmed-up scratch paths allocate no heap memory. Wannier construction also reuses symmetry workspaces and reduces intermediate storage. Adaptive cubature reuses internal buffers while preserving caller-owned copies of `nodes` by default. Changes made by a batch callback leave the internal replay coordinates intact.
- **Wannier solver**: The fast engine preserves the v1.2.0 `:strict_hold` behavior. If the Z stage reaches its iteration limit without converging, localization convergence and qualification both remain `NOT_RUN`.

## Fixes and numerical corrections

- **PAW diagnostics**: Strict band-sewing checks propagate nonfinite maxima.
- **Portable symmetry artifacts**: Qualification verifies a representation sidecar relative to the original artifact and rewrites its reference relative to the new destination.
- **Input protection**: Qualification rejects output aliases of scientific inputs and collisions between outputs, including report-only runs and explicit overwrite requests.
- **Format-1 compatibility**: Omitting optional representation and subgroup settings preserves the original artifact bytes for identical inputs and timestamp.

## Breaking changes and migration

- **Split energy scans**: All 17 energy-dependent `KSlice` quantities take exactly one energy per task. Give each map a distinct ID or use an Integral scan. `AHCK`, `BCDCK`/`BCQCK` and `SHCK` require one Fermi energy. Their errors are `INTRINSIC_HALL_KSLICE_REQUIRES_SINGLE_FERMI_ENERGY`, `BERRY_MULTIPOLE_KSLICE_REQUIRES_SINGLE_FERMI_ENERGY` and `SPIN_HALL_KSLICE_REQUIRES_SINGLE_FERMI_ENERGY`, respectively. `LORK` and `ACSHCK` require one photon energy (`LINEAR_OPTICAL_KSLICE_REQUIRES_SINGLE_PHOTON_ENERGY` and `AC_SPIN_HALL_KSLICE_REQUIRES_SINGLE_PHOTON_ENERGY`).
- **Update file readers**: `AHCK` writes `intrinsic_ahc_total.dat` with `# mu_eV=...`. Drop the `_E00001` suffix for `LORK`. Read `linear_optical_response_<term>.dat` and, at positive energy, `model_dielectric_increment_<term>_integrand.dat` with `# photon_energy_ev=...`. Multi-frequency `LOR` Integral output is unchanged. See [single-energy slices](../USER_GUIDE.md#single-energy-slices).
- **Run Wannier construction in one process**: Replace `parallel = :mpi` with `:serial` or `:threads` and remove `iteration_observer` callbacks. MPI remains available for supported response calculations.
- **Start a fresh solve**: Replace `initialization = "restart"` with `"amn"` for PDWF and supply external AMN or native projections. Other solves can also use `"random"`. Remove `restart_hdf5` and `recovery = "export"`, and set `num_dump_cycles = 0` (previously 100 by default). Terminal HDF5 checkpoints support inspection and export, without mid-solve continuation.
- **Rebuild gauge-dependent inputs**: The old `StarCovariantPAWGauge` artifact route, `wavefunction_gauge_hdf5` reads and dependent `prepare_paw_scdm_input_artifact` preparation are retired. Use supported native projections or ordinary external matrices as described in [Wannier construction](WANNIERIZATION.md).

## Scope and known limitations

Metadata probes leave numerical validation to the reader. Nonorthogonal finite-momentum responses and external metric completion remain unsupported. Spin Hall results depend on the specified operator subspace. Check basis completeness, mesh convergence and broadening for each material.

## Documentation and verification

Follow the [installation instructions](../README.md#installation-and-first-run) for the source archive. See [TOML and CLI](TEXT_INPUT.md), [localized inputs](NONORTHOGONAL_LOCALIZED.md), [spin Hall conductivity](SPIN_HALL_CONDUCTIVITY.md) and [magnetic symmetry](RESPONSE_KMESH_SYMMETRY.md). Verify the files with the [source manifest](../SOURCE_MANIFEST.tsv) and [checksums](../SHA256SUMS). Before publication the final public tree requires an independent full run of the engineering, scientific comparison, cold performance, source audit and loaded-path checks.

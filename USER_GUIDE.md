# WannierNLQG v1.3.0 User Guide

Use [CLI task templates](docs/TEXT_INPUT.md) to explore supported inputs and sampling. The package supports fixed orthogonal point-orbital inputs through `RealSpaceTBInput` and `AnalyticKInput`, finite Cartesian `KRegion` integration, and model-validated periodic response symmetry. See [native model conventions, operators and tutorials](docs/NATIVE_MODELS.md). General k-dependent bases are outside this release; file-based Wannier inputs retain their existing contracts.


[Task examples](examples/tasks/) | [Bundle examples](examples/bundles/) | [Architecture](docs/ARCHITECTURE.md) | [Documentation index](docs/README.md)

The response API separates shared model/sampling configuration from independently parameterized tasks. `TaskConfig` owns `model`, `sampling`, `tasks`, `execution`, and `output`. Every `TaskSpec` owns a unique `id`, a registered `quantity` and `method`, and its own `physics`, `numerics`, and `observable`. The 67 registered quantity/method/calculation combinations are listed in section 6 and the task tables below.

> **Scope of numerical examples.** All maintained examples use repository-owned
> synthetic inputs. The ordinary presets use 100 by 100 Integral meshes, 200 by
> 200 K-slice meshes, and 200 optical energies for Integral responses. These are
> demonstrations, not material-independent convergence recommendations. The
> automated smoke runs explicitly override the mesh to 2 by 2 (or three points
> per Band segment). Recheck every physical parameter for scientific work.

## 1. Configuration ownership and parameter reference

There is no fixed input filename. Import `WannierNLQG`, build a grouped `TaskConfig`, and call `WannierNLQG.run(config)`. Flat keywords such as `TaskConfig(fermi_energy=...)` and tuple entries in `tasks` are not part of the public API. See the [public API overview](docs/PUBLIC_API.md).

### 1.1 Shared groups

| Owner | Fields | Required values and meaning |
| --- | --- | --- |
| `TaskConfig` | `model`, `sampling`, `tasks`, `execution`, `output` | The first four are explicit. `output` defaults to `OutputOptions()`. Each run has one shared sampling object. |
| `ModelInput` | `model_file`, `real_space_operator_bundle_file`, `seedname`, `case_root` | Supply the selected model route explicitly. Packed HDF5 may be used alone; a simultaneous TB must match its paired digest. Legacy seed input applies to supported spin-current routes. Relative paths resolve from `case_root`. |
| `ModelInput` | `wannier_center_convention` | `"Convention_II"` by default; `"Convention_I"` selects centered Bloch sums. Disk storage remains Convention II. |
| `ModelInput` | `real_space_replica_policy`, `wsvec_file`, `mp_grid`, `wigner_seitz_tolerance`, `wigner_seitz_search_size` | Default policy `"auto"`; explicit `"input"` or `"minimum_distance"`. Mapping inputs default to `nothing`, tolerance to `1e-5` angstrom and search size to `3`. Materialized support is reused once; inconsistent lifecycles fail. |
| `ModelInput` | `spin_enabled`, `spin_file`, `checkpoint_file`, `spin_file_formatted` | Explicit legacy spin input. Defaults: `false`, empty paths, `false`. Do not combine legacy operator inputs with Packed HDF5. |
| `NonorthogonalLocalizedInput` | `model`, `source`, `copy_model` | Localized atomic-orbital model input (ABACUS CSR, OpenMX `.scfout`, or Julia construction). `TaskConfig` shares read-only by default (`copy_model=true` opts into an independent copy). See [NONORTHOGONAL_LOCALIZED.md](docs/NONORTHOGONAL_LOCALIZED.md). |
| `RealSpaceTBInput`, `AnalyticKInput` | `lattice`, `hamiltonian_r` / `hamiltonian`, `orbital_positions`, `operators` | Native Julia point-orbital tight-binding or analytical Hamiltonian inputs. See [NATIVE_MODELS.md](docs/NATIVE_MODELS.md). |
| `BZMesh` | `k_mesh`, `spatial_dimension` | Explicit positive 1-, 2- or 3-entry mesh for Integral responses; dimension defaults to mesh length. |
| `KRegion` | `lower`, `upper` (or `origin`, `vector_1`, `vector_2`, `vector_3`), `k_mesh` | Bounded Cartesian box or affine parallelogram/parallelepiped integration domain in inverse angstrom. See [ADAPTIVE_INTEGRATION.md](docs/ADAPTIVE_INTEGRATION.md) and [NATIVE_MODELS.md](docs/NATIVE_MODELS.md). |
| `KSlice` | `k_mesh`, `spatial_dimension`, `origin`, `vector_1`, `vector_2` | Explicit positive 2-entry mesh and an explicit plane in reciprocal fractional coordinates. Spatial dimension sets Cartesian index limits. |
| `KPath` | `nodes`, `kpoints_per_segment`, `spatial_dimension` | Task-independent connected reciprocal-space path and segment counts; at least two points per segment. Spatial dimension defaults to `3`. |
| `ExecutionOptions` | `fourier_backend`, `NKdiv`, `NKFFT` | Backend is required: `"direct"`, `"mixed"`, or `"auto"`. Factors default to `nothing`. |
| `ExecutionOptions` | `response_symmetry_file`, `response_symmetry_policy`, `response_symmetry_kmesh_mode`, `response_symmetry_report_enabled` | Defaults: `nothing`, `"strict"`, `"reduced"`, `false`. See [response symmetry](docs/RESPONSE_KMESH_SYMMETRY.md). |
| `OutputOptions` | `output_root`, `system_name`, `response_output_digits` | Defaults: empty output root and inferred system name. Omitted digits retain each output family’s original default; explicit `response_output_digits=7` through `17` is used exactly. Keep generated output outside the source package. |
| `OutputOptions` | `progress_enabled`, `progress_percent_interval`, `progress_verbosity` | Defaults: `true`, `nothing`, `"normal"`; verbosity also accepts `"quiet"` and `"diagnostic"`. `nothing` reads `WANNIERNLQG_PROGRESS_PERCENT_INTERVAL` and otherwise uses 5%; explicit values must be integers from 1 through 100. |

Direct Fourier forbids `NKdiv` and `NKFFT`. Mixed requires at least one factor; the other is inferred by exact division. If both are supplied, their componentwise product must equal `k_mesh`. Auto uses Direct without factors and tries the requested factorization with factors, subject to capability and memory checks; it never searches for new factors. Band permits only Direct.

`WannierNLQG.out` shows one Fourier summary per Integral or K-slice execution plan: task, backend, grid, local kpoints, and reduction lanes. Actual fallback reasons remain visible; Direct does not report an unused FFT workspace as zero. Use the existing `OutputOptions(progress_verbosity="diagnostic")` setting for expanded progress details. The existing `progress.jsonl` retains the complete Fourier fields, with additive display context and no schema-version change. Stage timings distinguish individual tasks from the complete task bundle; throughput is reported in `points/s`.

For multiple public tasks, the per-rank Mixed provider budget is divided across the task instances. Auto first applies the existing single-task backend-selection rule. If that selected Mixed plan cannot fit its additional multi-task provider share, the run fails preflight; adding a task does not silently change another task's selected backend to Direct. This budget covers the existing FFT provider buffers only. The raw interpolation snapshot cache is separately bounded by the current central k point, task count and requested offsets; it is not included in that provider budget. Neither budget is a total process-RSS limit.

Replica preparation occurs after model/operator input and before Fourier planning. One canonical mapping is applied to all required operators. Requested and effective policies, source hashes, support counts and mapping digest are retained in metadata. No adjacent model or wsvec filename is guessed.

### 1.2 Task identity and physical inputs

`TaskSpec(id="sc_narrow", quantity="SC", method="Conventional", ...)` defines one task instance. Its calculation family is inferred from the shared sampling: `BZMesh` selects Integral, `KSlice` selects K-slice, and `KPath` selects the K-path calculation domain. Sampling does not select the observable: the registry currently exposes `Band_Structure` as the only KPath task, while unregistered KPath response/geometry combinations fail closed. The method may be omitted only when the quantity/calculation pair has one registered method. IDs distinguish repeated instances of the same response and must be unique ignoring case; an ID starts with an ASCII letter or digit and then uses only ASCII letters, digits, underscores or hyphens. Canonical quantity names and calculation-specific short labels remain supported; use `SC` for Integral and `SCK` for K-slice, for example.

| `physics` type | Explicit physical inputs | Meaning |
| --- | --- | --- |
| `OpticalParameters` | `photon_energies`, `fermi_energy`, `temperature` | Photon energy and chemical potential in eV; electronic temperature in K. Used by `SC`/`IC`/`SSC`/`ISC`. Integral accepts a nonempty energy array; K-slice requires one energy. |
| `FiniteQOpticalParameters` | `photon_energies`, `fermi_energy`, `temperature`, `photon_momentum` | Explicit Cartesian photon momentum in inverse angstrom for `PDSC`/`PDIC`; zero is an allowed limiting case. |
| `SHGParameters` | `photon_energies`, `fermi_energy`, `temperature`, `output`, `response` | Second-harmonic generation susceptibility (`pm/V`) and conductivity (`A/V^2`); total, seven-term, or both. |
| `LinearTransportParameters` | `fermi_energies`, `temperature`, `relaxation` | DC linear transport (`LT`/`LTK`) with `SeparateRelaxation(gamma_intra_ev, gamma_inter_ev)` in eV. |
| `LinearOpticalResponseParameters` | `photon_energies`, `fermi_energy`, `temperature`, `relaxation` | Linear optical conductivity and dielectric increment (`LOR`/`LORK`) with `SeparateRelaxation`. |
| `IntrinsicHallParameters` | `fermi_energies`, `temperature` (`0.0`) | Zero-temperature intrinsic anomalous Hall conductivity (`AHC`/`AHCK`). |
| `OrbitalMagnetizationParameters` | `fermi_energies`, `temperature`, `input_semantics` | Modern orbital magnetization (`OM`/`OMK`) decomposed into `srocc`, `cmocc`, and `total`. |
| `BerryMultipoleParameters` | `fermi_energies`, `temperature`, `relaxation_time_fs`, `integral_form` | Berry-curvature dipole (`BCDC`/`BCDCK`) and quadrupole (`BCQC`/`BCQCK`) DC Hall conductivity (`:fermi_surface` or `:fermi_sea`). |
| `JerkParameters` | `photon_energies`, `fermi_energy`, `temperature` | Third-order ordered jerk current (`JC`/`JCK`). |
| `THGParameters` | `photon_energies`, `fermi_energy`, `temperature`, `formula` | Third-harmonic generation (`THG`/`THGK`) with `:regrouped`, `:unregrouped`, or `:both`. |
| `SpinHallParameters` | `fermi_energies`, `temperature`, `broadening_ev`, `input_semantics` | DC spin Hall conductivity (`SHC`/`SHCK`); `broadening_ev >= 0.0` (default `0.0`), `:complete_spin_velocity` or `:defined_finite_model`. |
| `ACSpinHallParameters` | `photon_energies`, `fermi_energy`, `temperature`, `broadening_ev`, `input_semantics` | AC spin Hall conductivity (`ACSHC`/`ACSHCK`); strictly positive `broadening_ev > 0.0`. |
| `GeometryParameters` | No optical input; conditional `fermi_energy`, `temperature`, `photon_momentum` | Explicit subspace geometry needs no dummy frequency or broadening. Occupied-band selection requires chemical potential and temperature. Momentum is only accepted for a registered method that consumes it. |
| `BandParameters` | `fermi_energy` | Explicit reference energy in eV; exported energies are `E_n - E_ref`. |

Physical inputs do not inherit hidden material defaults from another task or from environment variables. A q=0 task does not become a photon-drag calculation by adding a momentum: select the registered photon-drag quantity and its physics type. Irrelevant physical inputs fail rather than being silently ignored.

### 1.3 Numerical controls

| `numerics` type | Field | Default | Meaning |
| --- | --- | --- | --- |
| `Numerics` | `broadening`, `broadening_type` | `0.04`, `"Gaussian"` | Positive spectral width in eV and `"Gaussian"` or `"Lorentzian"` lineshape. |
| `Numerics` | `transition_window_factor` | `5.0` | Finite screening half-window factor in units of broadening; nonpositive values preserve the existing disabled-screening route. |
| `Numerics` | `denominator_regularization` | `0.001` | Finite nonnegative interband denominator regularization in eV; `SSC`/`ISC`/`OM` require a positive value. |
| `Numerics` | `gap_tolerance` | `1e-10` | Energy-gap tolerance in eV for spectral/spin-Hall/AHC denominators (rejected by `OM`). |
| `Numerics` | `degeneracy_threshold` | `0.002` | Nonnegative energy tolerance in eV; explicit values apply to non-Conventional, spin or photon-drag tasks. Other Conventional tasks, `AHC`, `JC`, `THG`, and `SHC`/`ACSHC` reject this control. |
| `Numerics` | `fs_kind`, `eta_fs_ev` | `nothing`, `nothing` | Zero-temperature Fermi-surface smearing kind (`:gaussian` / `:lorentzian`) and positive width in eV for `LT`/`LOR`/`BCDC`/`BCQC`. |
| `Numerics` | `intermediate_regularization`, `low_frequency_broadening` | task-specific | Intermediate-state regularization and low-frequency width in eV for `SHG`/`THG`. |
| `Numerics` | `finite_difference_step` | `nothing` | Positive inverse-angstrom step for an applicable derivative/loop method; resolved default is `1e-4` when needed. Supplying it to an inapplicable method fails. |
| `Numerics` | `band_window_size` | `-1` (optical) / `nothing` (geometry) | Calculation band window (`-1` = all bands) for supported optical current tasks; rejected on geometry tasks (select bands through `BandSelection` instead). |
| `Numerics` | `hermiticity_tolerance` | `1e-10` | Nonnegative eV tolerance for `maximum(abs, H(k)-H(k)')` before diagonalization. |

An omitted `numerics` group selects the corresponding numerical defaults, which are expanded in the effective configuration. They are numerical starting points, not convergence recommendations. Methods using finite differences include Projector/Geometric/Wilson methods and conventional BC/QM dipoles, quadrupoles, and Quantum Christoffel Symbol; conventional HCT does not use that step.

## 2. Independent tasks and shared execution

Use `OpticalParameters` with q=0 charge/spin-current tasks, `FiniteQOpticalParameters` with PDSC/PDIC, `GeometryParameters` with pure geometry, and `BandParameters` with the Band_Structure task. The registry validates method, calculation, physics type and observable together before execution.

Each task is compiled into a complete effective configuration. Single-task runs perform the original interpolation calculations without snapshot reuse. Multi-task runs may share execution only when their required inputs and numerical dependencies are compatible. Different frequency arrays, broadening or occupations retain their own weights and screening; a task must never prune transitions required by another. Incompatible configurations execute separately. Execution grouping is an internal optimization, not a change in a task's physical meaning.

A run shares one sampling object. It does not mix Integral, K-slice and Band sampling. Within that constraint, two copies of the same response may have different parameters, and K-slice tasks may specify their own components and band/subspace selections. The maintained independent-broadening example is [`shift_current_broadenings.jl`](examples/bundles/shift_current_broadenings.jl).

## 3. Common band-group selection

All band indices are Julia **1-based**. `BandSelection` supplies one common format for every quantity; the quantity defines the group count, roles and reduction. Put it in `FullTensor(bands=...)`, `TensorComponents(...; bands=...)`, or `KSliceSelection(component=..., bands=...)`. Omitted response groups request the total response. The numerical calculation window is independent of explicit groups.

| Common input | Meaning |
| --- | --- |
| `BandSelection()` | Total supported response, or all singleton outputs for ordinary BC/QM geometry. |
| `BandSelection(groups=[[1]])` | One explicitly selected singleton, where a target group is supported. |
| `BandSelection(groups=[[1],[2]])` | Two separate geometry targets; for SC/IC this instead specifies the ordered source and target groups. |
| `BandSelection(groups=[[1,2]])` | One geometric subspace with its existing method-specific normalization, not two singleton outputs. |
| `BandSelection(groups=[[1,2],[3,4]])` | For SC/IC, their existing spin counterparts and Jerk: external transitions from source `[1,2]` to target `[3,4]`. |
| `BandSelection(occupied_sum=:only)` | Existing ordinary BC/QM occupation-weighted sum; supply chemical potential and temperature in `GeometryParameters`. |
| `BandSelection(groups=[[1],[2]], occupied_sum=:include)` | Separate geometry outputs plus their existing full occupied-sum companion. The occupied sum is not restricted to these targets. |

For q=0 SC (Conventional, Projector, Geometric Loop and Wilson Loop), IC, the existing Conventional spin counterparts and Jerk, Integral and KSlice use the same optional two-group channel. Groups are ordered **source, target**; the reverse channel is not added implicitly. Selection filters external transitions only: all virtual intermediate states and their original denominators remain in the full model. Jerk retains only its existing positive-gap acceleration channel. Output prefactors, units and tensor order are unchanged. A total response is not a sum over only a selected pair unless that pair exhausts all active transitions.

Raw interband geometry (QHC, IBC, IQM, Zeeman interband geometry, HCT and Shift Vector) uses two groups in its existing first/second kernel order; TPP uses three ordered groups. Ordinary geometry retains its quantity-specific singleton/subspace mean, trace or other existing reduction. A common container never replaces those definitions with a generic group average. Groups must be nonempty, disjoint, duplicate-free and within the model. No raw-geometry Integral observable is introduced.

For SC/IC, `band_window_size` first determines a numerical window at each k point. A boundary cutting an existing response degeneracy group is expanded outward to include the complete group, using the unchanged response threshold. Explicit groups are never enlarged. A selected band outside the effective window is an error: increase the window or set `band_window_size=-1`. Projector/Geometric/Wilson current selection must contain complete response degeneracy groups. Conventional can retain a partial group and warns about basis dependence. Run metadata records the actual requested/effective window ranges and evaluation counts across all ranks, including repeated adaptive samples.

Jerk uses the same window and explicit-selection checks with the existing numerical-equality rule only; it still rejects `degeneracy_threshold`. Its own occupation, positive-gap, Gaussian/Lorentzian and transition-window calculation remains unchanged. See [Jerk selection](docs/THIRD_ORDER_RESPONSES.md#jerk-current).

AHC and Orbital Magnetization use one optional state group, for example `BandSelection(groups=[[1,2]])`. The original full-system occupation, complementary states and response formulas are retained; complete nonoverlapping groups add to the total, including each existing Orbital Magnetization term. A group cutting an existing spectral block is an error. AHC retains its zero-temperature restriction; Orbital Magnetization retains its existing temperature treatment. Explicitly selected outputs record `groups`; omitted groups retain total-response output. Linear Transport, Linear Optical Response, SHG and THG reject any explicit group selection. Other undefined response decompositions remain disabled. The former public selector classes and text kinds (`Transition`, `Subspace`, `BandTargets`, and related forms) are replaced by `BandSelection` and `groups`; old input is not silently reinterpreted.

## 4. Tensor component conventions

Use `TensorComponent(2,2,2)` inside `KSliceSelection`. Cartesian axes are `1:x`, `2:y`, `3:z` and restricted to the sampling's `spatial_dimension`; a spin axis is always in `1:3`.

| Quantity family | Component order | Meaning |
| --- | --- | --- |
| OM, OMK | `(a,)` | Rank-1 Cartesian orbital magnetization vector (`x`, `y`, `z`) |
| LT, LTK, LOR, LORK, AHC, AHCK | `(a,b)` | Rank-2 Cartesian conductivity / dielectric tensor |
| BC, QM, IBC, IQM | `(a,b)` | Rank-2 Cartesian geometry |
| ZIBC, ZIQM | `(a,s)` | Spatial/dipole direction and spin direction |
| SC, PDSC, SHG, Shift Vector, IC, PDIC, QHC | `(a,b,c)` | Current/output direction followed by optical/geometric directions |
| BCDC, BCDCK | `(b,c,a)` | Field-first / current-last rank-3 nonlinear DC Hall tensor `sigma[b,c;a]` |
| SHC, SHCK, ACSHC, ACSHCK | `(a,b,gamma)` | Spatial axes `a,b in 1..d` and independent spin axis `gamma in 1..3` |
| ISC, SSC | `(a,s,b,c)` | Current, spin polarization, optical directions |
| JC, JCK, THG, THGK | `(a,b,c,d)` | Rank-4 third-order current / susceptibility tensor |
| BCQC, BCQCK | `(b,c,d,a)` | Field-first / current-last rank-4 nonlinear DC Hall tensor |
| BCD, QMD | `(a,b,c)` | Rank-2 geometry differentiated along `c` |
| BCQ, QMQ | `(a,b,c,d)` | Rank-2 geometry differentiated along `c,d` |
| QCS | `(r,l,j)` | Christoffel component |
| HCT | `(b,a,d,c)` | Implementation's Hermitian-curvature order |
| TPP | `(a,b,c)` | Three ordered vertex/direction indices |

Integral current tasks return the complete tensor. K-slice tasks independently select a supported component; the execution planner separates incompatible requirements instead of forcing all tasks to use one selector.

## 5. Self-contained synthetic examples

The 67 task files expose `build_config()` without executing on import. Their physical inputs are written in each example, not hidden in `ExampleSupport`. The helper resolves repository fixtures and output locations. Direct execution uses the ordinary preset and is guarded by `PROGRAM_FILE`:

```bash
julia --project=. examples/tasks/integral/shift_current_conventional.jl
```

For an explicit **2 by 2 smoke run**:

```julia
include("examples/tasks/integral/shift_current_conventional.jl")
config = build_config(k_mesh=(2,2), output_root=mktempdir(), progress_enabled=false)
result = WannierNLQG.run(config)
```

Band smoke tests use `kpoints_per_segment=[3,3,3,3]`. Passing these checks verifies runnable interfaces, not convergence of a material response. Copy a configuration to your working directory, supply explicit scientific inputs and choose convergence parameters before production. The package supplies neither a fixed root `Input.jl` nor a cluster-specific `run.jo`; write a submission script for your site's launcher and resource policy.

The shipped examples resolve `ExampleSupport.jl` relative to their original package location. When adapting one into a separate case script, replace that helper import with `using WannierNLQG` and replace the fixture/output helper calls with your explicit case paths. Keep the package project active, for example `julia --project=/path/to/package /path/to/case/calculate.jl`. Moving an unchanged example file alone does not make its relative helper include portable.

Choose a fresh `output_root` for each run. An existing root or task metadata file causes the public run to stop rather than overwrite a previous result.

### Explicit Mixed-FFT variants

Place factorization in `ExecutionOptions` and the mesh in sampling:

```julia
sampling = BZMesh(k_mesh=(100,100), spatial_dimension=2)
execution = ExecutionOptions(fourier_backend="mixed", NKdiv=(5,5), NKFFT=(20,20))
```

For a 200 by 200 K-slice, an illustrative factorization is `NKdiv=(10,10)` and `NKFFT=(20,20)`. Acceptance depends on task capability and memory preflight. Compare Direct/Mixed output and measure resource use before adoption.

## 6. Complete task catalog and input files

“Active controls” names only the task-specific controls beyond the common model/grid/numerical/output fields. Every linked file contains the complete `TaskConfig`. Complex K-slices normally produce `*_r_<method>.dat` and `*_i_<method>.dat`; band/group-real quantities produce the labelled real file(s) described in §3.

| # | Quantity | Method | Calculation | Physical/method summary | Required inputs | Active task-specific controls | Band/tensor meaning | q, spin, and Fourier limits | Typical output | Example |
| ---: | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | Shift Current | Conventional | Integral | Length-gauge q=0 second-order charge current | `_tb.dat` | Optical/occupation/smearing controls and band window | Full rank-3 tensor; optional source/target groups | q=0; no spin; Direct example, explicit Mixed only after capability preflight | `synthetic_demo_sc_conv.dat` | [input](examples/tasks/integral/shift_current_conventional.jl) |
| 2 | Shift Current | Projector | Integral | Projector q=0 shift current | `_tb.dat` | Optical controls, band window, finite-difference/convention/degeneracy controls | Full rank-3 tensor; optional source/target groups | q=0; no spin; Direct/Mixed subject to Projector capability | `synthetic_demo_sc_proj.dat` | [input](examples/tasks/integral/shift_current_projector.jl) |
| 3 | Shift Current | Geometric Loop | Integral | Native geometric-loop q=0 formulation | `_tb.dat` | Optical controls, loop step, convention, degeneracy threshold | Full rank-3 tensor; optional source/target groups | q=0; no spin; explicit Mixed requires capability/memory preflight | `synthetic_demo_sc_geo.dat` | [input](examples/tasks/integral/shift_current_geometric_loop.jl) |
| 4 | Shift Current | Wilson Loop | Integral | Wilson-loop q=0 formulation | `_tb.dat` | Optical controls, loop step, degeneracy threshold, band window | Full rank-3 tensor; optional source/target groups | q=0; no spin; explicit Mixed requires Wilson capability | `synthetic_demo_sc_wilson.dat` | [input](examples/tasks/integral/shift_current_wilson_loop.jl) |
| 5 | Shift Current | Conventional | K-slice | Momentum-resolved conventional shift current | `_tb.dat` | One energy, occupations/smearing, slice plane | Optional source/target groups; `(a,b,c)` | q=0; no spin; Direct example, explicit Mixed preflight | `synthetic_demo_sck_{r,i}_conv.dat` | [input](examples/tasks/kslice/shift_current_conventional.jl) |
| 6 | Shift Current | Projector | K-slice | Momentum-resolved Projector shift current | `_tb.dat` | One energy, slice, projector step/convention/degeneracy controls | Optional source/target groups; `(a,b,c)` | q=0; no spin; Projector Fourier capability applies | `synthetic_demo_sck_{r,i}_proj.dat` | [input](examples/tasks/kslice/shift_current_projector.jl) |
| 7 | Shift Current | Geometric Loop | K-slice | Momentum-resolved geometric-loop shift current | `_tb.dat` | One energy, slice, loop step/convention/degeneracy controls | Optional source/target groups; `(a,b,c)` | Example is q=0; no spin; explicit Mixed preflight | `synthetic_demo_sck_{r,i}_geo.dat` | [input](examples/tasks/kslice/shift_current_geometric_loop.jl) |
| 8 | Shift Current | Wilson Loop | K-slice | Momentum-resolved Wilson-loop shift current | `_tb.dat` | One energy, slice, loop step/degeneracy controls | Optional source/target groups; `(a,b,c)` | q=0 example; no spin; Wilson Fourier capability applies | `synthetic_demo_sck_{r,i}_wilson.dat` | [input](examples/tasks/kslice/shift_current_wilson_loop.jl) |
| 9 | Quantum Hermitian Connection | Conventional | K-slice | Conventional QHC geometric tensor | `_tb.dat` | Slice plane and denominator/numerical controls | Pair/subspaces; `(a,b,c)` | q=0 example; no spin; explicit Mixed preflight | `synthetic_demo_qhck_{r,i}_conv.dat` | [input](examples/tasks/kslice/quantum_hermitian_connection_conventional.jl) |
| 10 | Quantum Hermitian Connection | Projector | K-slice | Projector QHC | `_tb.dat` | Slice, step, convention, degeneracy threshold | Pair/subspaces; `(a,b,c)` | q=0; no spin; Projector capability applies | `synthetic_demo_qhck_{r,i}_proj.dat` | [input](examples/tasks/kslice/quantum_hermitian_connection_projector.jl) |
| 11 | Quantum Hermitian Connection | Wilson Loop | K-slice | Wilson-loop QHC | `_tb.dat` | Slice, loop step, degeneracy threshold | Pair/subspaces; `(a,b,c)` | **Finite q forbidden**; no spin; Wilson capability applies | `synthetic_demo_qhck_{r,i}_wilson.dat` | [input](examples/tasks/kslice/quantum_hermitian_connection_wilson_loop.jl) |
| 12 | Hermitian Curvature Tensor | Conventional | K-slice | Inter-subspace Hermitian-curvature tensor | `_tb.dat` | Slice and high-order derivative/regularization controls | Two disjoint groups; `(b,a,d,c)` | q=0; no spin; High-order Fourier capability applies | `synthetic_demo_hctk_{r,i}_conv.dat` | [input](examples/tasks/kslice/hermitian_curvature_tensor_conventional.jl) |
| 13 | Berry Curvature | Conventional | K-slice | Band/subspace-resolved Berry curvature | `_tb.dat` | Slice, selected bands/subspaces | `-1`, `0`, or targets; `(a,b)` | q=0; no spin; Conventional geometry Fourier capability | `synthetic_demo_bck_<band/group>_conv.dat` plus optional sum | [input](examples/tasks/kslice/berry_curvature_conventional.jl) |
| 14 | Berry Curvature Dipole | Conventional | K-slice | First k derivative of target-group Berry curvature | `_tb.dat` | Slice, target groups, finite-difference step | One/more target groups; `(a,b,c)` | q=0; no spin; High-order capability applies | `synthetic_demo_bcdk_<group>_conv.dat` | [input](examples/tasks/kslice/berry_curvature_dipole_conventional.jl) |
| 15 | Berry Curvature Quadrupole | Conventional | K-slice | Second k derivative of target-group Berry curvature | `_tb.dat` | Slice, target groups, finite-difference step | One/more target groups; `(a,b,c,d)` | q=0; no spin; High-order capability applies | `synthetic_demo_bcqk_<group>_conv.dat` | [input](examples/tasks/kslice/berry_curvature_quadrupole_conventional.jl) |
| 16 | Quantum Metric | Conventional | K-slice | Band/subspace-resolved quantum metric | Orthogonal H/r or nonorthogonal H/S/r; full F only for orthogonal `include_external=true` | Slice and selected bands/subspaces | `-1`, `0`, or targets; `(a,b)` | q=0; no spin; Conventional geometry capability | `synthetic_demo_qmk_<band/group>_conv.dat` plus optional sum | [input](examples/tasks/kslice/quantum_metric_conventional.jl) |
| 17 | Interband Berry Curvature | Conventional | K-slice | Berry-curvature channel between two subspaces | `_tb.dat` | Slice and interband groups | Two disjoint groups; `(a,b)` | q=0; no spin; Conventional geometry capability | `synthetic_demo_ibck_conv.dat` | [input](examples/tasks/kslice/interband_berry_curvature_conventional.jl) |
| 18 | Interband Quantum Metric | Conventional | K-slice | Quantum-metric channel between two subspaces | Orthogonal H/r or nonorthogonal H/S/r; no external completion | Slice and interband groups | Two disjoint groups; `(a,b)` | q=0; no spin; Conventional geometry capability | `synthetic_demo_iqmk_conv.dat` | [input](examples/tasks/kslice/interband_quantum_metric_conventional.jl) |
| 19 | Zeeman Interband Berry Curvature | Conventional | K-slice | Spin-inserted interband Berry-like geometry | Legacy TB/SPN/CHK, readable historical spin-profile bundle, or task-derived Zeeman bundle | Slice, interband groups, spin capability | Two disjoint groups; `(a,s)` | q=0; Spin Fourier capability | `synthetic_demo_zibck_conv.dat` | [input](examples/tasks/kslice/zeeman_interband_berry_curvature_conventional.jl) |
| 20 | Zeeman Interband Quantum Metric | Conventional | K-slice | Spin-inserted interband metric-like geometry | Legacy TB/SPN/CHK, readable historical spin-profile bundle, or task-derived Zeeman bundle | Slice, interband groups, spin capability | Two disjoint groups; `(a,s)` | q=0; Spin Fourier capability | `synthetic_demo_ziqmk_conv.dat` | [input](examples/tasks/kslice/zeeman_interband_quantum_metric_conventional.jl) |
| 21 | Quantum Metric Dipole | Conventional | K-slice | First k derivative of target-group quantum metric | Orthogonal H/r or nonorthogonal H/S/r; full F only for orthogonal `include_external=true` | Slice, target groups, finite-difference step | One/more target groups; `(a,b,c)` | q=0; no spin; High-order capability applies | `synthetic_demo_qmdk_<group>_conv.dat` | [input](examples/tasks/kslice/quantum_metric_dipole_conventional.jl) |
| 22 | Quantum Metric Quadrupole | Conventional | K-slice | Second k derivative of target-group quantum metric | Orthogonal H/r or nonorthogonal H/S/r; full F only for orthogonal `include_external=true` | Slice, target groups, finite-difference step | One/more target groups; `(a,b,c,d)` | q=0; no spin; High-order capability applies | `synthetic_demo_qmqk_<group>_conv.dat` | [input](examples/tasks/kslice/quantum_metric_quadrupole_conventional.jl) |
| 23 | Quantum Christoffel Symbol | Conventional | K-slice | Metric-derived Christoffel-like geometry | Orthogonal H/r or nonorthogonal H/S/r; full F only for orthogonal `include_external=true` | Slice, target groups, finite-difference step | One/more target groups; `(r,l,j)` | q=0; no spin; High-order capability applies | `synthetic_demo_qcsk_<group>_conv.dat` | [input](examples/tasks/kslice/quantum_christoffel_symbol_conventional.jl) |
| 24 | Triple Phase Product | Conventional | K-slice | Ordered three-subspace phase product | `_tb.dat` | Slice and three interband groups | Three pairwise-disjoint groups; `(a,b,c)` | q=0; no spin; Conventional geometry capability | `synthetic_demo_tppk_{r,i}_conv.dat` | [input](examples/tasks/kslice/triple_phase_product_conventional.jl) |
| 25 | Photon Drag Shift Current | Geometric Loop | Integral | Finite-q geometric-loop shift current | `_tb.dat` | Optical controls, physical q, loop step/basis/degeneracy | Full rank-3 tensor; no output-band selector | **Explicit physical q required**; no spin; finite-q Fourier capability | `synthetic_demo_pdsc_geo.dat` | [input](examples/tasks/integral/photon_drag_shift_current_geometric_loop.jl) |
| 26 | Photon Drag Shift Current | Geometric Loop | K-slice | Momentum-resolved finite-q shift current | `_tb.dat` | One energy, slice, physical q, loop controls | Total response; `(a,b,c)` | **Explicit physical q required**; no spin; finite-q capability | `synthetic_demo_pdsck_{r,i}_geo.dat` | [input](examples/tasks/kslice/photon_drag_shift_current_geometric_loop.jl) |
| 27 | Shift Vector | Geometric Loop | K-slice | Geometric-loop shift vector | `_tb.dat` | Slice, loop step/basis/degeneracy | Pair/subspaces; `(a,b,c)` | Example q=0; no spin; Geometric Fourier capability | `synthetic_demo_svk_{r,i}_geo.dat` | [input](examples/tasks/kslice/shift_vector_geometric_loop.jl) |
| 28 | Shift Vector | Wilson Loop | K-slice | Wilson-loop shift vector | `_tb.dat` | Slice, loop step/degeneracy | Pair/subspaces; `(a,b,c)` | **Finite q forbidden**; no spin; Wilson capability | `synthetic_demo_svk_{r,i}_wilson.dat` | [input](examples/tasks/kslice/shift_vector_wilson_loop.jl) |
| 29 | Injection Current | Conventional | Integral | q=0 injection charge current | `_tb.dat` | Optical/occupation/smearing controls and band window | Full rank-3 tensor; optional source/target groups | q=0; nonzero q rejected; no spin | `synthetic_demo_ic_conv.dat` | [input](examples/tasks/integral/injection_current_conventional.jl) |
| 30 | Injection Current | Conventional | K-slice | Momentum-resolved injection charge current | `_tb.dat` | One energy, occupations/smearing, slice | Optional source/target groups; `(a,b,c)` | q=0; nonzero q rejected; no spin; q0 Fourier capability | `synthetic_demo_ick_{r,i}_conv.dat` | [input](examples/tasks/kslice/injection_current_conventional.jl) |
| 31 | Injection Spin Current | Conventional | Integral | q=0 injection current with spin-current vertex | Legacy seed or profile `full` | Optical controls and full spin-velocity capability | Full rank-4 tensor; optional source/target groups | q=0; nonzero q rejected; Spin Fourier capability | `synthetic_demo_isc_conv.dat` | [input](examples/tasks/integral/injection_spin_current_conventional.jl) |
| 32 | Injection Spin Current | Conventional | K-slice | Momentum-resolved injection spin current | Legacy seed or profile `full` | One energy, slice, demanded spin components | Optional source/target groups; `(a,s,b,c)` | q=0; nonzero q rejected; Spin Fourier capability | `synthetic_demo_isck_{r,i}_conv.dat` | [input](examples/tasks/kslice/injection_spin_current_conventional.jl) |
| 33 | Shift Spin Current | Conventional | Integral | q=0 shift spin current with regularized denominator | Legacy seed or profile `full` | Optical controls, full spin vertices, positive regularization | Full rank-4 tensor; optional source/target groups | q=0; nonzero q rejected; Spin Fourier capability | `synthetic_demo_ssc_conv.dat` | [input](examples/tasks/integral/shift_spin_current_conventional.jl) |
| 34 | Shift Spin Current | Conventional | K-slice | Momentum-resolved shift spin current | Legacy seed or profile `full` | One energy, slice, demanded spin components, regularization `>0` | Optional source/target groups; `(a,s,b,c)` | q=0; nonzero q rejected; Spin Fourier capability | `synthetic_demo_ssck_{r,i}_conv.dat` | [input](examples/tasks/kslice/shift_spin_current_conventional.jl) |
| 35 | Photon Drag Injection Current | Conventional | Integral | Finite-q injection current | `_tb.dat` | Optical controls, physical q, convention and transition window | Full rank-3 tensor; no output-band selector | **Explicit physical q required**; no spin; finite-q capability | `synthetic_demo_pdic_conv.dat` | [input](examples/tasks/integral/photon_drag_injection_current_conventional.jl) |
| 36 | Photon Drag Injection Current | Conventional | K-slice | Momentum-resolved finite-q injection current | `_tb.dat` | One energy, slice, physical q, basis/transition controls | Total response; `(a,b,c)` | **Explicit physical q required**; no spin; finite-q capability | `synthetic_demo_pdick_{r,i}_conv.dat` | [input](examples/tasks/kslice/photon_drag_injection_current_conventional.jl) |
| 37 | Band Structure | Conventional | K-path | Spectrum along an explicit connected high-symmetry path | `_tb.dat`, Packed HDF5 bundle, ABACUS CSR (including H/S-only), or OpenMX `.scfout` | Path nodes, points per segment, `E_ref`, replica policy, Hermiticity tolerance | All bands in ascending order; no tensor selector | Direct Fourier only; task semantics selected by registry executor; no response qualification promotion | `<system>_bands.dat`, `<system>_kpath.json` | [input](examples/tasks/band/band_structure.jl) |
| 38 | Second-Harmonic Generation | Conventional | Integral | Complex susceptibility and conductivity | `_tb.dat` or Packed HDF5 operator bundle | `SHGParameters`, `Numerics` | 18 independent tensor components | All model bands; seven algebraic terms; explicit zero-temperature policy | `shg_chi_abc.dat`, `shg_sigma_abc.dat` | [input](examples/tasks/integral/second_harmonic_generation_conventional.jl) |
| 39 | Second-Harmonic Generation | Conventional | K-slice | BZ-integrand density at one photon energy | `_tb.dat` or Packed HDF5 operator bundle | `SHGParameters`, `Numerics` | Explicit rank-three component and `BandSelection()` | No k weight; same kernel as Integral | `shg_chi_abc.dat`, `shg_sigma_abc.dat` | [input](examples/tasks/kslice/second_harmonic_generation_conventional.jl) |

> **Tasks 40–67**: The remaining 28 registered tasks are organized by physics family in the sections below: [Linear and orbital response tasks](#linear-and-orbital-response-tasks) (12 tasks: `LT`/`LTK`, `LOR`/`LORK`, `OM`/`OMK`, Conventional & Projector), [Third-order responses](#third-order-responses-in-version-120) (4 tasks: `JC`/`JCK`, `THG`/`THGK`), [DC Hall task examples](#dc-hall-task-examples) (8 tasks: `AHC`/`AHCK`, `BCDC`/`BCDCK`, `BCQC`/`BCQCK`), and [Spin Hall conductivity](#spin-hall-conductivity) (4 tasks: `SHC`/`SHCK`, `ACSHC`/`ACSHCK`). Run `julia --project=. scripts/wanniernlqg.jl list-tasks` for a live registry query.

## Local slice normalization

KSlice samples a local observable or response density. Sample counts select positions and do not multiply the values by an integration weight. SC, IC, ISC, SSC, PDSC and PDIC slice values therefore omit the former `1/(N_u*N_v)` factor: at the same k point and physical settings, they are `N_u*N_v` times those produced by the earlier implementation. Their filenames, matrix layouts, physical charge/spin constants and original cell-volume convention remain unchanged. The common `groups` interface defines the selected channel as described above. A two-dimensional sampling plane does not introduce a sheet conversion.

SHG, JC and THG retain their fractional-BZ response densities. Periodic JC/THG outputs use the original bulk volume convention; the three former measure-conversion input fields are explicitly rejected, and sheet/effective-thickness conversions belong to postprocessing. LT, LOR and AHC conductivity slices retain local SI integrands in `S*m^2`; a complete periodic BZ weighted mean divided by the cell volume in `m^3` gives bulk `S/m`. OM slices retain local `muB` moments; a complete periodic mean gives `muB/cell`. Geometry slices retain their own local band/group quantity and units, without a conductivity multiplier. See [BCD/BCQ density units](docs/BCD_BCQ.md) for the separate conductivity slices.

A single arbitrary plane is not a three-dimensional BZ integral. Reconstruction requires the complete matching domain, component/term and band/transition selection, occupations, regularization and integration measure. Finite-region formulas related by integration by parts retain their existing boundary assumptions.

## 7. Running, outputs, and environment variables

From the package directory:

```bash
julia --project=. examples/tasks/kslice/berry_curvature_conventional.jl
```

For MPI, launch the same Julia command with the site launcher and enable the public bundle MPI switch, for example:

```bash
WANNIERNLQG_USE_MPI=1 mpiexec -n 4 julia --project=. examples/tasks/integral/shift_current_conventional.jl
```

`run(config)` returns `RunResult` with normalized specs, the root run directory, numerical outputs, metadata/progress paths, and a typed `ResponseQualificationResult` in `qualification`. Successful calculation and production eligibility are separate: complete formula inputs may produce a `DIAGNOSTIC_ONLY` result with `production_eligible=false`, while structural, schema, digest, frame/hash-conflict, and mathematical failures remain hard errors. See [response qualification](docs/RESPONSE_QUALIFICATION.md).

Every public task writes its original numerical filenames under `output_root/<id>/`, with per-task metadata. One run has a shared progress report located under the first task directory; root and per-task `RunResult` progress paths all refer to those actual shared files. Root `metadata.txt` indexes all task IDs, child metadata and outputs, and records sharing statistics. `RunResult.outputs` aggregates files; `task_ids`, `task_results`, and `sharing` expose task identities, individual results and reuse statistics. This layout also applies to single-task runs.

Each task's `[EffectiveTaskConfiguration]` metadata section is the authoritative public configuration: it expands numerical defaults and contains only applicable physics, numerics and observables. Existing numerical/model diagnostic sections are retained. Sharing counters are rank-local and identify the rank and model load count. A raw Fourier counter measures operator-group evaluations, not FFT calls; FFT execution counts remain in each task's Fourier summary.

### User-facing environment variables

| Category | Variables | Use |
| --- | --- | --- |
| Example output | `WANNIERNLQG_EXAMPLE_OUTPUT_ROOT` | Override the temporary example output root without changing scientific inputs |
| MPI | `WANNIERNLQG_USE_MPI`; method-specific `WANNIERNLQG_CONVENTIONAL_USE_MPI`, `WANNIERNLQG_CONVENTIONAL_GEOMETRY_USE_MPI`, `WANNIERNLQG_INJECTION_CURRENT_USE_MPI`, `WANNIERNLQG_PROJECTOR_USE_MPI`, `WANNIERNLQG_GEOMETRIC_LOOP_USE_MPI` | Enable the registered MPI contexts under an MPI launcher; prefer the bundle switch for normal user runs |
| Progress | `WANNIERNLQG_PROGRESS_PERCENT_INTERVAL`, `WANNIERNLQG_SLOW_K_SECONDS`, `WANNIERNLQG_KSLICE_SLOW_K_SECONDS` | Percentage cadence and slow-k reporting; an explicit `OutputOptions.progress_percent_interval` takes precedence over the cadence environment variable |
| Mixed FFT | `WANNIERNLQG_MIXED_MEMORY_LIMIT_BYTES`, `WANNIERNLQG_FOURIER_TIMING` | Adjust the per-rank FFT-provider buffer budget or emit Fourier timing diagnostics; the budget excludes snapshot caches and total RSS |
| MPI diagnostics | `WANNIERNLQG_LOG_ALL_RANKS` | Include rank-local diagnostic logs |

Set `fourier_backend`, `NKdiv`, and `NKFFT` in `ExecutionOptions` so metadata fully records the Fourier configuration.

Variables containing `BENCHMARK`, test-level/test-MPI selectors, deliberate slow-k injection, and internal regression controls are developer/test facilities, not production input parameters. They must not be used to define scientific results.

## 8. Validation and convergence checklist

1. Build the config without running it: include the example and call `build_config()`.
2. Confirm task, tensor order, 1-based bands/subspaces, model/seed provenance, and output directory.
3. Converge `k_mesh`, `band_window_size`, frequency sampling, broadening, finite-difference step, degeneracy threshold, and (for finite-q work) the physical q model.
4. For Mixed FFT, compare to Direct, then measure memory and timing with the final task bundle.
5. Keep `metadata.txt` and model checksum with outputs; do not merge output directories from distinct configs.
6. Run the documentation audit after edits: `julia --project=. scripts/check_user_guide_examples.jl`.

The example audit checks the grouped public API documentation, all 67 registry tasks and example links, config compilation, explicit physical inputs, absence of optical placeholders in geometry, ordinary mesh and frequency presets, Band path controls, finite-q requirements, and unique output roots. The separate `check_documentation.jl` gate verifies English text, local links and Markdown syntax; package tests execute explicit smoke overrides.

## Second-harmonic generation

Version 1.1.0 adds integral and K-slice SHG susceptibility and conductivity, with total or seven-term output. See [SHG configuration and qualification](docs/SECOND_HARMONIC_GENERATION.md).

## Linear and orbital response tasks

See [linear transport, optics, and modern orbital magnetization](docs/LINEAR_AND_ORBITAL_RESPONSES.md) for the independent modules, dual methods, contribution outputs, and input qualification requirements.

The new tasks use `LinearTransportParameters`, `LinearOpticalResponseParameters`, and `OrbitalMagnetizationParameters`. Relaxation uses `SeparateRelaxation`; zero-temperature Fermi-surface sampling uses `fs_kind` and `eta_fs_ev` inside `Numerics`. `Numerics` controls the spectral gap check. These examples use a closed three-dimensional model, explicit 300 K occupation, and modest demonstration meshes. Use `(2, 2, 2)` for Integral smoke runs and `(2, 2)` for K-slice smoke runs. No material convergence is implied.

| Quantity | Method | Integral example | K-slice example |
|---|---|---|---|
| `linear_transport` | Conventional | [input](examples/tasks/integral/linear_transport_conventional.jl) | [input](examples/tasks/kslice/linear_transport_conventional.jl) |
| `linear_transport` | Projector | [input](examples/tasks/integral/linear_transport_projector.jl) | [input](examples/tasks/kslice/linear_transport_projector.jl) |
| `linear_optical_response` | Conventional | [input](examples/tasks/integral/linear_optical_response_conventional.jl) | [input](examples/tasks/kslice/linear_optical_response_conventional.jl) |
| `linear_optical_response` | Projector | [input](examples/tasks/integral/linear_optical_response_projector.jl) | [input](examples/tasks/kslice/linear_optical_response_projector.jl) |
| `orbital_magnetization` | Conventional | [input](examples/tasks/integral/orbital_magnetization_conventional.jl) | [input](examples/tasks/kslice/orbital_magnetization_conventional.jl) |
| `orbital_magnetization` | Projector | [input](examples/tasks/integral/orbital_magnetization_projector.jl) | [input](examples/tasks/kslice/orbital_magnetization_projector.jl) |

Linear transport and optical conductivity each write `drude`, `quantum_metric`, `berry_curvature`, and `total` native terms. The `berry_curvature` conductivity channel combines ambient-curvature contact and interband Hall and represents the anomalous-Hall-effect mechanism; a finite-width or finite-frequency result is not necessarily a static Berry-curvature map. Optical positive-energy dielectric files use the same three increment names, with the identity background added only to the integrated total.

## Selecting Wannierization operators for response tasks

Use `WannierizationOutputConfig(profile=:hamiltonian_position)` for the default Hamiltonian/position output or `profile=:full` for all eleven operators. For a smaller task union, set `profile=nothing` and `operator_tasks` to a tuple of `WannierNLQG.Core.OperatorTask(quantity=:orbital_magnetization, method=:all)` and any other supported requests. The full [configuration example and dependency table](docs/WANNIERIZATION.md#task-derived-selection-and-canonical-union) show the required source files. Task selection controls generation, not the subsequent response `TaskSpec`; configure and execute the response separately.

OAM plus linear transport and Berry curvature needs only the five OAM operators; adding a spin-current task requires the spin source family. Geometry-only tasks persist H/position and derive the Berry-connection family at runtime. `:all` stays in normalized requested pairs and expands inside the dependency closure. Existing spin-profile bundles remain readable; new Wannierization profile choices are only `:hamiltonian_position` and `:full`. Runtime rejects missing operators/components, and successful readback does not establish material convergence or production eligibility.

## Quantum metric contribution and input requirements

Quantum Metric, its dipole and quadrupole, and the Quantum Christoffel Symbol default to `include_external=false`. Their primary files then contain internal geometry, without `_internal`/`_external` companion files. Orthogonal Wannier inputs need H/r (TB or an appropriate Packed bundle); nonorthogonal localized inputs need H/S/r. Native inputs retain their declared basis/position conventions and derivative capabilities. Disabling completion does not remove operators independently required by other tasks in a bundle.

With explicit `include_external=true`, orthogonal input requires qualified complete derivative overlaps F, supplied by a full derivative-overlap Packed bundle or an `AnalyticKInput(basis=:explicit)` carrying the declared position connection and full `derivative_overlap` callback. The primary result is total, with `_internal` and `_external` companions. Reconstructed finite-window overlap products do not replace full F. Native point-orbital and fixed-orthonormal constructors cannot supply this external completion and reject that opt-in; they do support the applicable internal tasks. Nonorthogonal `include_external=true` is explicitly unsupported.

In TOML, a task-local `response.tasks.<id>.include_external` overrides shared `response.include_external`; the default is false. This control applies only to the four ordinary metric-family tasks. Interband Quantum Metric and Zeeman interband metrics keep their own pair definitions and do not gain this option. Numerical regularization and each method's existing spectral checks are unchanged. See [the contribution option](docs/GEOMETRY_OPTIONS_MIGRATION.md#external-metric-completion), [Quantum Metric](theory/QuantumGeometry/QuantumMetric.md), and [subspace position matrix elements](theory/SubspacePositionMatrixElements.md).


## Third-order responses in version 1.2.0

`JerkParameters` selects the ordered jerk material coefficient. `THGParameters` selects the independent `:unregrouped`, `:regrouped` (default), or `:both` formulas. Both use `Numerics(...)`; see [the breaking migration](docs/NUMERICAL_CONTROLS.md) and [third-order conventions](docs/THIRD_ORDER_RESPONSES.md). `TensorComponents(TensorComponent(1,1,1,1), ...)` selects Integral components. The default Integral tensors contain 81 jerk and 30 input-symmetrized THG components. KSlice uses one energy and `KSliceSelection(component=TensorComponent(1,1,1,1),bands=BandSelection())`.

| Quantity | Integral example | KSlice example |
|---|---|---|
| `jerk_current` (`JC` / `JCK`) | [JC](examples/tasks/integral/jerk_current_conventional.jl) | [JCK](examples/tasks/kslice/jerk_current_conventional.jl) |
| `third_harmonic_generation` (`THG` / `THGK`) | [THG](examples/tasks/integral/third_harmonic_generation_conventional.jl) | [THGK](examples/tasks/kslice/third_harmonic_generation_conventional.jl) |

## Text input and preparation workflows

The existing CLI accepts response files and explicitly selected Wannierization or symmetrization files. See [the TOML input contract](docs/TEXT_INPUT.md) and [examples/text_input](examples/text_input/README.md) for energy ranges, columnar Band nodes and the four preparation templates. Check/explain stay cold; an accepted input is not a scientific convergence or publication qualification.


## Normalized inputs and checkpoints

See [normalized inputs and checkpoints](docs/NORMALIZED_INPUTS.md) for supported workflows, the removed gauge-aware entry, the limited Packed inventory and historical conversion boundaries.


## Single-energy slices

All 17 KSlice quantities with an energy axis take exactly one energy per task. To compare energies on the same plane, give each task its own ID. Each table then describes one map of a selected component or term.

- Supply one chemical potential in `fermi_energies` for `AHCK`, `LTK`, `OMK`, `BCDCK`, `BCQCK` and `SHCK`. `AHCK` writes `intrinsic_ahc_total.dat`. The Hall and multipole tables record `# mu_eV=...`.
- Supply one photon energy in `photon_energies` for `LORK`, `ACSHCK` and the optical current and harmonic slices. `LORK` writes `linear_optical_response_<term>.dat` and, for positive energy, `model_dielectric_increment_<term>_integrand.dat`. Both record `# photon_energy_ev=...` without an `_E00001` filename suffix. Multi-frequency `LOR` Integral output is unchanged.

## DC Hall task examples

`IntrinsicHallParameters(fermi_energies=[...], temperature=0.0)` selects static zero-temperature intrinsic AHC occupations; nonzero temperature is rejected. `BerryMultipoleParameters` additionally requires a positive `relaxation_time_fs` and selects `integral_form=:fermi_surface` or `:fermi_sea`. These examples use an explicit closed three-dimensional model, 8 by 8 by 8 demonstration meshes and 2 by 2 by 2 smoke meshes. They do not qualify a material or a degenerate-subspace high-order calculation.

| Quantity | Method | Observable | Example |
| --- | --- | --- | --- |
| Intrinsic AHC | Conventional | Full rank-2 static Hall tensor | [input](examples/tasks/integral/intrinsic_ahc_conventional.jl) |
| Intrinsic AHC | Projector | Full rank-2 static Hall tensor | [input](examples/tasks/integral/intrinsic_ahc_projector.jl) |
| BCD DC Hall | Conventional | Field-first/current-last rank-3 tensor and geometric moment | [input](examples/tasks/integral/berry_curvature_dipole_conductivity_conventional.jl) |
| BCQ DC Hall | Conventional | Field-first/current-last rank-4 tensor and geometric moment | [input](examples/tasks/integral/berry_curvature_quadrupole_conductivity_conventional.jl) |
| Intrinsic AHC slice | Conventional | Selected rank-2 local conductivity density; all bands | [input](examples/tasks/kslice/intrinsic_ahc_conventional.jl) |
| Intrinsic AHC slice | Projector | Selected rank-2 local conductivity density; all bands | [input](examples/tasks/kslice/intrinsic_ahc_projector.jl) |
| BCD DC Hall slice | Conventional | Selected field-first/current-last local conductivity and moments | [input](examples/tasks/kslice/berry_curvature_dipole_conductivity_conventional.jl) |
| BCQ DC Hall slice | Conventional | Selected field-first/current-last local conductivity and moments | [input](examples/tasks/kslice/berry_curvature_quadrupole_conductivity_conventional.jl) |

See [BCD/BCQ domains, units and backend contracts](docs/BCD_BCQ.md). Existing BCDK/BCQK defaults remain finite differences; the new analytic route requires an explicit backend and Direct evaluation. Finite-region integration adds no boundary term and retains its output warning.


Geometry defaults and VASP/QE Wannier mesh input are described in [the migration guide](docs/GEOMETRY_OPTIONS_MIGRATION.md).

## Response near-degeneracy groups

Projector, Wilson Loop and Geometric Loop response paths use adjacent-gap chain grouping: consecutive sorted energy gaps strictly below `degeneracy_threshold` belong to one group. Numerical equality remains grouped even at zero threshold. A group may span more than this threshold. This changes Projector and Geometric QHC threshold consumption and Geometric SC/PDSC/shift-vector span grouping. Exact spectral reconstruction blocks and gap-error guards remain independent; individual energies and pair occupation/resonance weights are retained. Static intrinsic AHC instead retains real-energy zero-temperature occupations and direct nonzero real-gap denominators; it does not consume this grouping threshold. Explicit user band selections remain selections rather than automatic energy partitions.

The legacy Projector and Geometric quantum-geometry marker entries retain their original exact-spectral admissibility check as a separate prerequisite. The returned exact ranges do not determine the response chain. Thus an unresolved distinct tiny gap still rejects at those entries; increasing the response threshold cannot disable that check. Dedicated Wilson and Geometric response-only markers retain their original separation from operator reconstruction checks.

Geometric Loop does not support Quantum Hermitian Connection in 1.3.0. Such requests are rejected explicitly; select Conventional, Projector, or Wilson Loop QHC explicitly when appropriate. Other Geometric Loop responses are unaffected.

Native orthogonal models can also use [direct low dimensional physical inputs](docs/NATIVE_MODELS.md#direct-low-dimensional-physical-inputs). A physical 1x1/2x2 lattice determines the standard x/xy momentum dimension; model-owned one-Angstrom auxiliary directions supply reference volume without adding sampling axes. Existing complete 3x3 inputs retain their behavior.

## Spin Hall conductivity

Use `SpinHallParameters` for DC scans over strictly increasing `fermi_energies` in eV. The optional `broadening_ev` defaults to zero. Use `ACSpinHallParameters` for spectra over nonnegative `photon_energies` at a fixed `fermi_energy` in eV. AC requires positive `broadening_ev`, including at zero photon energy.

Both tasks require `temperature` in K and default to `input_semantics = :complete_spin_velocity` with the full six-operator chain. Select `:defined_finite_model` for a closed spin model. Outputs use SI units `(hbar/2e) S/m` (3D bulk), `(hbar/2e) S` (2D sheet), `(hbar/2e) S*m` (1D line), and `(hbar/2e) S*m^2` (K-slice integrand). See [spin Hall conductivity](docs/SPIN_HALL_CONDUCTIVITY.md).

| Quantity | Method | Observable | Example |
| --- | --- | --- | --- |
| DC spin Hall conductivity (`SHC`) | Conventional | Full `3*d^2` spin Hall tensor (`alpha,beta in 1..d`, `gamma in 1..3`) | [input](examples/tasks/integral/spin_hall_conductivity_conventional.jl) |
| DC spin Hall conductivity slice (`SHCK`) | Conventional | Selected `(alpha,beta,gamma)` local k-space integrand | [input](examples/tasks/kslice/spin_hall_conductivity_conventional.jl) |
| AC spin Hall conductivity (`ACSHC`) | Conventional | Full `3*d^2` tensor at fixed Fermi energy | [input](examples/tasks/integral/ac_spin_hall_conductivity_conventional.jl) |
| AC spin Hall conductivity slice (`ACSHCK`) | Conventional | Selected component at one photon energy | [input](examples/tasks/kslice/ac_spin_hall_conductivity_conventional.jl) |

Pass a task directory or a table path to `read_spin_hall_result`. Use `table.quantity` to identify the scan and `table.axis` for the energy values in eV.

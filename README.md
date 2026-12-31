# WannierNLQG

<p align="center">
  <img src="docs/assets/wanniernlqg-logo-transparent.png" alt="WannierNLQG logo" width="640">
</p>

WannierNLQG is a Julia package for nonlinear responses, transport, and quantum
geometry. Use Wannier tight-binding models, localized atomic orbitals, or
[user-defined hopping and analytical Hamiltonians](docs/NATIVE_MODELS.md).
Choose a Brillouin-zone mesh, path, slice, or Cartesian region, with
[adaptive integration](docs/ADAPTIVE_INTEGRATION.md) for supported calculations.

## Highlights

- **Task discovery and TOML templates**

  List registered tasks and generate starter TOML input files from the CLI, with
  optional read-only model metadata inspection (`--from-model`) and pre-run
  validation before execution. See [TOML input and CLI](docs/TEXT_INPUT.md).

- **Localized atomic orbitals**

  Read ABACUS sparse CSR and OpenMX `.scfout` inputs through a common
  nonorthogonal localized-basis layer, including Hamiltonian-and-overlap-only
  `KPath` band structures. See [nonorthogonal localized inputs](docs/NONORTHOGONAL_LOCALIZED.md).

- **Projectability-disentangled Wannier functions (PDWF)**

  Select disentanglement subspaces using raw projections and energy windows,
  with automatic threshold selection (`dis_proj_auto`) and native-input support
  for ordinary or symmetry-adapted Wannier construction. See
  [Wannier construction](docs/WANNIERIZATION.md).

- **DC and AC spin Hall conductivity**

  Compute chemical-potential (DC) and photon-energy (AC) spin Hall conductivity
  integrals and k-slices with spin polarization resolved independently of
  spatial dimension, supporting both complete six-operator spin velocity and
  closed finite-model modes. See [spin Hall conductivity](docs/SPIN_HALL_CONDUCTIVITY.md).

- **Gauge-covariant shift-current framework**

  Conventional sum-over-states,
  projector-trace, generalized Wilson-loop, and geometric-loop formulations,
  including gauge-covariant treatment of degenerate and closely spaced band
  subspaces.

- **Systematic quantum geometry**

  Berry curvature, quantum metric, multipoles,
  higher-order geometric tensors, and mixed momentum-spin quantities in one
  framework.

- **Finite-photon-momentum responses**

  Brillouin-zone-integrated and k-slice
  photon-drag shift and injection currents beyond the spatially uniform
  $q=0$ regime.

- **Symmetry-aware routes**

  Experimental support for
  representation-constrained symmetry-adapted Wannier construction, post-hoc
  symmetrization of real-space Hamiltonians and operators, and irreducible-k-orbit
  integration with invariant-tensor reconstruction for supported $q=0$ Integral
  responses.

- **Response-symmetry reports**

  For supported responses, human-readable
  `.out` and JSON outputs identify structural and magnetic space/point groups,
  the active constraint group and its generators, and real/imaginary tensor
  components that are forbidden, symmetry-related, or independent.

- **Expert DFT-to-Wannier workflows**

  Generate supported Wannier matrix elements
  from VASP or Quantum ESPRESSO wavefunctions and construct ordinary or
  symmetry-adapted Wannier functions with disentanglement, localization,
  versioned checkpoints, and operator export.

- **Independent multi-task workflows**

  Run repeated or heterogeneous tasks with
  task-local physics, numerics, observables, and outputs while reusing only
  dependency-compatible interpolation data.

- **Publication-oriented visualization**

  Produce band-structure,
  integrated-response, and k-slice figures as PDF and 600-dpi PNG with shared
  configurable styling, strict input validation, and provenance-rich plot
  sidecars.

- **Efficient dense-mesh execution**

  Mixed-FFT interpolation, symmetry
  reduction, compatible multi-task interpolation reuse, thread/MPI parallelism
  where supported, and selective memory-mapped operator-bundle reads reduce
  redundant computation and memory traffic.

## Supported calculations

- **Linear optical responses (Integral and K-slice)**
  - Drude-like, Quantum-Metric, and Berry-Curvature Contributions — Conventional and Projector.
  - AC Spin Hall Conductivity — Conventional.

- **Nonlinear optical responses (Integral and K-slice)**
  - Shift Current — Conventional, Projector, Wilson Loop, and Geometric Loop.
  - Injection Current — Conventional.
  - Injection Spin Current — Conventional.
  - Shift Spin Current — Conventional.
  - Photon Drag Shift Current — Geometric Loop.
  - Photon Drag Injection Current — Conventional.
  - Second-Harmonic Generation — Conventional.
  - Jerk Current — Conventional.
  - Third-Harmonic Generation — Conventional.

- **Linear transport (Integral and K-slice)**
  - Drude, Quantum-Metric, and Berry-Curvature Contributions — Conventional and Projector.
  - DC Spin Hall Conductivity — Conventional.
  - Independent Intrinsic Anomalous Hall Conductivity — Conventional and Projector.

- **Nonlinear transport (Integral and K-slice)**
  - Berry-Curvature-Dipole DC Hall Conductivity — Conventional.
  - Berry-Curvature-Quadrupole DC Hall Conductivity — Conventional.

- **Modern orbital magnetization (Integral and K-slice)**
  - Orbital Magnetization — Conventional and Projector.

- **Quantum-geometric quantities (K-slice)**
  - Quantum Hermitian Connection — Conventional, Projector, and Wilson Loop.
  - Hermitian Curvature Tensor.
  - Berry Curvature and its dipole and quadrupole.
  - Quantum Metric and its dipole and quadrupole.
  - Interband Berry Curvature and Interband Quantum Metric.
  - Zeeman Interband Berry Curvature and Zeeman Interband Quantum Metric.
  - Quantum Christoffel Symbol.
  - Triple Phase Product.
  - Shift Vector — Wilson Loop and Geometric Loop.

- **Band structures (KPath)**
  - Band interpolation, including Hamiltonian-and-overlap-only ABACUS CSR and OpenMX inputs.

## Requirements

- Julia 1.10–1.11 or 1.13.0. The supplied lockfile targets 1.13.0.
- A local checkout of the source tree.
- MPI is optional for distributed execution and the MPI test suite.

## Installation and first run

Ordinary installation uses Julia's normal precompiled package cache. **A system
image and PackageCompiler are not required.** First precompilation can take a few
minutes; later processes reuse compatible caches.

1. Obtain the source archive or an existing source checkout. Unpack the archive,
   then change to the directory containing `Project.toml` and `Manifest.toml`:

   ```sh
   cd /absolute/path/to/WannierNLQG-v1.3.0
   julia --version
   ```

2. With Julia 1.13.0, prepare the dependencies in the supplied lockfile, then
   explicitly precompile:

   ```sh
   JULIA_PKG_PRECOMPILE_AUTO=0 julia --startup-file=no --project=. -e 'using Pkg; Pkg.instantiate()'
   julia --startup-file=no --project=. -e 'using Pkg; Pkg.precompile(; strict=true, timing=true)'
   ```

   Initial dependency and binary-artifact downloads can require network access.
   These commands use the selected Julia depot; do not delete it to repeat them.

3. Check loading in a new process:

   ```sh
   julia --startup-file=no --project=. -e 'using WannierNLQG; println("WannierNLQG loaded")'
   ```

   Expected output includes `WannierNLQG loaded`.

4. Run the bundled small synthetic Band quickstart example:

   ```sh
   julia --startup-file=no --project=. scripts/wanniernlqg.jl run examples/text_input/band-quickstart.toml --records /tmp/wanniernlqg-quickstart-records
   ```

   Expect `Run completed: ...`, a Band `.dat` table and `_kpath.json` under
   `/tmp/wanniernlqg-band-quickstart/bands`, and the requested run records
   outside the source tree (choose fresh paths for repeat runs or on Windows).
   Model paths in this TOML are resolved relative to the input file. The
   synthetic example checks installation and the interface, not material
   convergence.

5. Discover registered tasks or generate a starter TOML template:

   ```sh
   julia --startup-file=no --project=. scripts/wanniernlqg.jl list-tasks
   julia --startup-file=no --project=. scripts/wanniernlqg.jl init input.toml --task SHC
   ```

   Add `--from-model PATH` to inspect model metadata read-only, then fill in any
   missing physical parameters and validate with `check` before running. See
   [TOML input and CLI](docs/TEXT_INPUT.md).

For Julia 1.10 or 1.11, use a separate consumer environment so its resolver selects
compatible dependencies instead of the Julia 1.13 lockfile:

```sh
julia -e 'using Pkg; Pkg.activate("../wanniernlqg-env"); Pkg.develop(path=pwd()); Pkg.instantiate(); Pkg.precompile(; strict=true)'
julia --project=../wanniernlqg-env -e 'using WannierNLQG; println("WannierNLQG loaded")'
```

Use that consumer environment's `--project` for subsequent commands. Do not
rewrite the supplied lockfile merely to rebuild caches.

See [ordinary precompilation and extension preparation](docs/PRECOMPILATION.md)
for cache and native-library guidance, as well as the
[optional advanced system-image workflow](docs/PRECOMPILATION.md#optional-local-system-image-build)
for users who explicitly need it.

## Quick start

The repository includes one validated synthetic input for every registered
task. This example runs conventional Shift Current on an explicit 2 by 2 smoke
mesh:

```julia
include("examples/tasks/integral/shift_current_conventional.jl")

config = build_config(
    k_mesh = (2, 2),
    output_root = joinpath(mktempdir(), "readme-smoke"),
    progress_enabled = false,
)

result = WannierNLQG.run(config)
println.(result.outputs)
```

The smoke mesh checks the interface and output path; it is not a convergence
recommendation. Replace the synthetic model, filling, sampling, and numerical
parameters before studying a material.

The grouped response interface separates:

- `ModelInput`: model files, operator sources, and basis conventions.
- `BZMesh`, `KSlice`, `KRegion` or `KPath`: the sampling definition for one run.
- `TaskSpec`: the quantity, method, physics, numerics, and observable.
- `ExecutionOptions`: Fourier backend, execution, and response symmetry.
- `OutputOptions`: output location, naming, precision, and progress reporting.

See the user guide and runnable examples for the complete task registry and
parameter definitions.

## Tutorials

For a practical path from the Quick start example to real-material studies,
see the [WannierNLQG tutorials](https://github.com/ZhuochengLu/WannierNLQG-tutorials).
The tutorials provide reproducible examples of material inputs, runnable
configurations, reference results, and visualization workflows for supported
calculations.

## Documentation

- [User guide](USER_GUIDE.md) and [documentation index](docs/README.md)
- [TOML input, CLI templates, and read-only model probes](docs/TEXT_INPUT.md)
- [Installation, precompilation, and optional system images](docs/PRECOMPILATION.md)
- [Public API overview](docs/PUBLIC_API.md) and [runnable task examples](examples/tasks/)
- [Development and testing guide](docs/DEVELOPMENT.md)
- [User-defined tight-binding and analytical k·p models](docs/NATIVE_MODELS.md)
- [ABACUS CSR and OpenMX localized inputs](docs/NONORTHOGONAL_LOCALIZED.md)
- [K-point domains and adaptive integration](docs/ADAPTIVE_INTEGRATION.md)
- [Band structures](docs/BAND_STRUCTURE.md)
- [Linear transport, optics, and modern orbital magnetization](docs/LINEAR_AND_ORBITAL_RESPONSES.md)
- [DC and AC spin Hall conductivity](docs/SPIN_HALL_CONDUCTIVITY.md)
- [Second-harmonic generation](docs/SECOND_HARMONIC_GENERATION.md)
- [Jerk current and third-harmonic generation](docs/THIRD_ORDER_RESPONSES.md)
- [Quantum-geometry options and Wannier mesh inputs](docs/GEOMETRY_OPTIONS_MIGRATION.md)
- [Finite-q optical links](docs/FINITE_Q_OPTICAL_LINKS.md)
- [Response k-mesh symmetry](docs/RESPONSE_KMESH_SYMMETRY.md)
- [Magnetic point-group conventions](docs/MAGNETIC_POINT_GROUP_GUIDE.md) and [normative identity specification](docs/MAGNETIC_POINT_GROUP_CONVENTION.md)
- [Tight-binding symmetrization](docs/SYMMETRIZATION.md)
- [Wannier construction, PDWF, and symmetry adaptation](docs/WANNIERIZATION.md)
- [Visualization](docs/VISUALIZATION.md)
- [Release notes](docs/RELEASE_NOTES.md) and [changelog](CHANGELOG.md)

## Testing

Run the default Fast suite:

```bash
julia --project=. -e 'using Pkg; Pkg.test()'
```

Run one Full-only shard or the MPI-only suite explicitly:

```bash
WANNIERNLQG_TEST_MODE=full-shard \
WANNIERNLQG_TEST_SHARD=wannier-core \
  julia --project=. -e 'using Pkg; Pkg.test()'
WANNIERNLQG_TEST_MODE=mpi-only \
  julia --project=. -e 'using Pkg; Pkg.test()'
```

The complete static shard inventory and all valid mode names are defined in
`test/CITestPlan.jl`. The GitHub Actions manual dispatch runs every shard.

Package tests use repository-owned synthetic fixtures and establish software
regression coverage. They do not establish convergence, physical validity, or
production qualification for a material-specific calculation.

## Citation and community

If you use WannierNLQG in research, cite the software release and the method
references relevant to the calculation you performed:

> Zhuocheng Lu, Zhichao Guo, Yuanyuan Xu, Jiacheng Yao, and Hua Wang.
> “[*WannierNLQG: A Julia package for nonlinear optical responses and quantum
> geometry from Wannier tight-binding models*](https://arxiv.org/abs/2609.10411).”
> arXiv:2609.10411 (2026).

- [Citation metadata](CITATION.cff)
- [Contributing guide](CONTRIBUTING.md)
- [Security policy](SECURITY.md)
- [Code of conduct](CODE_OF_CONDUCT.md)
- [Third-party notices](THIRD_PARTY_NOTICE.md)

## Code contributors

WannierNLQG has received code contributions from:

- Zhuocheng Lu
- Zhichao Guo
- Yuanyuan Xu
- Jiacheng Yao
- Hua Wang

## Contact

If you have any questions or suggestions, please feel free to contact us at [pkuluzc@gmail.com](mailto:pkuluzc@gmail.com).

## License

This source release is distributed under the
[GNU General Public License version 2 only (`GPL-2.0-only`)](LICENSE).

# Public API

The public configuration groups and expert namespaces below describe the current WannierNLQG 1.3 interface.

## Response configuration and task instances

`TaskConfig` combines shared `model`, `sampling`, `execution`, and `output` groups with one or more independently parameterized `TaskSpec` instances:

```julia
TaskConfig(
    model = ModelInput(model_file="seed_tb.dat", case_root=@__DIR__),
    sampling = BZMesh(k_mesh=(100, 100), spatial_dimension=2),
    tasks = [TaskSpec(
        id="sc_reference",
        quantity="SC",
        method="Conventional",
        physics=OpticalParameters(
            photon_energies=collect(range(0.0, 4.0; length=200)),
            fermi_energy=0.0,
            temperature=0.0,
        ),
        numerics=Numerics(broadening=0.06),
        observable=FullTensor(),
    )],
    execution = ExecutionOptions(fourier_backend="direct"),
    output = OutputOptions(output_root="results", system_name="sample"),
)
```

Each task has a unique ID and owns its physical inputs, numerical controls, and observable. `BZMesh` selects Integral execution, `KSlice` selects K-slice, and `KPath` selects the K-path domain. The current K-path registry exposes band structure. See the [user guide](../USER_GUIDE.md) for the full task registry and the [examples](../examples/tasks/) for runnable synthetic configurations.

`TaskConfig` accepts `copy_model::Bool = !(model isa NonorthogonalLocalizedInput)`: `NonorthogonalLocalizedInput` is shared by read-only reference by default (`cfg.model === input`, governed by its live `ScientificDataOwner`), while `copy_model = true` produces an independent deep copy with a fresh owner. `ModelInput`, `RealSpaceTBInput`, and `AnalyticKInput` retain defensive copying and reject `copy_model = false`; `sampling`, `tasks`, `execution`, and `output` are always copied.

## Public namespaces

For DC spin Hall conductivity (`SHC` or `SHCK`), supply `SpinHallParameters(fermi_energies=[0.0], temperature=0.0)`. For AC (`ACSHC` or `ACSHCK`), supply `ACSpinHallParameters(photon_energies=[0.43], fermi_energy=0.0, temperature=300.0, broadening_ev=0.02)`. Each slice takes a single energy. `read_spin_hall_result` identifies the scan through `quantity` (`:spin_hall_conductivity` or `:ac_spin_hall_conductivity`). See [spin Hall conductivity](SPIN_HALL_CONDUCTIVITY.md) for operator and output contracts.

The top-level facade exports grouped response configuration types (including `SpinHallParameters` and `ACSpinHallParameters`), typed observable selectors, result readers (`read_linear_transport_result`, `read_orbital_magnetization_result`, `read_spin_hall_result`), TOML task-input and template helpers (`read_task_input`, `resolve_task_input`, `explain_task_input`, `write_task_input_template`, `init_template`, `list_tasks`, `write_task_input_resolution`, `run_task_input`), `RunResult`, and `run`. Expert functionality is accessed through its owning qualified namespace:

- `WannierNLQG.SymmetryFoundation` owns crystal and magnetic symmetry, representations, detection, persistence, and real-space symmetry kernels.
- `WannierNLQG.WannierProjection` owns projection specifications, radial transforms, projection bases, WIN parsing, and symmetry-plan construction.
- `WannierNLQG.Symmetrization` owns existing-model symmetrization workflows.
- `WannierNLQG.Wannierization` owns ordinary and symmetry-adapted construction workflows.

The facade and expert namespace inventories are enforced by the API and structure checks.

## Wannierization configuration

`WannierizationConfig` contains exactly five immutable groups: `input`, `solver`, `checkpoint`, `runtime`, and `output`. Construct the group types through `WannierNLQG.Wannierization`; see the [configuration reference](WANNIERIZATION_CONFIG.md) and [Wannierization guide](WANNIERIZATION.md).

Generate projectability-disentangled (PDWF) templates with `--workflow-mode pdwf` or `pdwf_sawf`. Use `dis_proj_auto = true` or set manual thresholds. Construction accepts `:serial` or `:threads` with terminal checkpoints. Remove restart, periodic dump and iteration observer settings when migrating.

For a persistent symmetry-adapted run, select the canonical checkpoint suffix explicitly in the checkpoint group:

```julia
checkpoint_hdf5 = "checkpoint.wannierization.h5"
```

## Model, sampling, and outputs

- `ModelInput` selects one explicit model or Packed-operator route and records basis and real-space replica conventions.
- `WannierNLQG.IO.read_abacus_localized_input` and `WannierNLQG.IO.read_openmx_localized_input` share [nonorthogonal NAO normalization](NONORTHOGONAL_LOCALIZED.md). H/S-only models (`position_r = nothing`) support Band on `KPath`. `retain_raw = false` on `NonorthogonalLocalizedModel` omits raw copies and disables raw per-point diagnostics.
- `BZMesh`, `KSlice`, `KPath` and `KRegion` are distinct sampling domains. All 17 energy-dependent slice quantities require a one-element energy axis.
- Every response task writes under `output_root/<id>/`; root metadata indexes task results and compatible-data reuse.
- Public examples use synthetic inputs and write to temporary or explicit output roots. Their smoke meshes demonstrate the interface, not material convergence.

## Storage and validation boundaries

Readers validate the current mathematical wire contract, payload shape, units and required operator definitions. Unsupported or inconsistent data are rejected; diagnostic labels do not replace mathematical validation. Version-dependent storage behavior is documented in the [storage schema inventory](STORAGE_SCHEMAS.md) and the relevant workflow guide.

Package tests establish software regression coverage. They do not establish material-specific Numerical, Physics, or Production qualification.

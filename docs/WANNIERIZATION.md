# Wannierization

This guide describes the normalized TOML entry and its supported construction
workflows. Small examples demonstrate the interface, not material convergence.

## Entry and source selection

Use `Runtime.read_task_input(path)` followed by
`Runtime.run_task_input(input; record_directory=new_directory)`. Paths inside the
TOML resolve relative to that file, not the current working directory. `check/explain`
reports normalized requirements. There is no user `schema_version` or temporary WIN.
Only the documented normalized configuration keys are accepted.
The nested `[wannierization.*]` and `[symmetrization.*]` namespaces are rejected;
use the documented top-level tables.

The preparation workflows are `wannierization` with mode `ordinary` or
`symmetry_adapted` (plus projectability-disentangled templates `pdwf` / `pdwf_sawf`
via `init --workflow wannierization --workflow-mode`), projection-only `symmetrization`,
and `mesh_screening`.
Ordinary H/r may use external EIG/MMN/AMN. Without `[matrices]`, it uses `[source]`.
SAWF, full output and extended task dependencies require one complete native source;
external and native matrices cannot be mixed or selected by file-existence fallback.
See the templates under `examples/text_input/` and [normalized input](NORMALIZED_INPUTS.md).

## Projectability-disentangled Wannierization (PDWF)

Projectability-disentangled Wannierization (Qiao, Pizzi, & Marzari, *npj Comput. Mater.*
**9**, 208 (2023); combined with two-stage disentanglement after Souza, Marzari, &
Vanderbilt, *Phys. Rev. B* **65**, 035109 (2001)) is supported across both external
`EIG/MMN/AMN` inputs and native plane-wave PAW projection generation routes.
PDWF requires `initialization = "amn"` and valid external AMN or native PAW projections. Choosing `"random"` triggers `PROJECTABILITY_INPUT_PRECONDITION`.

- **Raw pre-Löwdin projectability**: Band projectabilities
  `p_{n,k} = sum_{j=1}^{N_proj} |A_{n,j}^{(k)}|^2` are evaluated directly on the raw
  projection matrix `A^{(k)}` prior to Löwdin orthogonalization, enforcing finiteness,
  non-negativity, and the per-entry physical upper bound `|A_{n,j}^{(k)}|^2 <= 1 + 1e-2`
  (because trial orbitals are generally non-orthogonal across `j`, the summed `p_{n,k}`
  may exceed `1` and is clamped to `[0, 1]` solely during multi-Otsu histogram binning).
- **Window set algebra**:
  - Outer window `O_k = E_out(k) ∩ P_out(k)` where `P_out(k) = {n : p_{n,k} >= dis_proj_min}`;
  - Frozen window `F_k = E_froz(k) ∪ X_froz(k) ∪ P_froz(k)` where `P_froz(k) = {n : p_{n,k} >= dis_proj_max}`;
  - Fail-fast validation rejects any k-point violating `F_k ⊆ O_k`, `|O_k| >= N_w`, or `|F_k| <= N_w`.
- **Automatic multi-Otsu thresholds (`dis_proj_auto = true`)**: A pure-Julia deterministic
  3-class (256-bin) multi-Otsu selector (with exact 2-class bimodal fallback) chooses
  `(dis_proj_min, dis_proj_max)` from candidate projectabilities in `E_out`. `dis_proj_auto = true`
  is strictly mutually exclusive with manual `dis_proj_min` / `dis_proj_max`. Resolved
  numeric thresholds `(dis_proj_min, dis_proj_max)` are written into `effective_config.toml`
  (replacing `dis_proj_auto` for `0.0` replay), while threshold provenance and
  source-attribution JSON diagnostics (`pdwf_diagnostics_json`) are recorded in qualification
  summaries and terminal HDF5 checkpoints.
- **SAWF representation closure**: Before SAWF compatibility checks, automatic
  `band_block_labels` expansion is disabled for PDWF masks. Both explicit
  `wannierization_mode = :symmetry_adapted` and `:auto` enforce `report.passed === true`
  unconditionally; one finalized mask set is shared by native PAW qualification,
  representation validation, solver, qualification summaries, and checkpoint persistence.

## Solver and accepted state

Ordinary and constrained SAWF use the promoted `WannierNLQGWannier` engine
(star-projected SMV disentanglement and Fletcher–Reeves MV localization with
magnetic Type-I–IV frame covariance). Use `amn` for PDWF. Other solves can also use `random`.

`initialization = "restart"` and `recovery = "export"` are retired on the active
fast-engine construction path and rejected at preflight. Independent `fixed_subspace`,
free algorithm profiles, polar optimizer, joint scheduling, and MPI-parallel
Wannierization construction (`parallel = :mpi`) are retired/rejected; active
construction accepts `:serial` or `:threads` in one process. Remove any
`iteration_observer` callback. With `:strict_hold`, reaching the Z iteration
limit without convergence leaves localization at `NOT_RUN`. Internal U fixed-Z projectors, FR
conjugate directions, descent fallback, line search and polar matrix
decomposition/retraction safeguards remain.

The normalized `[solver]` defaults are `dis_num_iter=200`, `dis_conv_tol=1e-10`,
`dis_conv_window=3`, `num_iter=500`, `conv_tol=1e-10`, `conv_window=3`.
Z uses relative objective changes; U uses absolute spread changes in angstrom squared.
A U convergence window of at most one disables that early-stop criterion; the Z window
must be positive. Zero stage budgets skip the corresponding optimization, not requested
export. Skipped, inapplicable, exhausted and converged states remain distinct.

`[output]` defaults to `num_print_cycles=1`, `num_dump_cycles=0`.
Periodic mid-solve checkpoint dumping (`num_dump_cycles > 0`) is rejected by the
active fast-engine construction path; only terminal checkpoint persistence
(`checkpoint_hdf5`) is written after solve completion. Export failure is reported explicitly; the legacy restart continuation and export-only
recovery path are retired on the active fast-engine path, and offline checkpoint
export is limited to supported accepted states. To repeat a solve, start
from the original inputs and omit `restart_hdf5`. For PDWF, retain `initialization = "amn"`
and supply external AMN or native projections.
See the [checkpoint settings](WANNIERIZATION_CONFIG.md).

The previous `StarCovariantPAWGauge` and `wavefunction_gauge_hdf5` artifact
route is retired, including `prepare_paw_scdm_input_artifact`. Regenerate
projections from a supported native source or provide ordinary external matrices.

## Operators, symmetry and migration

### Task-derived selection and canonical union

The task selection denotes required mathematical operators, not permission to
run a response during Wannierization. Resolve the requested task/method pairs
through the current Core registry and form one deterministic source/operator
union. Unsupported requests and missing source data remain errors.

### Complete supported task dependencies

The executable dependency inventory is
[`Core/OperatorTaskRequirements.jl`](../lib/WannierNLQGBase/src/Core/OperatorTaskRequirements.jl),
shared with Runtime consumption and checked against the live response registry.

H/r is the default output. `full` and `operator_tasks` are mutually exclusive; task
requirements are unioned before native loading/generation, and do not run responses.
Reuse of native matrices requires validation against the new inputs. A synthetic VASP full/task run is not an independent PAW oracle.

Projection handles its declared TB or Packed H/r inventory. Unsupported Packed
operators are rejected, never dropped while claiming the full package was processed.
SAWF operation selection requires a closed subgroup and persists parent numbering and
representation identity. It does not unify workflow-specific symmetry detection.

The default embedded checkpoint wire is 3.0. Optional referenced storage uses
wire 3.1 and an explicitly bound retained source root; see
[normalized checkpoint storage](NORMALIZED_WANNIERIZATION_INPUT.md).
Public readers require the current checkpoint format. Preserve original inputs
and use the current writer to create a new checkpoint; incompatible stored state
is rejected. See [checkpoint contracts](WANNIERIZATION_PLAN_MIGRATION.md).

## Human and structured reports

The native `.out` file contains solver progress, centers and spreads, final status
and timing. Its `[VALIDATION]` section summarizes PASS, FAIL and unavailable check
counts and groups repeated warning/error messages. A FAIL or unavailable result
remains visible; successful execution does not turn it into a passing check.

The adjacent `.json` file retains every validation entry at full precision under
`validation.checks`, with warning/error messages and contexts under
`validation.warnings` and `validation.errors`. Optional final symmetry results,
metric conventions, thresholds and recorded statuses remain under
`validation.tb_symmetry`. The `.out` summary names this JSON file for detailed
inspection; presentation rounding does not alter the JSON values.

When requested, `[TB SYMMETRY]` uses short check names, separate units and aligned
Value/Limit/Status columns. A failed symmetry measurement and a nonconverged
solver remain separate from execution or file-writing errors.

## Qualification

Validate the input data, operator inventory and convergence for each calculation.
Synthetic fixtures and scalar SAWF examples cannot establish accuracy for
arbitrary spinor or PAW materials.

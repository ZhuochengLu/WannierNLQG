# Text input examples

Run from any working directory with the package project selected:

```sh
julia --project=PACKAGE PACKAGE/scripts/wanniernlqg.jl check INPUT.toml
julia --project=PACKAGE PACKAGE/scripts/wanniernlqg.jl explain INPUT.toml
julia --project=PACKAGE PACKAGE/scripts/wanniernlqg.jl run INPUT.toml --records RECORDS
```

The three response files use the existing synthetic TB. The step example expands
to 0, 0.3, 0.6, 0.9 eV; the Fermi example is a three-point LT scan.
`band-quickstart.toml` provides a clean Hermitian band-structure quickstart on
`closed_tb.dat`, while `band-column-nodes.toml` exercises a nonadjacent repeated
point and an out-of-BZ point.

The preparation templates are produced by the public `init --workflow` command
(`wannierization` in `ordinary`, `symmetry_adapted`, `pdwf`, or `pdwf_sawf`
modes, projection-only `symmetrization`, and `mesh_screening`). Their
seed/source files are placeholders to replace with qualified actual inputs;
they are not material benchmarks. SAWF requires its existing representation, and
projection symmetrization remains a separate workflow with its own operator and
threshold contracts. No implicit pipeline is run.

See [the full input contract](../../docs/TEXT_INPUT.md) for defaults, units,
explicit native PAW provider selection and effective-file replay.

## Current preparation workflows

Use `{ordinary,sawf,projection,mesh}-{qe,vasp}.toml` (or generate fresh starter
files with `scripts/wanniernlqg.jl init ... --workflow ...`) for the native
preparation workflows. These are templates requiring one consistent native
dataset, not material results. `wannierization-ordinary.toml` is the explicit
external-basic EIG/MMN/AMN route. See
[workflow templates and API migration](../../docs/PLAN_FINISHING_GUIDE.md) for
source demands, canonical Julia stage controls, explicit migration and
qualification boundaries. QE full requires spinor coefficients.

# Documentation

This index covers WannierNLQG 1.3.0. Start with the user guide and input reference, then choose a workflow or calculation guide below.

## Get started

- [Installation and precompilation](PRECOMPILATION.md)
- [User guide](../USER_GUIDE.md): task configuration, execution and output
- [TOML input and CLI](TEXT_INPUT.md) and [unified input overview](TEXT_INPUT_UNIFICATION.md)
- [Julia API](PUBLIC_API.md), [numerical controls](NUMERICAL_CONTROLS.md), and [task examples](../examples/tasks/)
- [Public interface and migration notes](../API_BREAKING_CHANGES.md)

## Models and sampling

- [User-defined tight-binding and analytical models](NATIVE_MODELS.md)
- [Nonorthogonal localized inputs](NONORTHOGONAL_LOCALIZED.md)
- [K-point domains and adaptive integration](ADAPTIVE_INTEGRATION.md)
- [Mesh screening](MESH_SCREENING.md)
- [Geometry options and Wannier mesh inputs](GEOMETRY_OPTIONS_MIGRATION.md)

## Calculations and workflows

- [Band structures](BAND_STRUCTURE.md)
- [Linear transport, optics and orbital magnetization](LINEAR_AND_ORBITAL_RESPONSES.md)
- [Berry-curvature dipole and quadrupole DC Hall conductivity](BCD_BCQ.md)
- [Spin Hall conductivity](SPIN_HALL_CONDUCTIVITY.md)
- [Second-harmonic generation](SECOND_HARMONIC_GENERATION.md)
- [Jerk current and third-harmonic generation](THIRD_ORDER_RESPONSES.md)
- [Finite-q optical links](FINITE_Q_OPTICAL_LINKS.md)
- [Response k-mesh symmetry](RESPONSE_KMESH_SYMMETRY.md)
- [Wannier construction](WANNIERIZATION.md), [configuration reference](WANNIERIZATION_CONFIG.md), and [normalized Wannierization inputs](NORMALIZED_WANNIERIZATION_INPUT.md)
- [Wannier operator symmetrization](SYMMETRIZATION.md)
- [Projection-representation search](PROJECTION_REPRESENTATION_SEARCHER.md)
- [PAW/USPP band-frame transform](PAW_BAND_FRAME_TRANSFORM.md)
- [Visualization](VISUALIZATION.md)
- [Theory and conventions](../theory/README.md)

## Reference and development

- [Normalized inputs and checkpoints](NORMALIZED_INPUTS.md) and [storage schemas](STORAGE_SCHEMAS.md)
- [Model delivery](MODEL_DELIVERY.md), [ordinary calculation policy](ORDINARY_CALCULATION_POLICY.md), and [response qualification](RESPONSE_QUALIFICATION.md)
- [Magnetic point-group convention](MAGNETIC_POINT_GROUP_GUIDE.md) and [normative identity specification](MAGNETIC_POINT_GROUP_CONVENTION.md)
- [Historical export recovery notes](EXPORT_RECOVERY.md) and [workflow templates and API migration](PLAN_FINISHING_GUIDE.md)
- [Release notes](RELEASE_NOTES.md) and [changelog](../CHANGELOG.md)
- [Contributor guide](DEVELOPMENT.md), [architecture](ARCHITECTURE.md), [implementation inventory](ARCHITECTURE_IMPLEMENTATION_INVENTORY.md), [source distribution](SOURCE_DISTRIBUTION.md), and [release procedure](RELEASING.md)

Material-specific campaigns, private diagnostics, and release evidence are not part of the public source tree. Public package tests and examples use repository-owned synthetic fixtures.

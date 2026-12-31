# Spin Hall Conductivity

WannierNLQG computes DC and AC intrinsic and magnetic spin Hall conductivity (SHC) tensors $\sigma_{\alpha\beta}^{\gamma}$ on uniform Brillouin-zone meshes (`BZMesh`) and reciprocal-space planes (`KSlice`) using the `Conventional` method.

See [the theoretical reference](../theory/SpinHallConductivity.md) for the exact Kubo formulas, Pauli spin-velocity vertex definition, unit conversions, and dual-channel magnetic point-group transformation laws.

## Task names, dimensions, and units

| Quantity / label | Sampling | Tensor indices | Output units |
| --- | --- | --- | --- |
| `SHC` / `ACSHC` | `BZMesh` (`spatial_dimension = 3`) | $(\alpha, \beta, \gamma)$, $\alpha,\beta \in \{1..3\}$, $\gamma \in \{1..3\}$ (27 components) | $(\hbar/2e)\,\mathrm{S/m}$ |
| `SHC` / `ACSHC` | `BZMesh` (`spatial_dimension = 2`) | $(\alpha, \beta, \gamma)$, $\alpha,\beta \in \{1..2\}$, $\gamma \in \{1..3\}$ (12 components) | $(\hbar/2e)\,\mathrm{S}$ (sheet $\sigma^{\mathrm{2D}} = L_z \sigma^{\mathrm{3D}}$) |
| `SHC` / `ACSHC` | `BZMesh` (`spatial_dimension = 1`) | $(\alpha, \beta, \gamma)$, $\alpha,\beta \in \{1\}$, $\gamma \in \{1..3\}$ (3 components) | $(\hbar/2e)\,\mathrm{S\cdot m}$ |
| `SHCK` / `ACSHCK` | `KSlice` (`spatial_dimension = 2` or `3`) | Single $(\alpha, \beta, \gamma)$ with $\alpha,\beta \in \{1..d\}$, $\gamma \in \{1..3\}$ | $(\hbar/2e)\,\mathrm{S\cdot m^2}$ |

Universal unit conversion:

$$
1\,(\hbar/e)\,(\Omega\cdot\mathrm{cm})^{-1} = 200\,(\hbar/2e)\,\mathrm{S/m}.
$$

For 2D K-slice calculations with `spatial_dimension = 2` and spin polarization $\gamma = 3$ (such as `component = [1, 2, 3]` for $\sigma_{xy}^{z}$), the third axis is treated as the spin-polarization axis rather than a third spatial axis, preserving `spatial_dimension = 2` end-to-end across TOML parsing, runtime execution, and output metadata.

## Choosing the scan axis

| Quantity | Parameter type | Scan in eV | Broadening in eV |
| --- | --- | --- | --- |
| `spin_hall_conductivity` | `SpinHallParameters` | Strictly increasing `fermi_energies` | Optional `broadening_ev >= 0`, default `0.0` |
| `ac_spin_hall_conductivity` | `ACSpinHallParameters` | Nonnegative `photon_energies` at fixed `fermi_energy` | Required `broadening_ev > 0` |

Both tasks require a nonnegative `temperature` in K and finite physical inputs. An integral accepts a nonempty axis. Use exactly one Fermi energy for `SHCK` or one photon energy for `ACSHCK`. The AC task accepts zero photon energy at positive broadening and preserves the supplied photon order.

```julia
using WannierNLQG

# DC scan over chemical potential on a 2D model (sheet conductivity in (hbar/2e) S)
cfg_dc = TaskConfig(
    model = native_spin_model,
    sampling = BZMesh(k_mesh = (24, 24), spatial_dimension = 2),
    tasks = [
        TaskSpec(
            id = "shc_dc",
            quantity = "SHC",
            method = "Conventional",
            physics = SpinHallParameters(
                fermi_energies = [-0.5, 0.0, 0.5],
                temperature = 0.0,
                broadening_ev = 0.0,
                input_semantics = :defined_finite_model,
            ),
            observable = FullTensor(),
        ),
    ],
    execution = ExecutionOptions(fourier_backend = "direct"),
    output = OutputOptions(output_root = "results_shc_dc", system_name = "sample"),
)

res_dc = WannierNLQG.run(cfg_dc)
table = read_spin_hall_result(joinpath("results_shc_dc", "shc_dc"))
```

```julia
# AC spectrum at fixed Fermi level with finite broadening
ac_physics = ACSpinHallParameters(
    photon_energies = [0.0, 0.5, 1.0, 1.5],
    fermi_energy = 0.0,
    temperature = 0.0,
    broadening_ev = 0.05,
    input_semantics = :complete_spin_velocity,
)
ac_task = TaskSpec(id = "spectrum", quantity = "ACSHC", physics = ac_physics, observable = FullTensor())
```

## Operator requirements and `input_semantics`

- `:complete_spin_velocity` (default): requires the complete six-operator chain `hamiltonian`, `position`, `spin`, `spin_times_hamiltonian`, `spin_times_position`, and `spin_times_hamiltonian_position` with full $sHu$/$sIu$ external-band terms, supplied by a qualified spin-velocity Packed `.h5` operator bundle or explicit six-operator native model input. Legacy text-TB / `.spn`+`.chk`+`.eig`+`.mmn` seed inputs omit external-band $sHu$/$sIu$ contributions and are rejected under `:complete_spin_velocity`.
- `:defined_finite_model`: requires `hamiltonian`, `position`, and `spin` only (from a spin-capable Packed `.h5` bundle, legacy text TB with explicit `spin_enabled = true`, `spin_file`, and `checkpoint_file`, or native spin model), constructing $J_{\sigma}^{\alpha\gamma} = \frac{1}{2}\{v_{\alpha}, \sigma^{\gamma}\}$ within the declared closed finite model subspace.

Numerical controls accept `gap_tolerance` (default `1e-10` eV; exact degeneracies are grouped at $32\epsilon_{\mathrm{FP64}}\max(1, \max_n |\epsilon_n|)$ while unresolved small gaps below `gap_tolerance` fail fast) and, for `:complete_spin_velocity`, `denominator_regularization` (default `0.001` eV).

## TOML input and CLI templates

Use `SHC` and `ACSHC` for a shared mesh. For a slice, `SHCK` and `ACSHCK` imply `k_slice` individually or together. You can also specify `--sampling k_slice` explicitly. Until you fill in the required physical inputs, `check` reports pending fields and exits with code 2.

```bash
julia --project=/path/to/package /path/to/package/scripts/wanniernlqg.jl init shc.toml --task SHC,ACSHC --sampling bz_mesh
julia --project=/path/to/package /path/to/package/scripts/wanniernlqg.jl init dc_map.toml --task SHCK
julia --project=/path/to/package /path/to/package/scripts/wanniernlqg.jl init ac_map.toml --task ACSHCK --sampling k_slice
julia --project=/path/to/package /path/to/package/scripts/wanniernlqg.jl list-tasks --sampling bz_mesh
```

In TOML, DC tasks set `fermi_energies_ev` and `temperature_k` (with optional `broadening_ev` and `input_semantics`), while AC tasks set `photon_energies_ev`, `fermi_energy_ev`, `temperature_k`, and positive `broadening_ev`. Mixing DC and AC keys in one task is rejected.

## Magnetic point-group symmetry

Both quantities use the same [response k-mesh symmetry](RESPONSE_KMESH_SYMMETRY.md) rules. IBZ symmetry reduction projects the $\mathcal{T}$-even intrinsic (`i-type`) and $\mathcal{T}$-odd magnetic/dissipative (`c-type`) Kubo channels independently before combining them, allowing comparison with full-BZ evaluation at finite broadening $\eta > 0$ and finite AC frequency $\omega > 0$. Slice reports leave the sampled values unchanged.

## Result files and readback

| Task | Table | Energy coordinate or scalar header | Metadata |
| --- | --- | --- | --- |
| `SHC` | `spin_hall_conductivity.dat` | `mu_eV` | `spin_hall_metadata.txt` |
| `SHCK` | `spin_hall_conductivity_kslice.dat` | `# mu_eV=...` | `spin_hall_metadata.txt` |
| `ACSHC` | `ac_spin_hall_conductivity.dat` | `energy_eV` | `ac_spin_hall_metadata.txt` |
| `ACSHCK` | `ac_spin_hall_conductivity_kslice.dat` | `# energy_eV=...` | `ac_spin_hall_metadata.txt` |

Tables use schema `wanniernlqg.spin-hall-conductivity/1.0` and default to 17 digits for lossless complex readback. `# quantity=...` identifies the scan. Integral tables declare `fermi_energies_count` or `photon_energies_count`. Slice tables declare `kpoints_count` and use `kx ky kz` coordinates.

`read_spin_hall_result(task_dir_or_file)` accepts a direct path or a directory with exactly one of the four tables. It checks canonical names against the quantity and scope, verifies axis labels, counts, units and component bounds, and returns `quantity` as a symbol. `axis` contains energies in eV, including a one-element vector for a slice. Use `values` for complex components in the reported units.

# Spin Hall Conductivity

## Physical definition

The spin Hall conductivity (SHC) tensor $\sigma_{\alpha\beta}^{\gamma}$ describes the linear-response spin current density $J_{\sigma,\alpha}^{\gamma}$ polarized along Cartesian spin axis $\gamma \in \{x, y, z\}$ flowing along spatial axis $\alpha \in \{1, \dots, d\}$ induced by an electric field $E_{\beta}$ applied along spatial axis $\beta \in \{1, \dots, d\}$:

$$
J_{\sigma,\alpha}^{\gamma}(\omega) = \sum_{\beta=1}^{d} \sigma_{\alpha\beta}^{\gamma}(\omega) E_{\beta}(\omega).
$$

Here $\alpha, \beta \in \{1, \dots, d\}$ span the $d$ spatial Cartesian axes (`spatial_dimension`) and $\gamma \in \{1, 2, 3\}$ spans the three Cartesian spin-polarization axes independently of $d$. The complete tensor therefore has $3d^2$ ordered components: 27 in 3D, 12 in 2D, and 3 in 1D.

## Pauli spin-velocity vertex and single SI prefactor

The underlying spin-velocity operator in WannierNLQG uses the dimensionless Pauli matrix $\sigma^{\gamma}$ (eigenvalues $\pm 1$):

$$
J_{\sigma}^{\alpha\gamma} = \frac{1}{2}\left\{ v_{\alpha}, \sigma^{\gamma} \right\},
\qquad
\hbar J_{\sigma,nm}^{\alpha\gamma}(\mathbf{k}) = \frac{1}{2}\left\{ \hbar v_{\alpha}, \sigma^{\gamma} \right\}_{nm}(\mathbf{k}).
$$

The physical spin-angular-momentum factor $\hbar/2$ and carrier charge $q_e = -e$ are applied exactly once in the spin Hall conductivity SI prefactor. No extra $\hbar/2$ is inserted into the matrix-element layer.

## Kubo interband formula (DC and AC)

The DC quantity `spin_hall_conductivity` (`SHC`) scans the chemical potential at zero photon energy. The AC quantity `ac_spin_hall_conductivity` (`ACSHC`) scans photon energy at fixed chemical potential with positive broadening. Their single-energy slices are `SHCK` and `ACSHCK`. Both scans use the same spectral subspaces and magnetic symmetry channels. The complete spin-velocity prescription requires six operators. The finite-model prescription constructs the vertex within the specified subspace. For each block pair with unequal occupations, the frequency factors depend only on the energy gap, occupation difference and complex frequency, so all Cartesian components share them.

Let $\epsilon_{n\mathbf{k}}$ and $f_{n\mathbf{k}} = f(\epsilon_{n\mathbf{k}} - \mu, T)$ denote the band energies and Fermi-Dirac occupations, with $f_{nm} = f_{n\mathbf{k}} - f_{m\mathbf{k}}$ and positive interblock energy gap $\Delta_{mn} = \epsilon_{m\mathbf{k}} - \epsilon_{n\mathbf{k}} > 0$ for $I < J$ ($n \in I$, $m \in J$). Define the complex frequency argument

$$
z = \begin{cases}
i\eta, & \text{DC regime } (\omega = 0,\ \eta \ge 0), \\
\hbar\omega + i\eta, & \text{AC regime } (\hbar\omega \ge 0,\ \eta > 0),
\end{cases}
$$

and the spin-velocity / charge-velocity numerator

$$
M_{nm}^{\alpha\beta;\gamma}(\mathbf{k}) = \langle u_{n\mathbf{k}} | \hbar J_{\sigma}^{\alpha\gamma} | u_{m\mathbf{k}} \rangle \langle u_{m\mathbf{k}} | \hbar v_{\beta} | u_{n\mathbf{k}} \rangle.
$$

Following Qiao et al. (2018) and Ryoo, Park, and Souza (2019), the interband Kubo spin Hall conductivity expressed in SI units of $(\hbar / 2e)\,\mathrm{S/m}$, written explicitly in terms of distinct spectral blocks $I < J$ (grouping exact numerical degeneracies within $\varepsilon_{\mathrm{exact}} = 32\epsilon_{\mathrm{FP64}}\max(1, \max_n |\epsilon_{n\mathbf{k}}|)$ to preserve exact $U(d_I)$ gauge invariance and failing fast with `SPECTRAL_CROSS_BLOCK_GAP_UNRESOLVED` if distinct blocks satisfy $\varepsilon_{\mathrm{exact}} < \Delta_{mn} \le \varepsilon_{\mathrm{gap}}$; at $T = 0$ with $\epsilon_{n\mathbf{k}} = \mu$, the occupation uses $f = 1/2$) and decomposed into its two time-reversal channels, is

$$
\sigma_{\alpha\beta}^{\gamma}(z, \mu) = \sigma_{\alpha\beta}^{\gamma,(i)}(z, \mu) + \sigma_{\alpha\beta}^{\gamma,(c)}(z, \mu),
$$

where

$$
\sigma_{\alpha\beta}^{\gamma,(i)}(z, \mu)
= -\frac{2e^2}{\hbar} \int_{\mathrm{BZ}} [d\mathbf{k}] \sum_{I < J} \sum_{n \in I,\, m \in J}
\frac{f_{nm}}{\Delta_{mn}^2 - z^2}\,\mathrm{Im}\!\left[M_{nm}^{\alpha\beta;\gamma}(\mathbf{k})\right],
$$

$$
\sigma_{\alpha\beta}^{\gamma,(c)}(z, \mu)
= +\frac{2i e^2}{\hbar} \int_{\mathrm{BZ}} [d\mathbf{k}] \sum_{I < J} \sum_{n \in I,\, m \in J}
\frac{f_{nm}\,z}{\Delta_{mn}(\Delta_{mn}^2 - z^2)}\,\mathrm{Re}\!\left[M_{nm}^{\alpha\beta;\gamma}(\mathbf{k})\right].
$$

In the clean static limit ($z = 0$, DC with $\eta = 0$), $\sigma_{\alpha\beta}^{\gamma,(c)} = 0$ identically and $\sigma_{\alpha\beta}^{\gamma,(i)}$ reduces to the intrinsic spin Berry curvature Fermi-sea integral:

$$
\sigma_{\alpha\beta}^{\gamma,\mathrm{DC}}(\mu, \eta=0)
= -\frac{2e^2}{\hbar} \int_{\mathrm{BZ}} [d\mathbf{k}] \sum_{I < J} \sum_{n \in I,\, m \in J}
\frac{f_{nm}}{\Delta_{mn}^2}\,\mathrm{Im}\!\left[M_{nm}^{\alpha\beta;\gamma}(\mathbf{k})\right]
= \frac{e^2}{\hbar} \int_{\mathrm{BZ}} [d\mathbf{k}] \sum_{n} f_{n\mathbf{k}}\,\Omega_{n,\alpha\beta}^{\gamma}(\mathbf{k}),
$$

with spin Berry curvature

$$
\Omega_{n,\alpha\beta}^{\gamma}(\mathbf{k}) = -2\,\mathrm{Im}\sum_{\epsilon_m \neq \epsilon_n}
\frac{\langle u_{n\mathbf{k}} | \hbar J_{\sigma}^{\alpha\gamma} | u_{m\mathbf{k}} \rangle \langle u_{m\mathbf{k}} | \hbar v_{\beta} | u_{n\mathbf{k}} \rangle}{(\epsilon_{n\mathbf{k}} - \epsilon_{m\mathbf{k}})^2}.
$$

In the DC broadened limit ($z = i\eta$, $\eta > 0$), $\sigma^{(c)}$ is real and proportional to $-\eta / [\Delta_{mn}(\Delta_{mn}^2 + \eta^2)]$, while in the AC regime ($z = \hbar\omega + i\eta$, $\eta > 0$), both $\sigma^{(i)}$ and $\sigma^{(c)}$ acquire real and imaginary parts because the complex denominators $(\Delta_{mn}^2 - z^2)^{-1}$ and $i z / [\Delta_{mn}(\Delta_{mn}^2 - z^2)]$ are complex.

## Units and dimensional conventions

- **3D bulk `BZMesh` integral**: $(\hbar / 2e)\,\mathrm{S/m}$, normalized by the unit-cell volume $\Omega$.
- **2D sheet `BZMesh` integral**: $(\hbar / 2e)\,\mathrm{S}$, defined explicitly by $\sigma_{\alpha\beta}^{\gamma,\mathrm{2D}} = L_z \sigma_{\alpha\beta}^{\gamma,\mathrm{3D}}$ (normalized by the in-plane area $A_{\mathrm{2D}}$). For a 2D quantum spin Hall insulator with spin Chern numbers $C_{\uparrow} = +1$ and $C_{\downarrow} = -1$, the quantized gapped DC sheet conductivity is $\sigma_{xy}^{z,\mathrm{2D}} = \frac{\hbar}{2e}\frac{2e^2}{h}$. The output reports numerical values in units of $(\hbar/2e)\,\mathrm{S}$.
- **1D line `BZMesh` integral**: $(\hbar / 2e)\,\mathrm{S\cdot m}$, normalized by the cell length $L_1$.
- **`KSlice` integrand**: unweighted local k-space integrand in $(\hbar / 2e)\,\mathrm{S\cdot m^2}$ (averaging over a full periodic 3D BZ mesh and dividing by $\Omega$ in $\mathrm{m}^3$ recovers the 3D integral).
- **Universal unit conversion**:

$$
1\,(\hbar/e)\,(\Omega\cdot\mathrm{cm})^{-1} = 200\,(\hbar/2e)\,\mathrm{S/m}.
$$

Replacing the Pauli matrix $\sigma^{\gamma}$ by the identity operator $\mathbb{1}$ on a closed finite model satisfies $\sigma_{\alpha\beta}^{\mathbb{1},\mathrm{SHC}}(\omega) = -\sigma_{\alpha\beta}^{\mathrm{inter,LOR}}(\omega)$, reflecting the opposite sign of the spin-current vertex factor $+\hbar/2$ relative to the electron charge current factor $-e$.

## Complete spin-velocity operator chain versus finite-model truncation

In an ab initio Wannier subspace embedded in a larger Hilbert space, evaluating $\langle u_{n\mathbf{k}} | \frac{1}{2}\{v_{\alpha}, \sigma^{\gamma}\} | u_{m\mathbf{k}} \rangle$ exactly requires the six real-space operators $H(\mathbf{R}), \mathbf{r}(\mathbf{R}), \boldsymbol{\sigma}(\mathbf{R}), (\boldsymbol{\sigma}H)(\mathbf{R}), (\boldsymbol{\sigma}\mathbf{r})(\mathbf{R}), (\boldsymbol{\sigma}H\mathbf{r})(\mathbf{R})$, where $\boldsymbol{\sigma} = (\sigma^x, \sigma^y, \sigma^z)$ is the dimensionless Pauli spin vector (the full $sHu$ / $sIu$ chain of Ryoo, Park, and Souza, 2019).

WannierNLQG distinguishes two explicit `input_semantics` modes and never silently downgrades one to the other:

1. `:complete_spin_velocity` (default): requires the complete six-operator spin-velocity chain with full $sHu$/$sIu$ terms (a qualified Packed HDF5 operator bundle or explicit six-operator native model); legacy text-TB/seed inputs without full $sHu$/$sIu$ provenance and bundles missing $(\boldsymbol{\sigma}H)(\mathbf{R})$, $(\boldsymbol{\sigma}\mathbf{r})(\mathbf{R})$, or $(\boldsymbol{\sigma}H\mathbf{r})(\mathbf{R})$ fail fast.
2. `:defined_finite_model`: evaluates $J_{\sigma}^{\alpha\gamma} = \frac{1}{2}\{v_{\alpha}, \sigma^{\gamma}\}$ directly inside the declared closed finite Hilbert space from $H$, $\mathbf{r}$, and $\boldsymbol{\sigma}$ alone (whether specified as real-space matrix elements of $\mathbf{R}$ or analytically in $\mathbf{k}$-space). This mode is exact for closed tight-binding or analytic models whose Hilbert space has no external bands.

## Magnetic point-group symmetry (dual i-type / c-type channels)

Under a magnetic point-group operation $g = (R, \eta_g)$ with Cartesian rotation $R \in O(3)$ and time-reversal parity $\eta_g = +1$ (unitary) or $\eta_g = -1$ (antiunitary):

- The velocity $v_{\beta}$ is a polar $\mathcal{T}$-odd vector, transforming as $\eta_g R_{\beta b} v_b$.
- The Pauli spin operator $\sigma^{\gamma}$ is an axial $\mathcal{T}$-odd pseudovector, transforming as $\eta_g \det(R) R_{\gamma c} \sigma^c$.
- Consequently, the spin-velocity operator $J_{\sigma}^{\alpha\gamma} = \frac{1}{2}\{v_{\alpha}, \sigma^{\gamma}\}$ is **$\mathcal{T}$-even** and transforms as $\det(R) R_{\alpha a} R_{\gamma c} J_{\sigma}^{ac}$.

Therefore the two Kubo channels transform independently as:

- **`i-type` channel** ($\mathrm{Im}\,M_{nm}$, intrinsic spin Berry curvature, $\mathcal{T}$-even):

$$
\sigma_{\alpha\beta}^{\gamma,(i)} \longmapsto \det(R)\, R_{\alpha a} R_{\beta b} R_{\gamma c}\, \sigma_{ab}^{c,(i)},
$$

which is **allowed in nonmagnetic time-reversal-invariant crystals**.

- **`c-type` channel** ($\mathrm{Re}\,M_{nm}$, magnetic/dissipative channel, $\mathcal{T}$-odd):

$$
\sigma_{\alpha\beta}^{\gamma,(c)} \longmapsto \eta_g \det(R)\, R_{\alpha a} R_{\beta b} R_{\gamma c}\, \sigma_{ab}^{c,(c)},
$$

which vanishes in nonmagnetic ($\mathcal{T}$-invariant) crystals and is generally allowed in magnetic crystals.

Because finite broadening $\eta > 0$ or AC frequencies $\omega > 0$ mix both `i-type` and `c-type` channels into both $\mathrm{Re}\,\sigma_{\alpha\beta}^{\gamma}(\omega)$ and $\mathrm{Im}\,\sigma_{\alpha\beta}^{\gamma}(\omega)$, irreducible Brillouin-zone (IBZ) symmetry reduction projects the `i-type` and `c-type` channels separately before recombining them.

## References

- J. Qiao, J. Zhou, Z. Yuan, and W. Zhao, *Calculation of intrinsic spin Hall conductivity by Wannier interpolation*, Phys. Rev. B **98**, 214402 (2018).
- J. H. Ryoo, C.-H. Park, and I. Souza, *Computation of intrinsic spin Hall conductivities from first principles using maximally localized Wannier functions*, Phys. Rev. B **99**, 235113 (2019).

# ConstitutiveModels.jl

Material models for RunToSolve's finite element packages. It supersedes
[StressStrainCurves.jl](https://github.com/runtosolve/StressStrainCurves.jl), whose curve models
(written by Damir Akchurin) are carried over unchanged, and it is the home of the three-dimensional
material models used by [SolidFiniteElement.jl](https://github.com/runtosolve/SolidFiniteElement.jl)
and [RunMyFEA.jl](https://github.com/runtosolve/RunMyFEA.jl).

## Stress–strain curves

Monotonic engineering curves sampled at points `ϵ`, `σ`:

- `YunGardner2017(E, Fy, Fu, εsh, εu, ε)` hot-rolled carbon steel (Yun & Gardner 2017),
- `Rasmussen2003StainlessSteel(E0, σ02, σu, εu, n, σ)` and `Rasmussen2003(E, σ02, σu, n, σ)` for stainless steel and aluminium,
- `WoodPerpCompression(E_T, fcp; ε_plateau, hardening, ε_densify, E_densify)` wood crushed perpendicular to the grain: linear, plateau, densification.

`IsotropicHardening(curve, E)` converts a curve into the plastic-strain hardening table used by the
solid and shell element packages (true stress and strain, plastic strain `ε − σ/E`), and
`calculate_true_stress_strain(curve)` gives the true curve. `stressstrainplot(curve)` is a Makie recipe.

## Solid materials

Every material subtypes `SolidMaterial` and offers `initial_state(mat)`,
`return_mapping(mat, ε, state) -> (σ, Cep, new_state)` (stress, consistent tangent, state for a
total small strain `ε::SymmetricTensor{2,3}`) and `elastic_tangent(mat)`, with
`wave_modulus(mat)` for explicit stability limits and `equivalent_plastic_strain(state)` for results.

| Material | What it is |
|:--|:--|
| `J2Solid(E, ν, IsotropicHardening(...))` | Linear elastic, von Mises yield, isotropic hardening; radial return with the consistent tangent (Simo & Hughes 1998, Box 3.2). `J2Solid(E, ν)` is elastic. |
| `OrthotropicElastic(E1, E2, E3, G12, G13, G23, ν12, ν13, ν23)` | Orthotropic linear elasticity in the material axes; `OrthotropicElastic(; E_L, E_T, G_LT, G_TT, ν_LT, ν_TT)` is the transversely isotropic form of a timber lamination. |
| `WoodCrushing(; E_L, E_T, G_LT, G_TT, ν_LT, ν_TT, fc_L, fc_T, f_v, f_r)` | Transversely isotropic wood with Hill (1948) plasticity in the ABAQUS `*POTENTIAL` form: reference direction perpendicular to the grain, hardening from `WoodPerpCompression`, strengths parallel to the grain `fc_L`, longitudinal shear `f_v` and rolling shear `f_r`. Closest-point return mapping with the tangent from automatic differentiation. |
| `Oriented(mat, R)`, `Oriented(mat; e1, e2)`, `Oriented(mat; axis, angle)` | Any material with its own axes: strains are rotated into the material frame, stresses and tangents back. |

The Hill surface has no hydrostatic term and its flow is isochoric, so `WoodCrushing` is the same
in tension and compression and does not strengthen under confinement; it is meant for bearing and
crushing problems where transverse compression dominates. Its presets
`nordic_xlam_e1_longitudinal()`, `nordic_xlam_e1_transverse()` (aliases `spf_msr_1950()`,
`spf_no3_stud()`) take the published properties of Nordic X-Lam E1 cross-laminated timber
(Nordic Structures guide NS-GT6, CSA O86 specified strengths, MPa) and `E_T = E_L / 30` (EN 338),
all to be confirmed against test data of the actual lumber.

## Cross-laminated timber

`CLTLayup("175-5s"; longitudinal = spf_msr_1950(), transverse = spf_no3_stud())` (or explicit
thicknesses and `:L`/`:T` orientations) describes a panel; `layers(layup)` returns, from the
bottom up, `(z0, z1, material)` with each layer's material `Oriented` so that its grain follows the
major or minor direction and its axis 3 the panel normal. The Nordic X-Lam layups of the NS-GT6
guide are built in.

```julia
using ConstitutiveModels, Tensors
wood = spf_no3_stud()                                   # No. 3/Stud S-P-F, MPa
ε = SymmetricTensor{2,3}((0.0, 0.0, -0.01, 0.0, 0.0, 0.0))   # 1% compression across the grain
σ, Cep, state = return_mapping(wood, ε, initial_state(wood))
hill_stress(wood, σ)                                    # on the yield surface: ≈ yield_stress(wood.hardening, state.ε̄p)[1]
```

Tests: hardening-curve interpolation, J2 radial return against finite differences and the pure-shear
closed form, orthotropic compliance, rotation invariance of `Oriented`, Hill reducing to von Mises,
the uniaxial perpendicular-to-grain path following its hardening curve, and the CLT layups.

Units are whatever the caller uses consistently (N, mm, MPa in RunToSolve's models).

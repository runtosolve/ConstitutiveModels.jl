# --------------------------------------------------------------------------------------------
# One-dimensional engineering stress–strain curves. The curve models were written by Damir
# Akchurin for StressStrainCurves.jl (https://github.com/AkchurinDA/StressStrainCurves.jl) and
# are carried over here unchanged; ConstitutiveModels.jl supersedes that package.
# --------------------------------------------------------------------------------------------

"""
    StressStrainModel

A monotonic engineering stress–strain curve sampled at points `σ` and `ϵ` (both
`StaticArrays.SVector`s). Concrete models: [`YunGardner2017`](@ref) (hot-rolled carbon steel),
[`Rasmussen2003StainlessSteel`](@ref), [`Rasmussen2003`](@ref) (aluminium) and
[`WoodPerpCompression`](@ref) (wood crushed perpendicular to the grain).
"""
abstract type StressStrainModel end
abstract type SteelStessStrainModel <: StressStrainModel end
abstract type AluminumStessStrainModel <: StressStrainModel end
abstract type WoodStressStrainModel <: StressStrainModel end
const SteelStressStrainModel = SteelStessStrainModel        # correctly spelled aliases
const AluminumStressStrainModel = AluminumStessStrainModel

"""
    calculate_true_stress_strain(curve) -> (true_strain, true_stress)

True (logarithmic) strain `log(1 + ϵ)` and true stress `σ (1 + ϵ)` of an engineering curve.
"""
function calculate_true_stress_strain(StressStrainCurve)
    engineering_stress = Vector(StressStrainCurve.σ)
    engineering_strain = Vector(StressStrainCurve.ϵ)
    true_stress = engineering_stress .* (1 .+ engineering_strain)
    true_strain = log.(1 .+ engineering_strain)
    return true_strain, true_stress
end

"""
ConstitutiveModels.jl: material models for RunToSolve's finite element packages.

- One-dimensional engineering stress–strain curves for steel, aluminium and wood (the models of
  StressStrainCurves.jl by Damir Akchurin, which this package supersedes).
- Three-dimensional solid materials with a common interface ([`SolidMaterial`](@ref)):
  [`J2Solid`](@ref) metal plasticity, [`OrthotropicElastic`](@ref), [`WoodCrushing`](@ref)
  (transversely isotropic wood with Hill plasticity), and [`Oriented`](@ref) for material axes.
- [`CLTLayup`](@ref) for cross-laminated timber.
"""
module ConstitutiveModels

using LinearAlgebra, Tensors
import StaticArrays

# curves
export StressStrainModel, SteelStressStrainModel, AluminumStressStrainModel, WoodStressStrainModel
export Rasmussen2003, Rasmussen2003StainlessSteel, YunGardner2017, WoodPerpCompression
export calculate_true_stress_strain, stressstrainplot, stressstrainplot!
# solids
export SolidMaterial, initial_state, return_mapping, elastic_tangent, wave_modulus, equivalent_plastic_strain
export IsotropicHardening, yield_stress, PointState, von_mises
export J2Solid, OrthotropicElastic, Oriented, material_stress, rotated
# wood
export WoodCrushing, hill_stress, nordic_xlam_e1_longitudinal, nordic_xlam_e1_transverse, spf_no3_stud, spf_msr_1950
export CLTLayup, layers, thickness

include("curves/curves.jl")
include("curves/Aluminum.jl")
include("curves/Steel.jl")
include("curves/MakieRecipes.jl")
include("solids/interface.jl")
include("solids/j2.jl")
include("solids/orthotropic.jl")
include("solids/oriented.jl")
include("wood/wood.jl")
include("wood/presets.jl")
include("wood/clt.jl")

end # module

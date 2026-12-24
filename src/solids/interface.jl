# --------------------------------------------------------------------------------------------
# The interface a three-dimensional material offers to a solid finite element
# (SolidFiniteElement.jl): a state per integration point and a return mapping from the total
# strain to the stress, the consistent tangent and the new state.
# --------------------------------------------------------------------------------------------

"""
    SolidMaterial

A three-dimensional constitutive model for a continuum (solid) finite element. Every
subtype `M` implements

- `initial_state(mat::M)`: the state of a virgin integration point,
- `return_mapping(mat::M, ε::SymmetricTensor{2,3}, state) -> (σ, Cep, new_state)`: the stress,
  the algorithmically consistent tangent `dσ/dε` (a `SymmetricTensor{4,3}`) and the updated
  state for the total (small) strain `ε`, starting from the converged `state`,
- `elastic_tangent(mat::M)`: the elastic stiffness tensor,

and optionally `wave_modulus(mat)` (the largest dilatational modulus, for explicit stability
limits; the default is the largest diagonal entry of the elastic tangent) and
`equivalent_plastic_strain(state)` (0 for an elastic material).

Units are whatever the caller uses consistently (N, mm, MPa in RunToSolve's models).
Stresses and strains are in the global frame; wrap a material in [`Oriented`](@ref) to give it
its own axes.
"""
abstract type SolidMaterial end

function initial_state end
function return_mapping end
function elastic_tangent end

"the largest direct (dilatational) modulus `C_iiii` of the elastic tangent"
function wave_modulus(mat::SolidMaterial)
    C = elastic_tangent(mat)
    return maximum(C[i, i, i, i] for i in 1:3)
end

"equivalent plastic strain of a state (0 for states without plasticity)"
equivalent_plastic_strain(::Any) = 0.0

const I2 = one(SymmetricTensor{2,3,Float64})
const I4 = one(SymmetricTensor{4,3,Float64})      # symmetric fourth-order identity
const IoI = otimes(I2, I2)
const IDEV = I4 - IoI / 3

"""
    IsotropicHardening(εp, σ)
    IsotropicHardening(σy)
    IsotropicHardening(σy, H; εp_max = 10.0)

Piecewise-linear isotropic hardening curve: yield stress `σ[i]` at equivalent plastic strain
`εp[i]`, with `εp[1] == 0` so that `σ[1]` is the initial yield stress. Between the points the
yield stress is interpolated linearly; beyond the last point it is constant (perfectly plastic),
the same convention as the ABAQUS `*PLASTIC` table and the shell element packages.
`IsotropicHardening(σy)` is elastic–perfectly plastic and `IsotropicHardening(σy, H)` is linear
hardening with plastic modulus `H` up to `εp_max`.
"""
struct IsotropicHardening
    εp::Vector{Float64}
    σ::Vector{Float64}
    function IsotropicHardening(εp, σ)
        n = length(εp)
        n == length(σ) && n ≥ 1 || throw(ArgumentError("εp and σ must have the same nonzero length"))
        εp[1] == 0 || throw(ArgumentError("the first plastic strain must be 0 (initial yield)"))
        all(diff(εp) .> 0) || throw(ArgumentError("plastic strains must be strictly increasing"))
        all(σ .> 0) || throw(ArgumentError("yield stresses must be positive"))
        return new(collect(Float64, εp), collect(Float64, σ))
    end
end

IsotropicHardening(σy::Real) = IsotropicHardening([0.0], [float(σy)])

function IsotropicHardening(σy::Real, H::Real; εp_max = 10.0)
    H == 0 && return IsotropicHardening(σy)
    H > 0 || throw(ArgumentError("the plastic modulus H must be nonnegative"))
    return IsotropicHardening([0.0, float(εp_max)], [float(σy), float(σy + H * εp_max)])
end

"""
    IsotropicHardening(curve::StressStrainModel, E; σy = first yield, tol = 1e-10)

Hardening curve from a monotonic engineering stress–strain curve: true strain `log(1 + ϵ)`, true
stress `σ (1 + ϵ)`, plastic strain `true strain − true stress / E`; points at or below `tol`
plastic strain are dropped after the initial `(0, σy)` point. `σy` defaults to the stress of the
first point with a plastic strain above `tol`.
"""
function IsotropicHardening(curve::StressStrainModel, E::Real; σy = nothing, tol::Real = 1.0e-10)
    isfinite(E) && E > 0 || throw(ArgumentError("E must be finite and positive"))
    ε = Float64.(collect(curve.ϵ)); σ = Float64.(collect(curve.σ))
    length(ε) == length(σ) && length(ε) >= 2 || throw(ArgumentError("the stress-strain curve needs at least two paired points"))
    all(isfinite, ε) && all(isfinite, σ) || throw(ArgumentError("the stress-strain curve must contain only finite values"))
    all(x -> x > -1, ε) || throw(ArgumentError("engineering strains must be greater than -1"))
    all(x -> x >= 0, σ) || throw(ArgumentError("engineering stresses must be nonnegative"))
    true_strain = log1p.(ε); true_stress = σ .* (1 .+ ε)
    plastic_strain = true_strain .- true_stress ./ E
    keep = findall(i -> plastic_strain[i] > tol && true_stress[i] > 0, eachindex(plastic_strain))
    isempty(keep) && throw(ArgumentError("the curve has no point above the plastic-strain tolerance"))
    σy === nothing && (σy = true_stress[keep[1]])
    return IsotropicHardening(vcat(0.0, plastic_strain[keep]), vcat(Float64(σy), true_stress[keep]))
end

"""
    IsotropicHardening(curve::WoodStressStrainModel, E; σy = curve.fcp, tol = 1e-10)

Hardening curve of a wood crushing curve: the curve is taken as true stress against true strain
already (the crushing strains are compressive and the model is used at small strain), so the
plastic strain is simply `ϵ − σ / E`.
"""
function IsotropicHardening(curve::WoodStressStrainModel, E::Real; σy = nothing, tol::Real = 1.0e-10)
    isfinite(E) && E > 0 || throw(ArgumentError("E must be finite and positive"))
    ε = Float64.(collect(curve.ϵ)); σ = Float64.(collect(curve.σ))
    plastic_strain = ε .- σ ./ E
    keep = findall(i -> plastic_strain[i] > tol && σ[i] > 0, eachindex(plastic_strain))
    isempty(keep) && throw(ArgumentError("the curve has no point above the plastic-strain tolerance"))
    σy === nothing && (σy = σ[keep[1]])
    return IsotropicHardening(vcat(0.0, plastic_strain[keep]), vcat(Float64(σy), σ[keep]))
end

"""
    yield_stress(h::IsotropicHardening, ε̄p) -> (σy, H)

Yield stress and plastic modulus `H = dσy/dε̄p` at the equivalent plastic strain `ε̄p`.
"""
function yield_stress(h::IsotropicHardening, ε̄p)
    εp = h.εp; σ = h.σ
    n = length(εp)
    (n == 1 || ε̄p >= εp[end]) && return σ[end], 0.0
    i = clamp(searchsortedlast(εp, ε̄p), 1, n - 1)
    H = (σ[i+1] - σ[i]) / (εp[i+1] - εp[i])
    return σ[i] + H * (ε̄p - εp[i]), H
end

"""
    PointState(εp, ε̄p)

Plastic state of one integration point: plastic strain tensor `εp` and equivalent plastic strain
`ε̄p`. Shared by [`J2Solid`](@ref) and [`WoodCrushing`](@ref).
"""
struct PointState
    εp::SymmetricTensor{2,3,Float64,6}
    ε̄p::Float64
end
PointState() = PointState(zero(SymmetricTensor{2,3,Float64}), 0.0)
equivalent_plastic_strain(st::PointState) = st.ε̄p

"von Mises stress `sqrt(3/2 s:s)` of a stress tensor"
von_mises(σ::SymmetricTensor{2,3}) = (s = dev(σ); sqrt(max(1.5 * (s ⊡ s), 0.0)))

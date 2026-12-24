# --------------------------------------------------------------------------------------------
# Wood as a transversely isotropic elastic – Hill plastic solid, for bearing and crushing
# problems (studs and plates bearing on CLT, sill plates, bolted connections).
#
# The yield surface is Hill's (1948) quadratic in the material axes 1 = L (grain), 2 = R, 3 = T,
# written as in the ABAQUS *POTENTIAL option with a reference yield stress σ_ref(ε̄p) and the
# stress ratios R_11, R_22, R_33 (direct) and R_12, R_13, R_23 (shear, relative to σ_ref/√3):
#
#   σ̄² = F (σ22 − σ33)² + G (σ33 − σ11)² + H (σ11 − σ22)² + 2L σ23² + 2M σ13² + 2N σ12²
#   F = ½ (1/R22² + 1/R33² − 1/R11²), G, H by permutation, L = 3/(2 R23²), M = 3/(2 R13²), N = 3/(2 R12²)
#
# so that σ̄ = σ_ref on the surface and the von Mises material is recovered for all ratios 1. The
# reference direction is the perpendicular-to-grain direction 3 = T (R_33 = 1), whose hardening
# curve is the crushing (densification) curve of the wood. Associated flow, isotropic hardening
# with the equivalent plastic strain defined by plastic work (σ:dεp = σ_ref dε̄p).
#
# Return mapping: with the yield function in the squared form φ = ½ σ:P:σ − ½ σ_ref², the flow
# rule Δεp = Δλ P:σ makes the stress linear in Δλ, σ = (S + Δλ P)⁻¹ : (ε − εp_n), and a scalar
# Newton iteration on Δλ enforces φ = 0 with ε̄p = ε̄p_n + Δλ σ̄ (plastic work). The consistent
# tangent is obtained by forward-mode automatic differentiation (Tensors.gradient) of the
# converged return map with respect to the total strain.
# --------------------------------------------------------------------------------------------

"""
    WoodPerpCompression(E_T, fcp; ε_plateau = 0.10, hardening = 0.10, ε_densify = 0.30, E_densify = E_T / 2, n = 40)

Engineering stress–strain curve of wood compressed perpendicular to the grain: linear to the
crushing stress `fcp`, a plateau rising by `hardening × fcp` up to the strain `ε_plateau`, then
linear hardening to `ε_densify` and densification with modulus `E_densify` to 2 ε_densify. The
shape follows the compression-perpendicular curves of the Wood Handbook (FPL-GTR-190, Ch. 5) and
of CLT bearing tests (Bogensperger, Augustin & Schickhofer 2011); the default plateau and
densification strains are assumptions to calibrate against test data.
"""
struct WoodPerpCompression{N,F} <: WoodStressStrainModel
    E::F
    fcp::F
    σ::StaticArrays.SVector{N,F}
    ϵ::StaticArrays.SVector{N,F}
end

function WoodPerpCompression(E_T::Real, fcp::Real; ε_plateau = 0.10, hardening = 0.10, ε_densify = 0.30,
                             E_densify = E_T / 2, n::Int = 40)
    E_T > 0 && fcp > 0 || throw(ArgumentError("E_T and fcp must be positive"))
    εy = fcp / E_T
    εy < ε_plateau < ε_densify || throw(ArgumentError("need fcp/E_T < ε_plateau < ε_densify"))
    ε1 = range(0.0, εy; length = 3)
    ε2 = range(εy, ε_plateau; length = n ÷ 3 + 2)[2:end]
    ε3 = range(ε_plateau, ε_densify; length = n ÷ 3 + 2)[2:end]
    ε4 = range(ε_densify, 2ε_densify; length = n ÷ 3 + 2)[2:end]
    σ1 = E_T .* ε1
    σ2 = fcp .* (1 .+ hardening .* (ε2 .- εy) ./ (ε_plateau - εy))
    σ3 = fcp * (1 + hardening) .+ 0.25 * E_densify .* (ε3 .- ε_plateau)     # gentle rise before densification
    σ_d = σ3[end]
    σ4 = σ_d .+ E_densify .* (ε4 .- ε_densify)
    ε = vcat(collect(ε1), collect(ε2), collect(ε3), collect(ε4)); σ = vcat(σ1, σ2, σ3, σ4)
    N = length(ε); F = float(promote_type(typeof(E_T), typeof(fcp)))
    return WoodPerpCompression{N,F}(F(E_T), F(fcp), StaticArrays.SVector{N,F}(σ), StaticArrays.SVector{N,F}(ε))
end

"""
    WoodCrushing(elastic::OrthotropicElastic, hardening::IsotropicHardening; fc_L, fc_T, f_v, f_r)
    WoodCrushing(; E_L, E_T, G_LT, G_TT, ν_LT, ν_TT, fc_L, fc_T, f_v, f_r, curve = nothing, kwargs...)

Transversely isotropic wood (grain along material axis 1, the two transverse directions 2 and 3
alike) with Hill (1948) plasticity. `hardening` is the reference hardening curve in the
perpendicular-to-grain direction (initial yield `fc_T`); `fc_L` is the compressive strength
parallel to the grain, `f_v` the longitudinal shear strength (planes 12 and 13) and `f_r` the
rolling shear strength (plane 23). The keyword form builds the elastic part, and the hardening
curve from [`WoodPerpCompression`](@ref)`(E_T, fc_T; kwargs...)` unless `curve` is given.

The Hill surface has no hydrostatic term, so it is the same in tension and compression and does
not strengthen under confinement; it is meant for bearing and crushing problems where the
transverse compression dominates. Tension strengths are not represented.
"""
struct WoodCrushing <: SolidMaterial
    elastic::OrthotropicElastic
    hardening::IsotropicHardening
    strengths::NamedTuple{(:fc_L, :fc_T, :f_v, :f_r),NTuple{4,Float64}}
    P::SymmetricTensor{4,3,Float64,36}      # Hill tensor, σ̄² = σ:P:σ, σ̄ = σ_ref on the surface
    S::SymmetricTensor{4,3,Float64,36}      # elastic compliance
end

function WoodCrushing(elastic::OrthotropicElastic, hardening::IsotropicHardening; fc_L, fc_T, f_v, f_r)
    all(>(0), (fc_L, fc_T, f_v, f_r)) || throw(ArgumentError("strengths must be positive"))
    hardening.σ[1] ≈ fc_T || throw(ArgumentError("the hardening curve must start at fc_T"))
    R11 = fc_L / fc_T; R22 = 1.0; R33 = 1.0
    R12 = R13 = sqrt(3) * f_v / fc_T; R23 = sqrt(3) * f_r / fc_T
    F = 0.5 * (1 / R22^2 + 1 / R33^2 - 1 / R11^2)
    G = 0.5 * (1 / R33^2 + 1 / R11^2 - 1 / R22^2)
    H = 0.5 * (1 / R11^2 + 1 / R22^2 - 1 / R33^2)
    L = 1.5 / R23^2; M = 1.5 / R13^2; N = 1.5 / R12^2
    Pv = [G+H  -H   -G   0   0   0;
          -H   F+H  -F   0   0   0;
          -G   -F   F+G  0   0   0;
          0    0    0    L/2 0   0;      # 2L σ23² = 4 P2323 σ23²
          0    0    0    0   M/2 0;
          0    0    0    0   0   N/2]
    P = fromvoigt(SymmetricTensor{4,3,Float64}, Pv)
    S = inv(elastic.C)
    return WoodCrushing(elastic, hardening, (; fc_L = float(fc_L), fc_T = float(fc_T), f_v = float(f_v), f_r = float(f_r)), P, S)
end

function WoodCrushing(; E_L, E_T, G_LT, G_TT, ν_LT = 0.4, ν_TT = 0.4, fc_L, fc_T, f_v, f_r, curve = nothing, kwargs...)
    elastic = OrthotropicElastic(; E_L, E_T, G_LT, G_TT, ν_LT, ν_TT)
    curve === nothing && (curve = WoodPerpCompression(E_T, fc_T; kwargs...))
    hardening = IsotropicHardening(curve, E_T; σy = fc_T)
    return WoodCrushing(elastic, hardening; fc_L, fc_T, f_v, f_r)
end

initial_state(::WoodCrushing) = PointState()
elastic_tangent(mat::WoodCrushing) = mat.elastic.C

"Hill equivalent stress `sqrt(σ:P:σ)` of a stress tensor in the material axes"
hill_stress(mat::WoodCrushing, σ::SymmetricTensor{2,3}) = sqrt(max(σ ⊡ (mat.P ⊡ σ), zero(eltype(σ))))

"""
    return_mapping(mat::WoodCrushing, ε, state::PointState) -> (σ, Cep, new_state)

Stress, consistent tangent and updated state for the total strain `ε` (material axes). Elastic
steps return the elastic stiffness; plastic steps run the closest-point projection of the Hill
model: with `φ = ½ σ:P:σ − ½ σ_ref(ε̄p)²` the flow rule `Δεp = Δλ P:σ` makes the stress
`σ = (S + Δλ P)⁻¹ : (ε − εpₙ)` and a scalar Newton iteration on `Δλ` enforces `φ = 0` with
`ε̄p = ε̄pₙ + Δλ σ̄` (plastic work). The consistent tangent follows from the implicit function
theorem: `Cep = A − (A:n ⊗ A:n) a / (a n:A:n + b)` with `A = (S + Δλ P)⁻¹`, `n = P:σ`,
`a = 1 − σ_ref H Δλ / σ̄` and `b = σ_ref H σ̄`.
"""
function return_mapping(mat::WoodCrushing, ε::SymmetricTensor{2,3}, st::PointState; tol = 1e-12, maxiter = 60)
    C = mat.elastic.C; P = mat.P; S = mat.S
    εe = ε - st.εp
    σtr = C ⊡ εe
    σy0, _ = yield_stress(mat.hardening, st.ε̄p)
    hill_stress(mat, σtr) <= σy0 * (1 + 1e-12) && return σtr, C, st
    Δλ = 0.0; lo = 0.0; hi = Inf
    A = C; σ = σtr; σ̄ = hill_stress(mat, σtr); ε̄p = st.ε̄p; σy = σy0; Hh = 0.0
    for it in 1:maxiter
        A = inv(S + Δλ * P)
        σ = A ⊡ εe
        σ̄ = hill_stress(mat, σ)
        ε̄p = st.ε̄p + Δλ * σ̄
        σy, Hh = yield_stress(mat.hardening, ε̄p)
        φ = 0.5 * (σ̄^2 - σy^2)
        abs(φ) <= tol * σy0^2 && break
        n = P ⊡ σ
        dσ = -(A ⊡ n)                            # dσ/dΔλ
        dσ̄ = (n ⊡ dσ) / σ̄
        dφ = σ̄ * dσ̄ - σy * Hh * (σ̄ + Δλ * dσ̄)
        φ > 0 ? (lo = Δλ) : (hi = Δλ)
        Δλ_new = Δλ - φ / dφ
        (lo < Δλ_new < hi) || (Δλ_new = isfinite(hi) ? 0.5 * (lo + hi) : 2 * max(Δλ, 1e-16))
        Δλ = Δλ_new
        it == maxiter && @warn "WoodCrushing return_mapping: no convergence, |φ|/σy² = $(abs(φ) / σy0^2)"
    end
    n = P ⊡ σ
    An = A ⊡ n
    a = 1 - σy * Hh * Δλ / σ̄
    b = σy * Hh * σ̄
    Cep = A - otimes(An, An) * (a / (a * (n ⊡ An) + b))
    return σ, Cep, PointState(st.εp + Δλ * n, ε̄p)
end

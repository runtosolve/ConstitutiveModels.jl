# --------------------------------------------------------------------------------------------
# Three-dimensional J2 (von Mises) plasticity with isotropic hardening.
#
# Stress and strain are symmetric second-order tensors (Tensors.jl). The yield function is
# f = q − σ_y(ε̄p) with q = sqrt(3/2 s:s) the von Mises stress, s the deviatoric stress and ε̄p the
# equivalent plastic strain; the associated flow rule gives Δεp = Δγ sqrt(3/2) n, n = s/|s|, and
# Δε̄p = Δγ. The return mapping is the radial return of Simo & Hughes (1998, Box 3.2) written for a
# piecewise-linear hardening curve, with the algorithmically consistent tangent.
# (Moved unchanged from SolidFiniteElement.jl 0.1.0.)
# --------------------------------------------------------------------------------------------

"""
    J2Solid(E, ν, hardening::IsotropicHardening)
    J2Solid(E, ν, σy)
    J2Solid(E, ν)

Linear elastic – von Mises plastic material with isotropic hardening; without a hardening curve
the material is linear elastic. `κ` and `μ` are the bulk and shear moduli, `C` the elastic tensor.
"""
struct J2Solid <: SolidMaterial
    E::Float64
    ν::Float64
    hardening::Union{Nothing,IsotropicHardening}
    κ::Float64
    μ::Float64
    C::SymmetricTensor{4,3,Float64,36}
end

function J2Solid(E, ν, hardening::Union{Nothing,IsotropicHardening})
    E > 0 || throw(ArgumentError("E must be positive"))
    0 <= ν < 0.5 || throw(ArgumentError("ν must satisfy 0 ≤ ν < 0.5"))
    κ = E / (3(1 - 2ν)); μ = E / (2(1 + ν))
    return J2Solid(float(E), float(ν), hardening, κ, μ, κ * IoI + 2μ * IDEV)
end
J2Solid(E, ν) = J2Solid(E, ν, nothing)
J2Solid(E, ν, σy::Real) = J2Solid(E, ν, IsotropicHardening(σy))

initial_state(::J2Solid) = PointState()
elastic_tangent(mat::J2Solid) = mat.C
wave_modulus(mat::J2Solid) = mat.κ + 4mat.μ / 3

"""
    return_mapping(mat::J2Solid, ε, state::PointState) -> (σ, Cep, new_state)

Stress, consistent elastic–plastic tangent `dσ/dε` and updated state for the total strain `ε`
(a `SymmetricTensor{2,3}`) starting from the converged `state`. Elastic steps return the elastic
`C`. For linear hardening the plastic multiplier is found in one step; for a piecewise-linear
curve a safeguarded Newton iteration crosses the segments.
"""
function return_mapping(mat::J2Solid, ε::SymmetricTensor{2,3}, st::PointState; tol = 1e-12, maxiter = 60)
    σtr = mat.C ⊡ (ε - st.εp)
    mat.hardening === nothing && return σtr, mat.C, st
    s = dev(σtr)
    ns = sqrt(s ⊡ s)
    q = sqrt(1.5) * ns
    σy0, _ = yield_stress(mat.hardening, st.ε̄p)
    q <= σy0 * (1 + 1e-12) && return σtr, mat.C, st
    μ = mat.μ
    # r(Δγ) = q − 3μ Δγ − σy(ε̄p + Δγ), decreasing in Δγ; Newton from 0 with a bracket safeguard
    Δγ = 0.0; lo = 0.0; hi = Inf; H = 0.0
    for it in 1:maxiter
        σy, H = yield_stress(mat.hardening, st.ε̄p + Δγ)
        r = q - 3μ * Δγ - σy
        abs(r) <= tol * σy0 && break
        r > 0 ? (lo = Δγ) : (hi = Δγ)
        Δγ_new = Δγ + r / (3μ + H)
        (lo < Δγ_new < hi) || (Δγ_new = isfinite(hi) ? 0.5 * (lo + hi) : 2 * max(Δγ, 1e-16))
        Δγ = Δγ_new
        it == maxiter && @warn "return_mapping: no convergence, |r|/σy = $(abs(r) / σy0)"
    end
    _, H = yield_stress(mat.hardening, st.ε̄p + Δγ)
    n = s / ns
    Δγs = sqrt(1.5) * Δγ                      # |Δεp|
    σ = σtr - 2μ * Δγs * n
    θ = 1 - 2μ * Δγs / ns
    θ̄ = 1 / (1 + H / (3μ)) - (1 - θ)
    Cep = mat.κ * IoI + 2μ * θ * IDEV - 2μ * θ̄ * otimes(n, n)
    return σ, Cep, PointState(st.εp + Δγs * n, st.ε̄p + Δγ)
end

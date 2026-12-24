# --------------------------------------------------------------------------------------------
# Orthotropic linear elasticity in the material axes 1, 2, 3.
# --------------------------------------------------------------------------------------------

"""
    OrthotropicElastic(; E1, E2, E3, G12, G13, G23, ν12, ν13, ν23)
    OrthotropicElastic(E1, E2, E3, G12, G13, G23, ν12, ν13, ν23)
    OrthotropicElastic(; E_L, E_T, G_LT, G_TT, ν_LT, ν_TT)      transversely isotropic, 1 = L

Linear elastic orthotropic material in its own axes 1, 2, 3 (`ν12` is the strain in 2 caused by
a stress in 1, `−ε2/ε1`, so that `ν12/E1 == ν21/E2`). The compliance matrix in Voigt order
(11, 22, 33, 23, 13, 12, engineering shear strains) is inverted to the stiffness `C`.
The transversely isotropic form (the lamination of a timber product, with the grain along 1 and
no distinction between the radial and tangential directions) sets `E2 = E3 = E_T`,
`G12 = G13 = G_LT`, `G23 = G_TT` (the rolling shear modulus), `ν12 = ν13 = ν_LT`, `ν23 = ν_TT`.
"""
struct OrthotropicElastic <: SolidMaterial
    E::NTuple{3,Float64}
    G::NTuple{3,Float64}      # G12, G13, G23
    ν::NTuple{3,Float64}      # ν12, ν13, ν23
    C::SymmetricTensor{4,3,Float64,36}
end

function OrthotropicElastic(E1, E2, E3, G12, G13, G23, ν12, ν13, ν23)
    all(>(0), (E1, E2, E3, G12, G13, G23)) || throw(ArgumentError("moduli must be positive"))
    S = zeros(6, 6)
    S[1, 1] = 1 / E1; S[2, 2] = 1 / E2; S[3, 3] = 1 / E3
    S[1, 2] = S[2, 1] = -ν12 / E1
    S[1, 3] = S[3, 1] = -ν13 / E1
    S[2, 3] = S[3, 2] = -ν23 / E2
    S[4, 4] = 1 / G23; S[5, 5] = 1 / G13; S[6, 6] = 1 / G12
    isposdef(Symmetric(S)) || throw(ArgumentError("the compliance matrix is not positive definite (check the Poisson ratios)"))
    Cv = inv(Symmetric(S))
    # σ_ij = C_ijkl ε_kl: the engineering-strain Voigt stiffness entries are the tensor components
    C = fromvoigt(SymmetricTensor{4,3,Float64}, Matrix(Cv))
    return OrthotropicElastic((float(E1), float(E2), float(E3)), (float(G12), float(G13), float(G23)),
                              (float(ν12), float(ν13), float(ν23)), C)
end

function OrthotropicElastic(; E1 = nothing, E2 = nothing, E3 = nothing, G12 = nothing, G13 = nothing, G23 = nothing,
                            ν12 = nothing, ν13 = nothing, ν23 = nothing,
                            E_L = nothing, E_T = nothing, G_LT = nothing, G_TT = nothing, ν_LT = nothing, ν_TT = nothing)
    if E_L !== nothing
        any(!isnothing, (E1, E2, E3, G12, G13, G23, ν12, ν13, ν23)) &&
            throw(ArgumentError("give either the transversely isotropic (E_L, ...) or the full orthotropic (E1, ...) set"))
        all(!isnothing, (E_T, G_LT, G_TT, ν_LT, ν_TT)) || throw(ArgumentError("the transversely isotropic form needs E_L, E_T, G_LT, G_TT, ν_LT, ν_TT"))
        return OrthotropicElastic(E_L, E_T, E_T, G_LT, G_LT, G_TT, ν_LT, ν_LT, ν_TT)
    end
    all(!isnothing, (E1, E2, E3, G12, G13, G23, ν12, ν13, ν23)) || throw(ArgumentError("the orthotropic form needs E1, E2, E3, G12, G13, G23, ν12, ν13, ν23"))
    return OrthotropicElastic(E1, E2, E3, G12, G13, G23, ν12, ν13, ν23)
end

initial_state(::OrthotropicElastic) = nothing
elastic_tangent(mat::OrthotropicElastic) = mat.C
return_mapping(mat::OrthotropicElastic, ε::SymmetricTensor{2,3}, st) = (mat.C ⊡ ε, mat.C, st)

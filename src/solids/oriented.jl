# --------------------------------------------------------------------------------------------
# A material with its own axes: strains are rotated into the material frame, stresses and
# tangents back into the global frame.
# --------------------------------------------------------------------------------------------

"""
    rotated(x, R)

`x` (a vector, a symmetric second-order or a symmetric fourth-order tensor) rotated by the
rotation tensor `R`: `R ⋅ x`, `R ⋅ x ⋅ Rᵀ` and `R_ia R_jb R_kc R_ld x_abcd`. Use `rotated(x, R')`
for the inverse rotation.
"""
function rotated end
rotated(x::Vec{3}, R::Tensor{2,3}) = R ⋅ x
rotated(x::SymmetricTensor{2,3}, R::Tensor{2,3}) = symmetric(R ⋅ x ⋅ R')
function rotated(x::SymmetricTensor{4,3}, R::Tensor{2,3})
    # two-step rotation of the pairs of indices: y_ijcd = R_ia R_jb x_abcd, then z_ijkl = R_kc R_ld y_ijcd
    return SymmetricTensor{4,3}() do i, j, k, l
        v = zero(promote_type(eltype(x), eltype(R)))
        @inbounds for a in 1:3, b in 1:3
            rab = R[i, a] * R[j, b]
            rab == 0 && continue
            for c in 1:3, d in 1:3
                v += rab * R[k, c] * R[l, d] * x[a, b, c, d]
            end
        end
        v
    end
end

"""
    Oriented(mat, R::Tensor{2,3})
    Oriented(mat; e1, e2)
    Oriented(mat; axis = 1, angle)

`mat` with its material axes rotated into the global frame by `R`: the columns of `R` are the
material axes 1, 2, 3 expressed in global coordinates (`x_global = R ⋅ x_material`). With
`e1`, `e2` (global unit vectors of the first two material axes, `e2` is orthogonalised against
`e1`) the third axis is `e1 × e2`. With `axis` and `angle` (radians) the material axes are the
global ones rotated about the given global axis, e.g. `Oriented(wood; axis = 3, angle = π/2)`
turns the grain from global x to global y.
"""
struct Oriented{M<:SolidMaterial} <: SolidMaterial
    mat::M
    R::Tensor{2,3,Float64,9}
    C::SymmetricTensor{4,3,Float64,36}
end

function Oriented(mat::SolidMaterial, R::Tensor{2,3})
    Rf = Tensor{2,3,Float64}(R)
    isapprox(Rf ⋅ Rf', one(Rf); atol = 1e-10) || throw(ArgumentError("R must be a rotation (orthogonal) tensor"))
    return Oriented(mat, Rf, rotated(elastic_tangent(mat), Rf))
end

function Oriented(mat::SolidMaterial; e1 = nothing, e2 = nothing, axis = nothing, angle = nothing)
    if e1 !== nothing
        e2 === nothing && throw(ArgumentError("give both e1 and e2"))
        a = Vec{3,Float64}(Tuple(e1)); a /= norm(a)
        b = Vec{3,Float64}(Tuple(e2)); b -= (b ⋅ a) * a
        norm(b) > 1e-12 || throw(ArgumentError("e1 and e2 are parallel"))
        b /= norm(b); c = a × b
        return Oriented(mat, Tensor{2,3}((i, j) -> (a, b, c)[j][i]))
    end
    axis === nothing && angle === nothing && return Oriented(mat, one(Tensor{2,3,Float64}))
    (axis === nothing || angle === nothing) && throw(ArgumentError("give both axis and angle"))
    n = Vec{3,Float64}(ntuple(i -> i == axis ? 1.0 : 0.0, 3))
    return Oriented(mat, rotation_tensor(n, float(angle)))
end

initial_state(o::Oriented) = initial_state(o.mat)
elastic_tangent(o::Oriented) = o.C
wave_modulus(o::Oriented) = wave_modulus(o.mat)

function return_mapping(o::Oriented, ε::SymmetricTensor{2,3}, st; kwargs...)
    R = o.R
    σm, Cm, st_new = return_mapping(o.mat, rotated(ε, R'), st; kwargs...)
    return rotated(σm, R), rotated(Cm, R), st_new
end

"stress tensor `σ` (global frame) expressed in the material axes of `o`"
material_stress(o::Oriented, σ::SymmetricTensor{2,3}) = rotated(σ, o.R')
material_stress(::SolidMaterial, σ::SymmetricTensor{2,3}) = σ

# --------------------------------------------------------------------------------------------
# Cross-laminated timber layups: layer thicknesses, grain directions and materials.
# --------------------------------------------------------------------------------------------

"""
    CLTLayup(thicknesses, orientations; longitudinal, transverse, major = (1, 0, 0), normal = (0, 0, 1))

A CLT layup from the bottom layer up: `thicknesses` (one per layer) and `orientations`, a
vector of `:L` (grain along the major strength direction) and `:T` (grain across it), with the
[`WoodCrushing`](@ref) materials of the two layer kinds. `major` and `normal` are the global
directions of the major strength axis and of the panel thickness. `layers(layup)` returns, per
layer, `(z0, z1, material)` with the material already [`Oriented`](@ref) in the global frame,
and `thickness(layup)` the total thickness.

    CLTLayup("175-5s"; longitudinal, transverse, kwargs...)

The Nordic X-Lam layups of the NS-GT6 guide by name (`"89-3s"`, `"105-3s"`, `"143-5s"`,
`"175-5s"`, `"197-7s"`, `"213-7l"`, `"245-7s"`, `"245-7l"`), thicknesses in mm.
"""
struct CLTLayup{ML,MT}
    thicknesses::Vector{Float64}
    orientations::Vector{Symbol}
    longitudinal::ML
    transverse::MT
    major::Vec{3,Float64}
    normal::Vec{3,Float64}
end

const NORDIC_LAYUPS = Dict(
    "89-3s" => ([35, 19, 35], [:L, :T, :L]),
    "105-3s" => ([35, 35, 35], [:L, :T, :L]),
    "143-5s" => ([35, 19, 35, 19, 35], [:L, :T, :L, :T, :L]),
    "175-5s" => ([35, 35, 35, 35, 35], [:L, :T, :L, :T, :L]),
    "197-7s" => ([35, 19, 35, 19, 35, 19, 35], [:L, :T, :L, :T, :L, :T, :L]),
    "213-7l" => ([35, 35, 19, 35, 19, 35, 35], [:L, :L, :T, :L, :T, :L, :L]),
    "245-7s" => ([35, 35, 35, 35, 35, 35, 35], [:L, :T, :L, :T, :L, :T, :L]),
    "245-7l" => ([35, 35, 35, 35, 35, 35, 35], [:L, :L, :T, :L, :T, :L, :L]),
)

function CLTLayup(thicknesses::AbstractVector, orientations::AbstractVector{Symbol}; longitudinal, transverse,
                  major = (1.0, 0.0, 0.0), normal = (0.0, 0.0, 1.0))
    length(thicknesses) == length(orientations) || throw(ArgumentError("one orientation per layer"))
    all(>(0), thicknesses) || throw(ArgumentError("thicknesses must be positive"))
    all(o -> o in (:L, :T), orientations) || throw(ArgumentError("orientations are :L or :T"))
    m = Vec{3,Float64}(Tuple(major)); n = Vec{3,Float64}(Tuple(normal))
    abs(m ⋅ n) < 1e-12 || throw(ArgumentError("major and normal must be perpendicular"))
    return CLTLayup(collect(Float64, thicknesses), collect(orientations), longitudinal, transverse, m / norm(m), n / norm(n))
end

function CLTLayup(name::AbstractString; kwargs...)
    haskey(NORDIC_LAYUPS, name) || throw(ArgumentError("unknown layup $name; known: $(join(sort(collect(keys(NORDIC_LAYUPS))), ", "))"))
    t, o = NORDIC_LAYUPS[name]
    return CLTLayup(Float64.(t), o; kwargs...)
end

thickness(l::CLTLayup) = sum(l.thicknesses)

"""
    layers(layup::CLTLayup) -> Vector of (z0, z1, material)

The layers from the bottom up, with `z` measured along `normal` from the bottom face, and the
material of each layer [`Oriented`](@ref) so that its grain (material axis 1) follows the major
direction (`:L`) or the minor direction `normal × major` (`:T`), with material axis 3 along the
panel normal.
"""
function layers(l::CLTLayup)
    minor = l.normal × l.major
    out = []
    z = 0.0
    for (t, o) in zip(l.thicknesses, l.orientations)
        grain = o == :L ? l.major : minor
        across = o == :L ? minor : -l.major
        mat = o == :L ? l.longitudinal : l.transverse
        push!(out, (z, z + t, Oriented(mat; e1 = grain, e2 = across)))
        z += t
    end
    return [(z0, z1, m) for (z0, z1, m) in out]
end

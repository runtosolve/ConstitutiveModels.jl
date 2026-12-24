# Verification of ConstitutiveModels.jl
#
# 1. Curves: the steel and wood curves build, are monotonic and convert to hardening tables.
# 2. J2Solid: hardening interpolation, elastic step, plastic step on the yield surface, consistent
#    tangent against central finite differences, pure shear against the closed form.
# 3. OrthotropicElastic: compliance recovered from the stiffness; isotropic limit equals J2Solid.
# 4. Oriented: a rotated material gives rotated stresses and tangents; rotation invariance.
# 5. WoodCrushing: yields at fc_T across and fc_L along the grain, reduces to J2 for equal strengths,
#    consistent tangent against finite differences, uniaxial compression across the grain follows
#    the hardening curve.
# 6. CLTLayup: thicknesses, orientations and layer materials.

using ConstitutiveModels, Tensors, LinearAlgebra, Test
const CM = ConstitutiveModels

const HARD = IsotropicHardening([0.0, 0.002, 0.02, 0.1], [586.0, 610.0, 700.0, 793.0])   # MPa
const E = 200e3; const ν = 0.3
sym(a11, a22, a33, a23, a13, a12) = SymmetricTensor{2,3}((a11, a12, a13, a22, a23, a33))

# consistent tangent against central finite differences of the return map
function tangent_error(mat, ε0, st0; h = 1e-7)
    _, Cep, _ = return_mapping(mat, ε0, st0)
    err = 0.0
    for (i, j) in ((1, 1), (2, 2), (3, 3), (1, 2), (2, 3), (1, 3))
        dε = SymmetricTensor{2,3}((a, b) -> ((a == i && b == j) || (a == j && b == i)) ? h : 0.0)
        σp = return_mapping(mat, ε0 + dε, st0)[1]; σm = return_mapping(mat, ε0 - dε, st0)[1]
        fd = (σp - σm) / (2h)
        err = max(err, maximum(abs, fd - (i == j ? Cep[:, :, i, j] : Cep[:, :, i, j] + Cep[:, :, j, i])))
    end
    return err
end

# strain state of uniaxial stress along axis k reaching the total strain ε_kk, by Newton on the
# lateral strains with the material's own tangent (stress-free lateral directions)
function uniaxial(mat, k, εkk, st, ε_prev = zero(SymmetricTensor{2,3}))
    ε = ε_prev + SymmetricTensor{2,3}((i, j) -> (i == j == k) ? εkk - ε_prev[k, k] : 0.0)
    free = [i for i in 1:3 if i != k]
    local σ, C, st1
    for it in 1:30
        σ, C, st1 = return_mapping(mat, ε, st)
        r = [σ[i, i] for i in free]
        norm(r) < 1e-9 * max(1.0, abs(σ[k, k])) && break
        J = [C[i, i, j, j] for i in free, j in free]
        d = J \ r
        ε -= SymmetricTensor{2,3}((a, b) -> (a == b && a in free) ? d[findfirst(==(a), free)] : 0.0)
    end
    return ε, σ, st1
end

@testset "ConstitutiveModels" begin

@testset "stress–strain curves" begin
    steel = YunGardner2017(200e3, 355.0, 490.0, 0.02, 0.15, collect(range(0, 0.15; length = 50)))
    @test issorted(steel.σ)
    @test steel.σ[end] ≈ 490.0 rtol = 2e-3
    ts, tσ = calculate_true_stress_strain(steel)
    @test tσ[end] ≈ steel.σ[end] * 1.15 && ts[end] ≈ log(1.15)
    h = IsotropicHardening(steel, 200e3)
    @test h.εp[1] == 0
    @test h.σ[1] ≈ 355.0 * (1 + 355 / 200e3) rtol = 2e-3
    @test issorted(h.εp) && issorted(h.σ)
    wood = WoodPerpCompression(390.0, 5.3)
    @test wood.ϵ[1] == 0 && issorted(wood.ϵ) && issorted(wood.σ)
    @test wood.σ[3] ≈ 5.3 && wood.ϵ[3] ≈ 5.3 / 390
    @test wood.σ[end] > 2 * 5.3                    # densification
    hw = IsotropicHardening(wood, 390.0; σy = 5.3)
    @test hw.σ[1] == 5.3 && yield_stress(hw, 0.0)[1] == 5.3
    @test yield_stress(hw, 0.05)[1] ≈ 5.3 * (1 + 0.1 * 0.05 / (0.10 - 5.3 / 390)) rtol = 0.03
end

@testset "J2Solid" begin
    @test yield_stress(HARD, 0.0) == (586.0, (610.0 - 586.0) / 0.002)
    @test yield_stress(HARD, 0.02)[1] ≈ 700.0
    @test yield_stress(HARD, 0.5) == (793.0, 0.0)
    @test yield_stress(IsotropicHardening(50.0, 1000.0), 0.01) == (60.0, 1000.0)
    mat = J2Solid(E, ν, HARD)
    @test initial_state(mat) == PointState() && elastic_tangent(mat) == mat.C
    @test wave_modulus(mat) ≈ mat.κ + 4mat.μ / 3 && CM.wave_modulus(J2Solid(E, ν)) ≈ E * (1 - ν) / ((1 + ν) * (1 - 2ν))
    ε = SymmetricTensor{2,3}((1e-3, 2e-4, -3e-4, 0.0, 0.0, 5e-4))
    σ, C, st = return_mapping(mat, ε, PointState())
    @test C == mat.C && st.ε̄p == 0 && σ ≈ mat.C ⊡ ε
    st0 = PointState(SymmetricTensor{2,3}((2e-3, -1e-3, -1e-3, 0.0, 0.0, 1e-3)), 0.004)
    ε0 = SymmetricTensor{2,3}((8e-3, -2e-3, -2e-3, 1e-3, 0.0, 3e-3))
    σ0, Cep, st1 = return_mapping(mat, ε0, st0)
    @test von_mises(σ0) ≈ yield_stress(HARD, st1.ε̄p)[1] rtol = 1e-10
    @test st1.ε̄p > st0.ε̄p && equivalent_plastic_strain(st1) == st1.ε̄p
    @test tr(st1.εp - st0.εp) ≈ 0 atol = 1e-15
    @test tangent_error(mat, ε0, st0) < 1e-4 * E
    lin = J2Solid(E, ν, IsotropicHardening(400.0, 5000.0)); μ = lin.μ
    st = PointState(); τ = 0.0
    for k in 1:200
        γ = 0.02k / 200
        σ, _, st = return_mapping(lin, SymmetricTensor{2,3}((0.0, γ / 2, 0.0, 0.0, 0.0, 0.0)), st)
        τ = σ[1, 2]
        γp = max(0.0, (3μ * γ - sqrt(3) * 400.0) / (3μ + 5000.0))
        @test τ ≈ μ * (γ - γp) rtol = 1e-9
    end
    @test τ > 400 / sqrt(3)
end

@testset "OrthotropicElastic" begin
    o = OrthotropicElastic(11700.0, 900.0, 400.0, 731.0, 700.0, 73.0, 0.37, 0.47, 0.44)
    S = inv(o.C)
    σ = SymmetricTensor{2,3}((10.0, 0.0, 0.0, 0.0, 0.0, 0.0))
    ε = S ⊡ σ
    @test ε[1, 1] ≈ 10 / 11700 && ε[2, 2] ≈ -0.37 * 10 / 11700 && ε[3, 3] ≈ -0.47 * 10 / 11700
    τ = sym(0.0, 0.0, 0.0, 1.0, 0.0, 0.0)    # σ23
    @test (S ⊡ τ)[2, 3] ≈ 0.5 / 73.0                              # tensor shear strain = γ/2
    @test return_mapping(o, ε, nothing) == (o.C ⊡ ε, o.C, nothing) && initial_state(o) === nothing
    iso = OrthotropicElastic(E, E, E, E / (2(1 + ν)), E / (2(1 + ν)), E / (2(1 + ν)), ν, ν, ν)
    @test iso.C ≈ J2Solid(E, ν).C
    ti = OrthotropicElastic(; E_L = 11700.0, E_T = 390.0, G_LT = 731.0, G_TT = 73.1, ν_LT = 0.4, ν_TT = 0.4)
    @test ti.E == (11700.0, 390.0, 390.0) && ti.G == (731.0, 731.0, 73.1)
    @test_throws ArgumentError OrthotropicElastic(; E_L = 1.0, E_T = 1.0)
    @test_throws ArgumentError OrthotropicElastic(1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 0.9, 0.9, 0.9)
end

@testset "Oriented" begin
    o = OrthotropicElastic(; E_L = 11700.0, E_T = 390.0, G_LT = 731.0, G_TT = 73.1, ν_LT = 0.4, ν_TT = 0.4)
    r = Oriented(o; axis = 3, angle = π / 2)            # grain along global y
    @test r.C[2, 2, 2, 2] ≈ o.C[1, 1, 1, 1] && r.C[1, 1, 1, 1] ≈ o.C[2, 2, 2, 2]
    r2 = Oriented(o; e1 = (0, 1, 0), e2 = (-1, 0.2, 0))  # e2 orthogonalised
    @test r2.R ≈ r.R || r2.C ≈ r.C
    εg = SymmetricTensor{2,3}((1e-3, -4e-3, 2e-3, 5e-4, -3e-4, 2e-4))
    σg, Cg, _ = return_mapping(r, εg, nothing)
    σm, _, _ = return_mapping(o, rotated(εg, r.R'), nothing)
    @test σg ≈ rotated(σm, r.R) && material_stress(r, σg) ≈ σm && Cg ≈ r.C
    @test rotated(rotated(εg, r.R), r.R') ≈ εg && rotated(rotated(o.C, r.R), r.R') ≈ o.C
    # isotropic material: orientation changes nothing
    j = J2Solid(E, ν, HARD)
    rj = Oriented(j; e1 = (1, 1, 0), e2 = (0, 0, 1))
    st0 = PointState(SymmetricTensor{2,3}((2e-3, -1e-3, -1e-3, 0.0, 0.0, 1e-3)), 0.004)
    ε0 = SymmetricTensor{2,3}((8e-3, -2e-3, -2e-3, 1e-3, 0.0, 3e-3))
    # the plastic strain state is stored in material axes, so compare virgin states
    a = return_mapping(j, ε0, PointState()); b = return_mapping(rj, ε0, PointState())
    @test a[1] ≈ b[1] && a[2] ≈ b[2] && a[3].ε̄p ≈ b[3].ε̄p
    @test wave_modulus(rj) == wave_modulus(j)
    @test_throws ArgumentError Oriented(o, Tensor{2,3}((i, j) -> 1.0))
end

@testset "WoodCrushing" begin
    w = spf_no3_stud()
    @test w.strengths.fc_T == 5.3 && w.elastic.E[1] == 9000.0 && w.elastic.E[3] ≈ 300.0
    @test initial_state(w) == PointState() && elastic_tangent(w) == w.elastic.C
    S = inv(w.elastic.C)
    # yield across the grain at fc_T, along the grain at fc_L, in rolling shear at f_r
    for (σ, f) in ((sym(0.0, 0.0, -1.0, 0.0, 0.0, 0.0), 5.3),       # across the grain
                   (sym(-1.0, 0.0, 0.0, 0.0, 0.0, 0.0), 9.0),       # along the grain
                   (sym(0.0, 0.0, 0.0, 1.0, 0.0, 0.0), 0.5),        # rolling shear 23
                   (sym(0.0, 0.0, 0.0, 0.0, 0.0, 1.0), 1.5))        # longitudinal shear 12
        @test hill_stress(w, f * σ) ≈ 5.3
        εe = S ⊡ (f * σ)
        @test return_mapping(w, 0.999 * εe, PointState())[2] == w.elastic.C
        σp, Cep, st = return_mapping(w, 1.3 * εe, PointState())
        @test st.ε̄p > 0
        @test hill_stress(w, σp) ≈ yield_stress(w.hardening, st.ε̄p)[1] rtol = 1e-8
        @test tr(st.εp) ≈ 0 atol = 1e-14
    end
    # equal strengths and isotropic elasticity: Hill is von Mises
    iso = WoodCrushing(OrthotropicElastic(E, E, E, E / 2.6, E / 2.6, E / 2.6, ν, ν, ν), HARD;
                       fc_L = 586.0, fc_T = 586.0, f_v = 586 / sqrt(3), f_r = 586 / sqrt(3))
    j = J2Solid(E, ν, HARD)
    st0 = PointState(SymmetricTensor{2,3}((2e-3, -1e-3, -1e-3, 0.0, 0.0, 1e-3)), 0.004)
    ε0 = SymmetricTensor{2,3}((8e-3, -2e-3, -2e-3, 1e-3, 0.0, 3e-3))
    a = return_mapping(iso, ε0, st0); b = return_mapping(j, ε0, st0)
    @test a[1] ≈ b[1] rtol = 1e-8
    @test a[3].ε̄p ≈ b[3].ε̄p rtol = 1e-8
    @test a[3].εp ≈ b[3].εp rtol = 1e-7
    @test maximum(abs, a[2] - b[2]) < 1e-6 * E
    # consistent tangent of the anisotropic model
    st1 = PointState(SymmetricTensor{2,3}((1e-3, -5e-4, -3e-3, 2e-4, 0.0, 1e-4)), 0.01)
    ε1 = SymmetricTensor{2,3}((2e-3, -1e-3, -2e-2, 1e-3, 5e-4, 2e-3))
    @test return_mapping(w, ε1, st1)[3].ε̄p > 0.01
    @test tangent_error(w, ε1, st1; h = 1e-6) < 1e-5 * 9000
    # uniaxial compression across the grain: elastic slope E_T, then the hardening curve
    st = PointState(); σs = Float64[]; εs = Float64[]; ε = zero(SymmetricTensor{2,3})
    for εkk in range(0.0, -0.08; length = 41)[2:end]
        ε, σ, st = uniaxial(w, 3, εkk, st, ε)
        push!(εs, εkk); push!(σs, σ[3, 3])
        @test abs(σ[1, 1]) < 1e-8 && abs(σ[2, 2]) < 1e-8
        if st.ε̄p == 0
            @test σ[3, 3] ≈ 300.0 * εkk rtol = 1e-10
        else
            @test -σ[3, 3] ≈ yield_stress(w.hardening, st.ε̄p)[1] rtol = 1e-8
            @test st.ε̄p ≈ -st.εp[3, 3] rtol = 1e-8
        end
    end
    @test σs[1] ≈ 300.0 * εs[1]
    @test 5.3 < -σs[end] < 7.0
    # along the grain the strength is fc_L
    ε, σ, st = uniaxial(w, 1, -0.01, PointState())
    @test -σ[1, 1] ≈ yield_stress(w.hardening, st.ε̄p)[1] * 9.0 / 5.3 rtol = 1e-8
    @test_throws ArgumentError WoodCrushing(w.elastic, HARD; fc_L = 9.0, fc_T = 5.3, f_v = 1.5, f_r = 0.5)
end

@testset "CLTLayup" begin
    l = CLTLayup("175-5s"; longitudinal = spf_msr_1950(), transverse = spf_no3_stud())
    @test thickness(l) == 175 && l.orientations == [:L, :T, :L, :T, :L]
    ls = layers(l)
    @test length(ls) == 5 && ls[1][1] == 0 && ls[5][2] == 175 && ls[2] == (35.0, 70.0, ls[2][3])
    R1 = ls[1][3].R; R2 = ls[2][3].R
    @test R1[:, 1] ≈ [1, 0, 0] && R1[:, 3] ≈ [0, 0, 1]
    @test abs(R2[2, 1]) ≈ 1 && R2[:, 3] ≈ [0, 0, 1]
    @test ls[1][3].mat.elastic.E[1] == 11700.0 && ls[2][3].mat.elastic.E[1] == 9000.0
    # stiffness across the panel thickness is E_T of every layer, along x it is E_L of the L layers
    @test ls[1][3].C[3, 3, 3, 3] ≈ ls[1][3].mat.elastic.C[3, 3, 3, 3]
    @test ls[2][3].C[2, 2, 2, 2] ≈ ls[2][3].mat.elastic.C[1, 1, 1, 1]
    rotated = CLTLayup([35.0, 35.0], [:L, :T]; longitudinal = spf_msr_1950(), transverse = spf_no3_stud(),
                       major = (0, 1, 0), normal = (0, 0, 1))
    @test layers(rotated)[1][3].C[2, 2, 2, 2] ≈ ls[1][3].C[1, 1, 1, 1]
    @test_throws ArgumentError CLTLayup("999-9s"; longitudinal = spf_msr_1950(), transverse = spf_no3_stud())
    @test_throws ArgumentError CLTLayup([35.0], [:L, :T]; longitudinal = spf_msr_1950(), transverse = spf_no3_stud())
end

end

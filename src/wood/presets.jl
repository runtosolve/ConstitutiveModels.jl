# --------------------------------------------------------------------------------------------
# Wood material presets. Units MPa.
#
# Elastic ratios: EN 338 takes E_90,mean = E_0,mean / 30 for softwood lumber; the Wood Handbook
# (FPL-GTR-190, Table 5-1) gives E_T/E_L = 0.043 and E_R/E_L = 0.078 for clear Sitka spruce, with
# G_LR/E_L = 0.064, G_LT/E_L = 0.061, G_RT/E_L = 0.003 and ν_LR = 0.37, ν_LT = 0.47, ν_RT = 0.44.
# The presets below use the published longitudinal E, G and rolling shear modulus of the
# product and E_T = E_L / 30 by default; all of these are assumptions until calibrated against
# perpendicular-to-grain test data of the actual lumber.
# --------------------------------------------------------------------------------------------

"""
    nordic_xlam_e1_longitudinal(; E_T = E_L / 30, ν_LT = 0.4, ν_TT = 0.4, kwargs...)
    nordic_xlam_e1_transverse(; E_T = E_L / 30, ν_LT = 0.4, ν_TT = 0.4, kwargs...)

[`WoodCrushing`](@ref) materials of the two layer types of Nordic X-Lam E1 cross-laminated timber
(Nordic Structures technical guide NS-GT6, version 2026-02-01, "Material design properties", CSA O86
specified strengths, MPa): longitudinal layers of 1950Fb-1.7E S-P-F MSR lumber (E = 11 700,
G = 731, rolling shear modulus 73.1, fc = 19.3, fcp = 5.3, fv = 1.5, fs = 0.5) and transverse
layers of No. 3/Stud S-P-F (E = 9 000, G = 563, Gs = 56.3, fc = 9.0, fcp = 5.3, fv = 1.5,
fs = 0.5). The yield surface is drawn at the specified (design-level) strengths; `kwargs` go to
[`WoodPerpCompression`](@ref).
"""
function nordic_xlam_e1_longitudinal(; E_L = 11_700.0, E_T = E_L / 30, G_LT = 731.0, G_TT = 73.1, ν_LT = 0.4, ν_TT = 0.4,
                                     fc_L = 19.3, fc_T = 5.3, f_v = 1.5, f_r = 0.5, kwargs...)
    return WoodCrushing(; E_L, E_T, G_LT, G_TT, ν_LT, ν_TT, fc_L, fc_T, f_v, f_r, kwargs...)
end

function nordic_xlam_e1_transverse(; E_L = 9_000.0, E_T = E_L / 30, G_LT = 563.0, G_TT = 56.3, ν_LT = 0.4, ν_TT = 0.4,
                                   fc_L = 9.0, fc_T = 5.3, f_v = 1.5, f_r = 0.5, kwargs...)
    return WoodCrushing(; E_L, E_T, G_LT, G_TT, ν_LT, ν_TT, fc_L, fc_T, f_v, f_r, kwargs...)
end

"""
    spf_no3_stud(; kwargs...)
    spf_msr_1950(; kwargs...)

Aliases of the Nordic X-Lam presets for S-P-F No. 3/Stud and 1950Fb-1.7E MSR lumber.
"""
spf_no3_stud(; kwargs...) = nordic_xlam_e1_transverse(; kwargs...)
spf_msr_1950(; kwargs...) = nordic_xlam_e1_longitudinal(; kwargs...)

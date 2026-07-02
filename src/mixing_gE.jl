# Excess-Gibbs (Gᴱ) mixing rules: Huron-Vidal, MHV1, MHV2.
#
# Each carries the activity model it uses, so the pairing is explicit and
# type-checked (unlike the MATLAB `mixingrule` integer + separate activity
# handle that had to be kept consistent by hand).

"""
    HuronVidal(activity)

Huron-Vidal (infinite-pressure) excess-Gibbs mixing rule wrapping an
[`ActivityModel`](@ref), e.g. `HuronVidal(NRTL(...))`.
"""
struct HuronVidal{A<:ActivityModel} <: MixingRule; activity::A; end

"""
    MHV1(activity)

Modified Huron-Vidal first-order (MHV1) excess-Gibbs mixing rule wrapping an
[`ActivityModel`](@ref).
"""
struct MHV1{A<:ActivityModel}       <: MixingRule; activity::A; end

"""
    MHV2(activity)

Modified Huron-Vidal second-order (MHV2) excess-Gibbs mixing rule wrapping an
[`ActivityModel`](@ref).
"""
struct MHV2{A<:ActivityModel}       <: MixingRule; activity::A; end

# Huron-Vidal constant for the EOS (s = -ln(δ₁/δ₂)/(δ₁-δ₂) at infinite pressure).
_hv_s(eos) = -log((1 + delta1(eos)) / (1 + delta2(eos))) / (delta1(eos) - delta2(eos))
# The MATLAB code uses the PR value 0.623225 directly; keep that for parity.
_hv_s(::Union{PR,PR78}) = 0.623225
_hv_s(::SRK) = log(2)

# MHV q-coefficients: MHV1 linear (q1), MHV2 quadratic (q1, q2).
_mhv_q(::MHV1) = (-0.53, 0.0)
_mhv_q(::MHV2) = (-0.4347, -0.003654)

function mixing_a_b(rule::HuronVidal, eos::EquationOfState, mix::Mixture, T, x)
    aᵢ = a_pure(eos, mix.components, T)
    bᵢ = b_pure(eos, mix.components)
    gᴱ, _ = excess_gibbs(rule.activity, T, x)
    b = dot(x, bᵢ)
    a = b * (dot(x, aᵢ ./ bᵢ) - gᴱ * R * T / _hv_s(eos))
    (a, b)
end

function mixing_a_b(rule::MHV1, eos::EquationOfState, mix::Mixture, T, x)
    aᵢ = a_pure(eos, mix.components, T)
    bᵢ = b_pure(eos, mix.components)
    gᴱ, _ = excess_gibbs(rule.activity, T, x)
    q1, _ = _mhv_q(rule)
    b = dot(x, bᵢ)
    αᵢ = aᵢ ./ (bᵢ .* R .* T)
    α = (gᴱ + dot(x, log.(b ./ bᵢ)) + q1 * dot(x, αᵢ)) / q1
    (α * b * R * T, b)
end

function mixing_a_b(rule::MHV2, eos::EquationOfState, mix::Mixture, T, x)
    aᵢ = a_pure(eos, mix.components, T)
    bᵢ = b_pure(eos, mix.components)
    gᴱ, _ = excess_gibbs(rule.activity, T, x)
    q1, q2 = _mhv_q(rule)
    b = dot(x, bᵢ)
    αᵢ = aᵢ ./ (bᵢ .* R .* T)
    C = -gᴱ - dot(x, log.(b ./ bᵢ)) - q1 * dot(x, αᵢ) - q2 * dot(x, αᵢ .^ 2)
    α = (-q1 - sqrt(q1^2 - 4q2 * C)) / (2q2)
    (α * b * R * T, b)
end

# Fugacity coefficients for the Gᴱ rules (PR/SRK departure with activity term).
function fugacity_coefficients(eos::EquationOfState, rule::Union{HuronVidal,MHV1,MHV2},
                               mix::Mixture, T, p, x, phase)
    aᵢ = a_pure(eos, mix.components, T)
    bᵢ = b_pure(eos, mix.components)
    a, b = mixing_a_b(rule, eos, mix, T, x)
    _, γ = excess_gibbs(rule.activity, T, x)
    A = a * p / (R * T)^2
    B = b * p / (R * T)
    Z = compressibility(eos, mix, rule, T, p, x, phase)
    δ1, δ2 = delta1(eos), delta2(eos)
    logterm = log((Z + δ1 * B) / (Z + δ2 * B))
    common = @. bᵢ / b * (Z - 1) - log(Z - B)
    lnφ = _gE_fug_tail(rule, eos, aᵢ, bᵢ, a, b, T, γ, B, logterm, common)
    exp.(lnφ)
end

function _gE_fug_tail(rule::HuronVidal, eos, aᵢ, bᵢ, a, b, T, γ, B, logterm, common)
    δ1, δ2 = delta1(eos), delta2(eos)
    s = _hv_s(eos)
    @. common - 1 / (δ1 - δ2) * (aᵢ / (bᵢ * R * T) - log(γ) / s) * logterm
end

function _gE_fug_tail(rule::MHV1, eos, aᵢ, bᵢ, a, b, T, γ, B, logterm, common)
    δ1, δ2 = delta1(eos), delta2(eos)
    q1, _ = _mhv_q(rule)
    @. common - 1 / (δ1 - δ2) *
       (aᵢ / (bᵢ * R * T) + log(γ) / q1 + log(b / bᵢ) / q1 + (bᵢ / b - 1) / q1) * logterm
end

function _gE_fug_tail(rule::MHV2, eos, aᵢ, bᵢ, a, b, T, γ, B, logterm, common)
    δ1, δ2 = delta1(eos), delta2(eos)
    q1, q2 = _mhv_q(rule)
    α = a / (b * R * T)
    αᵢ = aᵢ ./ (bᵢ .* R .* T)
    @. common - 1 / (δ1 - δ2) *
       (q1 * αᵢ + q2 * (α^2 + αᵢ^2) + log(γ) + log(b / bᵢ) + bᵢ / b - 1) /
       (q1 + 2q2 * α) * logterm
end

# Residual (departure) properties from the cubic EOS.
#
# Everything reduces to a(T), da/dT, d²a/dT² plus the compressibility. In the
# MATLAB code those temperature derivatives were spelled out by hand for each
# EOS — tedious and easy to get wrong. Here `ForwardDiff` differentiates the
# mixing rule's a(T) directly, so any current or future EOS/mixing-rule gets
# exact residual properties with no extra algebra.

"""
    residual_properties(eos, rule, mix, T, p, x, phase) -> NamedTuple

Residual molar properties of composition `x` in the given `phase` at `T` [K] and
`p` [Pa]:

- `HR`   residual enthalpy       [J/mol]
- `SR`   residual entropy        [J/(mol·K)]
- `GR`   residual Gibbs energy   [J/mol]
- `VR`   residual volume         [m³/mol]
- `CpR`  residual isobaric  heat capacity [J/(mol·K)]
- `CvR`  residual isochoric heat capacity [J/(mol·K)]
"""
function residual_properties(eos::EquationOfState, rule::MixingRule,
                             mix::Mixture, T, p, x, phase)
    a_of_T(τ) = mixing_a_b(rule, eos, mix, τ, x)[1]
    a   = a_of_T(T)
    da  = ForwardDiff.derivative(a_of_T, T)
    d2a = ForwardDiff.derivative(τ -> ForwardDiff.derivative(a_of_T, τ), T)
    b   = mixing_a_b(rule, eos, mix, T, x)[2]

    Z = compressibility(eos, mix, rule, T, p, x, phase)
    B = b * p / (R * T)
    δ1, δ2 = delta1(eos), delta2(eos)
    u, w = δ1 + δ2, δ1 * δ2

    I = log((Z + δ1 * B) / (Z + δ2 * B)) / (δ1 - δ2)   # shared departure integral

    HR = R * T * (Z - 1) + (T * da - a) / b * I
    SR = R * log(Z - B) + da / b * I
    GR = HR - T * SR
    VR = R * T * (Z - 1) / p
    CvR = -T * d2a / b * I

    # Cp - Cv from the mechanical EOS derivatives (avoids needing dZ/dT).
    V = Z * R * T / p
    den = V^2 + u * b * V + w * b^2
    dPdT = R / (V - b) - da / den
    dPdV = -R * T / (V - b)^2 + a * (2V + u * b) / den^2
    CpR = CvR - T * dPdT^2 / dPdV - R

    (; HR, SR, GR, VR, CpR, CvR)
end

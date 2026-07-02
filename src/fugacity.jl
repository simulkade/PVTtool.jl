# Fugacity coefficients φᵢ.
#
# The expression depends on the mixing rule, so we dispatch on the rule type:
# the four `if mixing_rule_num == …` branches of the MATLAB PREOS become four
# methods (van der Waals here; the activity-based rules live with §activity).

"""
    fugacity_coefficients(eos, rule, mix, T, p, x, phase) -> Vector

Fugacity coefficients of every component for composition `x` of the given
`phase` (`Liquid()` or `Vapor()`) at temperature `T` [K] and pressure `p` [Pa].
"""
function fugacity_coefficients(eos::EquationOfState, rule::VanDerWaals,
                               mix::Mixture, T, p, x, phase)
    aᵢ = a_pure(eos, mix.components, T)
    bᵢ = b_pure(eos, mix.components)
    a, b = mixing_a_b(rule, eos, mix, T, x)
    A = a * p / (R * T)^2
    B = b * p / (R * T)
    Z = compressibility(eos, mix, rule, T, p, x, phase)
    δ1, δ2 = delta1(eos), delta2(eos)

    kij = mix.kij
    n = length(x)
    # sᵢ = Σⱼ xⱼ √(aᵢaⱼ)(1 - kᵢⱼ)  =  ∂(n²a)/∂nᵢ / (2·)… the vdW cross term.
    s = [sum(x[j] * sqrt(aᵢ[i] * aᵢ[j]) * (1 - kij[i, j]) for j in 1:n) for i in 1:n]

    logterm = log((Z + δ1 * B) / (Z + δ2 * B))
    lnφ = @. bᵢ / b * (Z - 1) - log(Z - B) +
             A / ((δ1 - δ2) * B) * (bᵢ / b - 2 * s / a) * logterm
    exp.(lnφ)
end

# Isothermal two-phase flash by successive substitution.

"Wilson-correlation K-value estimate, the standard flash initial guess."
wilson_k(comps, T, p) =
    [c.Pc / p * exp(5.37 * (1 + c.ω) * (1 - c.Tc / T)) for c in comps]

# GDEM (general dominant eigenvalue method) extrapolation of the log-K sequence,
# applied periodically to accelerate successive substitution.
function _gdem(lnK, dg1, dg2)
    s = dot(dg2, dg2)
    s < 1e-20 && return lnK
    λ = dot(dg1, dg2) / s
    (0.01 < λ < 0.99) ? lnK .+ λ / (1 - λ) .* dg1 : lnK
end

# Shared successive-substitution core. `phaseA`/`phaseB` pick the EOS roots for
# the two equilibrium phases, so the same loop serves VLE (Liquid/Vapor) and LLE
# (Liquid/Liquid). Returns (β, x, y) with K = φ(x, phaseA) / φ(y, phaseB).
function _ss_flash(eos, rule, mix, T, p, phaseA, phaseB, K0; tol, maxiter)
    z = mix.z
    K = copy(K0)
    lnK_prev = log.(K)
    dg_prev = zero(lnK_prev)
    for j in 1:maxiter
        β = solve_rachford_rice(z, K)
        x = z ./ (1 .+ β .* (K .- 1))
        y = K .* x
        φA = fugacity_coefficients(eos, rule, mix, T, p, x, phaseA)
        φB = fugacity_coefficients(eos, rule, mix, T, p, y, phaseB)
        lnK = log.(φA ./ φB)
        dg = lnK .- lnK_prev
        sum(abs2, dg) < tol && (K = exp.(lnK); break)
        if j % 5 == 0 && j >= 10               # periodic GDEM acceleration
            lnK = _gdem(lnK, dg, dg_prev)
        end
        dg_prev = dg
        lnK_prev = lnK
        K = exp.(lnK)
    end
    β = solve_rachford_rice(z, K)
    if 0 < β < 1                               # consistent compositions from final K
        x = z ./ (1 .+ β .* (K .- 1))
        (β, x, K .* x)
    else                                       # single phase: no split
        (β, copy(z), copy(z))
    end
end

"""
    vle_flash(eos, rule, mix; T, p, tol, maxiter) -> (; y, x, β)

Isothermal vapor-liquid equilibrium flash at temperature `T` [K] and pressure
`p` [Pa]. Returns vapor composition `y`, liquid composition `x`, and vapor mole
fraction `β`. If the feed is single-phase, `β` is `0` or `1` and `x == y == z`.
"""
function vle_flash(eos::EquationOfState, rule::MixingRule, mix::Mixture;
                   T, p, tol = 1e-12, maxiter = 200)
    K0 = wilson_k(mix.components, T, p)
    β, x, y = _ss_flash(eos, rule, mix, T, p, Liquid(), Vapor(), K0; tol, maxiter)
    (; y, x, β)
end

"""
    lle_flash(eos, rule, mix; T, p, tol, maxiter) -> (; x1, x2, β)

Isothermal liquid-liquid equilibrium flash. Both phases use the liquid Z-root
(K = φˡ¹/φˡ²). Returns the two liquid compositions `x1`, `x2` and the mole
fraction `β` of the second liquid phase. Activity-based mixing rules (e.g.
`HuronVidal(NRTL(...))`) are usually needed for a genuine liquid split.
"""
function lle_flash(eos::EquationOfState, rule::MixingRule, mix::Mixture;
                   T, p, tol = 1e-12, maxiter = 200)
    K0 = wilson_k(mix.components, T, p)
    β, x1, x2 = _ss_flash(eos, rule, mix, T, p, Liquid(), Liquid(), K0; tol, maxiter)
    (; x1, x2, β)
end

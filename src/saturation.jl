# Saturation points: bubble and dew, at fixed temperature (→ pressure) or fixed
# pressure (→ temperature). All four use EOS K-values K = φˡ/φᵛ in a successive-
# substitution loop; the pressure variants update P multiplicatively (P·S drives
# the saturation sum to 1), the temperature variants take a damped Newton step
# with a Wilson surrogate for dS/dT.

# K = φ(liquid, x) / φ(vapor, y).
_kval(eos, rule, mix, T, p, x, y) =
    fugacity_coefficients(eos, rule, mix, T, p, x, Liquid()) ./
    fugacity_coefficients(eos, rule, mix, T, p, y, Vapor())

_wilson_kP(c, T) = c.Pc * exp(5.37 * (1 + c.ω) * (1 - c.Tc / T))  # = K_wilson · P

"""
    bubble_pressure(eos, rule, mix; T, tol, maxiter) -> (; P, y, converged)

Bubble-point pressure [Pa] and incipient-vapor composition `y` at temperature
`T` [K] for feed `mix.z`.
"""
function bubble_pressure(eos::EquationOfState, rule::MixingRule, mix::Mixture;
                         T, tol = 1e-7, maxiter = 100)
    z, comps = mix.z, mix.components
    KP = _wilson_kP.(comps, T)
    P = max(dot(z, KP), 1e2)
    K = KP ./ P
    y = K .* z; y ./= sum(y)
    converged = false
    for _ in 1:maxiter
        Knew = _kval(eos, rule, mix, T, P, z, y)
        S = dot(Knew, z)
        P = max(P * S, 1e2)
        y = Knew .* z ./ S; y ./= sum(y)
        errK = maximum(abs.(Knew .- K) ./ max.(abs.(K), 1e-10))
        K = Knew
        if errK < tol && abs(S - 1) < tol
            converged = true
            break
        end
    end
    (; P, y, converged)
end

"""
    dew_pressure(eos, rule, mix; T, tol, maxiter) -> (; P, x, converged)

Dew-point pressure [Pa] and incipient-liquid composition `x` at temperature `T`.
"""
function dew_pressure(eos::EquationOfState, rule::MixingRule, mix::Mixture;
                      T, tol = 1e-7, maxiter = 100)
    z, comps = mix.z, mix.components
    KP = _wilson_kP.(comps, T)
    P = max(1 / sum(z ./ KP), 1e2)
    K = KP ./ P
    x = z ./ K; x ./= sum(x)
    converged = false
    for _ in 1:maxiter
        Knew = _kval(eos, rule, mix, T, P, x, z)
        H = sum(z ./ Knew)
        P = max(P / H, 1e2)
        x = z ./ Knew; x ./= sum(x)
        errK = maximum(abs.(Knew .- K) ./ max.(abs.(K), 1e-10))
        K = Knew
        if errK < tol && abs(H - 1) < tol
            converged = true
            break
        end
    end
    (; P, x, converged)
end

# Wilson-surrogate slope dS/dT used to warm-start and damp the T iterations.
_dS_dT(z, K, comps, T) = sum(z[i] * K[i] * 5.37 * (1 + comps[i].ω) * comps[i].Tc / T^2
                             for i in eachindex(z))

"""
    bubble_temperature(eos, rule, mix; p, tol, maxiter) -> (; T, y, converged)

Bubble-point temperature [K] and incipient-vapor composition `y` at pressure `p`.
"""
function bubble_temperature(eos::EquationOfState, rule::MixingRule, mix::Mixture;
                            p, T0 = 300.0, tol = 1e-7, maxiter = 100)
    z, comps = mix.z, mix.components
    T = T0
    for _ in 1:30                                   # Wilson-only warm start
        Kw = _wilson_kP.(comps, T) ./ p
        S = dot(z, Kw)
        T -= (S - 1) / max(_dS_dT(z, Kw, comps, T), 1e-20)
        T = clamp(T, 50, 3000)
    end
    Kw = _wilson_kP.(comps, T) ./ p
    y = Kw .* z; y ./= sum(y)
    K = Kw
    converged = false
    for _ in 1:maxiter
        Knew = _kval(eos, rule, mix, T, p, z, y)
        S = dot(Knew, z)
        y = Knew .* z ./ S; y ./= sum(y)
        T -= 0.3 * (S - 1) / max(_dS_dT(z, Knew, comps, T), 1e-20)
        T = clamp(T, 50, 3000)
        errK = maximum(abs.(Knew .- K) ./ max.(abs.(K), 1e-10))
        K = Knew
        if errK < tol && abs(S - 1) < tol
            converged = true
            break
        end
    end
    (; T, y, converged)
end

"""
    dew_temperature(eos, rule, mix; p, tol, maxiter) -> (; T, x, converged)

Dew-point temperature [K] and incipient-liquid composition `x` at pressure `p`.
"""
function dew_temperature(eos::EquationOfState, rule::MixingRule, mix::Mixture;
                         p, T0 = 300.0, tol = 1e-7, maxiter = 100)
    z, comps = mix.z, mix.components
    T = T0
    for _ in 1:30
        Kw = _wilson_kP.(comps, T) ./ p
        H = sum(z ./ Kw)
        T -= (H - 1) / min(-_dS_dT(z, 1 ./ Kw, comps, T), -1e-20)
        T = clamp(T, 50, 3000)
    end
    Kw = _wilson_kP.(comps, T) ./ p
    x = z ./ Kw; x ./= sum(x)
    K = Kw
    converged = false
    for _ in 1:maxiter
        Knew = _kval(eos, rule, mix, T, p, x, z)
        H = sum(z ./ Knew)
        x = z ./ Knew; x ./= sum(x)
        T -= 0.3 * (H - 1) / min(-_dS_dT(z, 1 ./ Knew, comps, T), -1e-20)
        T = clamp(T, 50, 3000)
        errK = maximum(abs.(Knew .- K) ./ max.(abs.(K), 1e-10))
        K = Knew
        if errK < tol && abs(H - 1) < tol
            converged = true
            break
        end
    end
    (; T, x, converged)
end

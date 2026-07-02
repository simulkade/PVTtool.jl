# Cubic equations of state.
#
# PR, PR78 and SRK are all the same generic two-parameter cubic,
#
#     P = RT/(V - b) - a(T) / ((V + δ₁ b)(V + δ₂ b)),
#
# differing only in the constants (Ωa, Ωb, δ₁, δ₂) and the α(T) `m` correlation.
# We encode those differences as methods dispatched on the EOS type, so adding a
# new cubic EOS is a struct plus a few one-liners — no existing code changes.

"""
    EquationOfState

Abstract supertype for cubic equations of state. Concrete subtypes (`PR`,
`PR78`, `SRK`) select behaviour by dispatch through the small set of methods
`delta1`, `delta2`, `omega_a`, `omega_b`, and `m_factor`. To add a new cubic
EOS, define a `struct <: EquationOfState` and those five methods — nothing else
in the package needs to change.
"""
abstract type EquationOfState end

"Peng-Robinson (1976) cubic equation of state."
struct PR   <: EquationOfState end

"Peng-Robinson (1978) cubic EOS, with the acentric-factor-dependent `m` correlation for ω > 0.491."
struct PR78 <: EquationOfState end

"Soave-Redlich-Kwong cubic equation of state."
struct SRK  <: EquationOfState end

# EOS-specific constants -----------------------------------------------------
delta1(::Union{PR,PR78}) = 1 + sqrt(2)
delta2(::Union{PR,PR78}) = 1 - sqrt(2)
delta1(::SRK) = 1.0
delta2(::SRK) = 0.0

omega_a(::Union{PR,PR78}) = 0.457235
omega_b(::Union{PR,PR78}) = 0.077796
omega_a(::SRK) = 0.42748
omega_b(::SRK) = 0.08664

m_factor(::PR, ω)  = 0.37464 + 1.54226ω - 0.26992ω^2
m_factor(::SRK, ω) = 0.480 + 1.574ω - 0.176ω^2
m_factor(::PR78, ω) = ω ≤ 0.491 ?
    0.374640 + 1.54226ω - 0.26992ω^2 :
    0.379642 + 1.48503ω - 0.164423ω^2 + 0.016666ω^3

# Pure-component parameters (vectorised over the mixture) ---------------------

"Attractive parameter aᵢ(T) [Pa·m⁶/mol²] for every component."
function a_pure(eos::EquationOfState, comps, T)
    map(comps) do c
        ac = omega_a(eos) * (R * c.Tc)^2 / c.Pc
        α  = (1 + m_factor(eos, c.ω) * (1 - sqrt(T / c.Tc)))^2
        ac * α
    end
end

"Co-volume bᵢ [m³/mol] for every component (temperature independent)."
b_pure(eos::EquationOfState, comps) =
    [omega_b(eos) * R * c.Tc / c.Pc for c in comps]

# Cubic solver ---------------------------------------------------------------

"""
    cubic_real_roots(c2, c1, c0)

Real roots of the monic cubic z³ + c2·z² + c1·z + c0 = 0 (Cardano's method).
Returns a tuple of 1 or 3 real roots. Cheaper and allocation-free compared with
forming a companion matrix, and differentiable.
"""
function cubic_real_roots(c2, c1, c0)
    # Depress to t³ + p·t + q with z = t - c2/3.
    p = c1 - c2^2 / 3
    q = 2c2^3 / 27 - c2 * c1 / 3 + c0
    shift = c2 / 3
    Δ = (q / 2)^2 + (p / 3)^3
    if Δ > 0                         # one real root
        s = cbrt(-q / 2 + sqrt(Δ))
        t = cbrt(-q / 2 - sqrt(Δ))
        return (s + t - shift,)
    else                             # three real roots (trigonometric form)
        r = sqrt(-p^3 / 27)
        φ = acos(clamp(-q / 2 / r, -1, 1))
        m = 2 * cbrt(r)
        return (m * cos(φ / 3) - shift,
                m * cos((φ + 2π) / 3) - shift,
                m * cos((φ + 4π) / 3) - shift)
    end
end

"Physical Z-roots (real and greater than B) for the mixture at (T, p, x)."
function z_roots(eos::EquationOfState, mix::Mixture, rule, T, p, x)
    a, b = mixing_a_b(rule, eos, mix, T, x)
    A = a * p / (R * T)^2
    B = b * p / (R * T)
    u = delta1(eos) + delta2(eos)
    w = delta1(eos) * delta2(eos)
    c2 = -(1 + B - u * B)
    c1 = A + w * B^2 - u * B - u * B^2
    c0 = -(A * B + w * B^2 + w * B^3)
    roots = cubic_real_roots(c2, c1, c0)
    phys = filter(z -> z > B, roots)
    isempty(phys) ? (B + 1e-8,) : phys
end

"Phase tag selecting the smallest physical Z-root (liquid). See [`Vapor`](@ref)."
struct Liquid end

"Phase tag selecting the largest physical Z-root (vapor). See [`Liquid`](@ref)."
struct Vapor end

"Compressibility factor of the requested phase."
compressibility(eos, mix, rule, T, p, x, ::Liquid) = minimum(z_roots(eos, mix, rule, T, p, x))
compressibility(eos, mix, rule, T, p, x, ::Vapor)  = maximum(z_roots(eos, mix, rule, T, p, x))

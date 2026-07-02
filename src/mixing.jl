# Mixing rules combine pure-component (aᵢ, bᵢ) into mixture (a, b).
#
# The rule is a *type*, not an integer flag. Rules that need an activity model
# carry it as a field, which pairs the two consistently (in MATLAB the mixing
# rule number and the activity-model handle were separate and had to agree).

"""
    MixingRule

Abstract supertype for mixing rules that combine pure-component `(aᵢ, bᵢ)` into
mixture `(a, b)`. A concrete rule implements `mixing_a_b(rule, eos, mix, T, x)`
and a `fugacity_coefficients` method. Excess-Gibbs rules additionally carry an
[`ActivityModel`](@ref). See [`VanDerWaals`](@ref), [`HuronVidal`](@ref),
[`MHV1`](@ref), [`MHV2`](@ref).
"""
abstract type MixingRule end

"Classical van der Waals one-fluid mixing with EOS interaction parameters `kij`."
struct VanDerWaals <: MixingRule end

"""
    mixing_a_b(rule, eos, mix, T, x) -> (a, b)

Mixture attractive parameter `a` [Pa·m⁶/mol²] and co-volume `b` [m³/mol] for
composition `x` at temperature `T`. Written to accept ForwardDiff `Dual`s in `T`
so residual properties can differentiate it.
"""
function mixing_a_b(::VanDerWaals, eos::EquationOfState, mix::Mixture, T, x)
    aᵢ = a_pure(eos, mix.components, T)
    bᵢ = b_pure(eos, mix.components)
    kij = mix.kij
    n = length(x)
    a = zero(eltype(aᵢ))
    @inbounds for i in 1:n, j in 1:n
        a += x[i] * x[j] * sqrt(aᵢ[i] * aᵢ[j]) * (1 - kij[i, j])
    end
    b = dot(x, bᵢ)
    (a, b)
end

# Activity-coefficient (excess-Gibbs) models.
#
# Each model is a struct that owns *its own* interaction parameters — the
# monolithic MATLAB `BIP` object that mixed EOS, NRTL, Wilson and UNIQUAC
# parameters together is gone. Every model implements
#
#     excess_gibbs(model, T, x) -> (gᴱ/RT, γ)
#
# with a single general N-component formula (the MATLAB N==2 special cases are
# dropped — the general form is correct for binaries too). All are ForwardDiff-
# compatible in T so the activity-based mixing rules stay differentiable.

"""
    ActivityModel

Abstract supertype for excess-Gibbs / activity-coefficient models. Every concrete
model owns its own interaction parameters and implements
[`excess_gibbs`](@ref)`(model, T, x)`. See [`NRTL`](@ref), [`Wilson`](@ref),
[`UNIQUAC`](@ref).
"""
abstract type ActivityModel end

"""
    excess_gibbs(model, T, x) -> (gᴱ_RT, γ)

Dimensionless excess Gibbs energy `gᴱ/RT` and the activity-coefficient vector `γ`
for composition `x` at temperature `T` [K], for the given [`ActivityModel`](@ref).
"""
function excess_gibbs end

# --- NRTL -------------------------------------------------------------------
"""
    NRTL(; cons, alpha, tdep=0, tdep2=0, tdepm1=0, tdeplog=0)

Non-random two-liquid model. `cons`+`tdep`·T+`tdep2`·T²+`tdepm1`/T+`tdeplog`·lnT
is the interaction-energy matrix Δgᵢⱼ [J/mol]; `alpha` is the non-randomness
matrix. All are n×n.
"""
struct NRTL <: ActivityModel
    cons::Matrix{Float64}
    tdep::Matrix{Float64}
    tdep2::Matrix{Float64}
    tdepm1::Matrix{Float64}
    tdeplog::Matrix{Float64}
    alpha::Matrix{Float64}
end
function NRTL(; cons, alpha, tdep = zero(cons), tdep2 = zero(cons),
             tdepm1 = zero(cons), tdeplog = zero(cons))
    NRTL(cons, tdep, tdep2, tdepm1, tdeplog, alpha)
end

function excess_gibbs(m::NRTL, T, x)
    A = m.cons .+ m.tdep .* T .+ m.tdep2 .* T^2 .+ m.tdepm1 ./ T .+ m.tdeplog .* log(T)
    A = A - Diagonal(A)                       # τᵢᵢ = 0
    τ = A ./ (R * T)
    G = exp.(-m.alpha .* τ)                   # note Gᵢᵢ = 1 (do NOT zero it)
    M = G .* τ
    D = G' * x                                # Dⱼ = Σₖ xₖ Gₖⱼ
    E = M' * x                                # Eⱼ = Σₖ xₖ τₖⱼ Gₖⱼ
    gᴱ = dot(x, E ./ D)
    γ = exp.(E ./ D .+ M * (x ./ D) .- G * ((x ./ D .^ 2) .* E))
    (gᴱ, γ)
end

# --- Wilson -----------------------------------------------------------------
"""
    Wilson(; cons, tdep=0)

Wilson model. Λ = `cons` + `tdep`·T (n×n, with Λᵢᵢ = 1).
"""
struct Wilson <: ActivityModel
    cons::Matrix{Float64}
    tdep::Matrix{Float64}
end
Wilson(; cons, tdep = zero(cons)) = Wilson(cons, tdep)

function excess_gibbs(m::Wilson, T, x)
    Λ = m.cons .+ m.tdep .* T
    s = Λ * x                                 # sᵢ = Σⱼ Λᵢⱼ xⱼ
    gᴱ = -dot(x, log.(s))
    γ = exp.(1 .- log.(s) .- Λ' * (x ./ s))
    (gᴱ, γ)
end

# --- UNIQUAC ----------------------------------------------------------------
"""
    UNIQUAC(; cons, r, q, tdep=0, z=10)

Universal quasi-chemical model. Interaction energies Δuᵢⱼ = `cons` + `tdep`·T
[J/mol]; `r`, `q` are the volume and surface parameters (length-n); `z` is the
coordination number. This is the standard combinatorial + residual formula (the
reference's general-N form was defective and is corrected here).
"""
struct UNIQUAC <: ActivityModel
    cons::Matrix{Float64}
    tdep::Matrix{Float64}
    r::Vector{Float64}
    q::Vector{Float64}
    z::Float64
end
UNIQUAC(; cons, r, q, tdep = zero(cons), z = 10.0) = UNIQUAC(cons, tdep, r, q, z)

function excess_gibbs(m::UNIQUAC, T, x)
    r, q, z = m.r, m.q, m.z
    A = m.cons .+ m.tdep .* T
    A = A - Diagonal(A)
    τ = exp.(-A ./ (R * T))                   # τᵢⱼ = exp(-Δuᵢⱼ/RT), τᵢᵢ = 1
    φ = x .* r ./ dot(x, r)                    # segment fractions
    θ = x .* q ./ dot(x, q)                    # area fractions
    l = z / 2 .* (r .- q) .- (r .- 1)
    S = τ' * θ                                 # Sⱼ = Σᵢ θᵢ τᵢⱼ
    comb = dot(x, log.(φ ./ x)) + z / 2 * dot(x, q .* log.(θ ./ φ))
    res = -dot(x, q .* log.(S))
    gᴱ = comb + res
    lnγ = log.(φ ./ x) .+ z / 2 .* q .* log.(θ ./ φ) .+ l .- φ ./ x .* dot(x, l) .+
          q .* (1 .- log.(S) .- τ * (θ ./ S))
    (gᴱ, exp.(lnγ))
end

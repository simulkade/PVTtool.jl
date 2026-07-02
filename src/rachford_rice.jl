# Rachford-Rice: given feed z and K-values, find the vapor fraction V solving
#
#     f(V) = Σᵢ zᵢ (Kᵢ - 1) / (1 + V(Kᵢ - 1)) = 0.
#
# f is monotonically decreasing, so a sign check at the endpoints tells us
# whether the feed is single-phase; otherwise a bracketed solve is bullet-proof.

"""
    solve_rachford_rice(z, K) -> V

Vapor fraction for feed `z` and K-values `K`. Returns `0.0` if the feed is a
subcooled liquid (bubble point not reached) or `1.0` if a superheated vapor.
"""
function solve_rachford_rice(z, K)
    f(V) = sum(z[i] * (K[i] - 1) / (1 + V * (K[i] - 1)) for i in eachindex(z))
    f(0.0) <= 0 && return 0.0   # liquid: Σ zᵢ(Kᵢ-1) ≤ 0
    f(1.0) >= 0 && return 1.0   # vapor:  Σ zᵢ(Kᵢ-1)/Kᵢ ≥ 0
    find_zero(f, (0.0, 1.0), Roots.Brent())
end

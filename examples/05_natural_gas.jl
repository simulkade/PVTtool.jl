# Example 5 — Multicomponent natural-gas flash with binary interaction parameters.
#
# A six-component gas/condensate feed is flashed at separator conditions. Non-zero
# kij between the light gases and the heavy end (and with CO2/N2) are supplied
# through the mixture's kij matrix.
#
# Run with:  julia --project=. examples/05_natural_gas.jl

using PVTtool
using Printf

names = ["N2", "CO2", "CH4", "C2H6", "C3H8", "C10H22"]
comps = component(names)
z = [0.02, 0.03, 0.75, 0.08, 0.05, 0.07]

# Symmetric kij matrix (0 unless noted); heavy end interacts with the light gases.
n = length(comps)
kij = zeros(n, n)
kij[3, 6] = kij[6, 3] = 0.045   # CH4 – n-C10
kij[1, 3] = kij[3, 1] = 0.025   # N2  – CH4
kij[2, 3] = kij[3, 2] = 0.095   # CO2 – CH4

mix = Mixture(comps; z, kij)
eos, rule = PR(), VanDerWaals()
T, p = 280.0, 40e5              # 280 K, 40 bar

y, x, β = vle_flash(eos, rule, mix; T, p)

@printf("Natural-gas flash at %.0f K, %.0f bar   →   vapor fraction β = %.4f\n\n", T, p/1e5, β)
@printf("%-10s %8s %10s %10s %8s\n", "component", "feed z", "liquid x", "vapor y", "K")
println("-"^48)
for i in 1:n
    K = β == 0 || β == 1 ? 1.0 : y[i] / x[i]
    @printf("%-10s %8.4f %10.4f %10.4f %8.3f\n", names[i], z[i], x[i], y[i], K)
end

stab = stability_test(eos, rule, mix; T, p)
println("\nStability of the feed: ", stab.overall)

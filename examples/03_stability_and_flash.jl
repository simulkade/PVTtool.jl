# Example 3 — Phase stability and flash across a pressure sweep.
#
# As pressure rises at fixed temperature, a two-phase mixture is compressed into
# a single liquid. The stability test and the flash agree on where that happens:
# stability flips from :unstable to :stable exactly as β reaches 0.
#
# Run with:  julia --project=. examples/03_stability_and_flash.jl

using PVTtool
using Printf

comps = component(["CH4", "C10H22"])
mix   = Mixture(comps; z = [0.6, 0.4])
eos, rule = PR(), VanDerWaals()
T = 300.0

println("Methane/n-decane (z = [0.6, 0.4]) at $(T) K\n")
@printf("%10s | %-12s | %8s\n", "P [bar]", "stability", "β (vapor)")
println("-"^38)
for P in (50e5, 100e5, 150e5, 175e5, 200e5, 225e5)
    stab = stability_test(eos, rule, mix; T, p = P)
    _, _, β = vle_flash(eos, rule, mix; T, p = P)
    @printf("%10.1f | %-12s | %8.4f\n", P / 1e5, string(stab.overall), β)
end

println("\nUnstable feeds split (0 < β < 1); once stable, the flash returns β = 0.")

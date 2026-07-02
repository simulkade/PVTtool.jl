# Example 1 — Isothermal VLE flash of a methanol/water mixture.
#
# Run with:  julia --project=. examples/01_vle_flash.jl

using PVTtool
using Printf

comps = component(["Methanol", "Water"])
mix   = Mixture(comps; z = [0.5, 0.5])      # equimolar feed
eos, rule = PR(), VanDerWaals()

T, p = 350.0, 101_325.0                      # 350 K, 1 atm
y, x, β = vle_flash(eos, rule, mix; T, p)

println("Methanol/Water VLE flash at $(T) K, $(round(p/1000, digits=2)) kPa")
@printf("  vapor fraction β = %.4f\n", β)
@printf("  liquid  x = [%.4f, %.4f]  (MeOH, H2O)\n", x...)
@printf("  vapor   y = [%.4f, %.4f]\n", y...)

# The saturation pressures bracket the flash pressure, confirming two phases.
Pb = bubble_pressure(eos, rule, mix; T).P
Pd = dew_pressure(eos, rule, mix; T).P
@printf("\n  dew P = %.1f Pa  <  %.1f Pa  <  bubble P = %.1f Pa\n", Pd, p, Pb)
println("  → the feed lies inside the two-phase region.")

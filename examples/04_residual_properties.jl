# Example 4 — Residual (departure) properties versus temperature.
#
# Residual properties measure the departure of the real fluid from ideal-gas
# behaviour at the same T and p. Here we trace the liquid-phase residual enthalpy
# and heat capacity of a light-oil mixture. All temperature derivatives are taken
# with ForwardDiff, so no departure-function algebra is hand-coded.
#
# Run with:  julia --project=. examples/04_residual_properties.jl

using PVTtool
using Printf

comps = component(["C3H8", "C10H22"])       # propane + n-decane
mix   = Mixture(comps; z = [0.4, 0.6])
eos, rule = PR(), VanDerWaals()
p = 50e5                                      # 50 bar

println("Liquid residual properties of propane/n-decane at $(round(p/1e5)) bar\n")
@printf("%8s | %12s %12s %12s\n", "T [K]", "HR [J/mol]", "SR [J/mol/K]", "CpR [J/mol/K]")
println("-"^54)
for T in 300.0:20.0:400.0
    _, x, _ = vle_flash(eos, rule, mix; T, p)   # liquid composition at these conditions
    props = residual_properties(eos, rule, mix, T, p, x, Liquid())
    @printf("%8.1f | %12.1f %12.3f %12.3f\n", T, props.HR, props.SR, props.CpR)
end

println("\nHR and SR are negative for the liquid (attractive departure from ideal gas).")

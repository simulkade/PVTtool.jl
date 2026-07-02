# Example 2 — P-x-y phase envelope for methane / n-decane at fixed temperature.
#
# For each overall composition we compute the bubble pressure (with the incipient
# vapor y) and the dew pressure (with the incipient liquid x). Plotting P against
# the liquid and vapor mole fractions traces the classic P-x-y diagram.
#
# Run with:  julia --project=. examples/02_phase_envelope.jl

using PVTtool
using Printf

comps = component(["CH4", "C10H22"])
eos, rule = PR(), VanDerWaals()
T = 300.0

println("Methane/n-decane P-x-y envelope at $(T) K\n")
@printf("%6s | %12s %8s | %12s %8s\n", "z_CH4", "P_bub[bar]", "y_CH4", "P_dew[bar]", "x_CH4")
println("-"^56)
for z1 in 0.05:0.1:0.95
    mix = Mixture(comps; z = [z1, 1 - z1])
    bp = bubble_pressure(eos, rule, mix; T)
    dp = dew_pressure(eos, rule, mix; T)
    @printf("%6.2f | %12.3f %8.4f | %12.3f %8.4f\n",
            z1, bp.P / 1e5, bp.y[1], dp.P / 1e5, dp.x[1])
end

println("\nThe bubble line (P_bub vs z) and dew line (P_dew vs x) enclose the")
println("two-phase region; they meet near the pure-component saturation points.")

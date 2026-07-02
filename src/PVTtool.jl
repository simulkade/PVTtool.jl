"""
    PVTtool

Phase-equilibrium and PVT thermodynamics for multicomponent mixtures with cubic
equations of state (`PR`, `PR78`, `SRK`), van der Waals and excess-Gibbs mixing
rules (`VanDerWaals`, `HuronVidal`, `MHV1`, `MHV2`), and activity models (`NRTL`,
`Wilson`, `UNIQUAC`).

Typical workflow:

```julia
using PVTtool
mix  = Mixture(component(["Methanol", "Water"]); z = [0.5, 0.5])
y, x, β = vle_flash(PR(), VanDerWaals(), mix; T = 350.0, p = 101_325.0)
```

Key entry points: [`component`](@ref), [`Mixture`](@ref), [`vle_flash`](@ref),
[`lle_flash`](@ref), [`bubble_pressure`](@ref), [`dew_temperature`](@ref),
[`stability_test`](@ref), [`residual_properties`](@ref),
[`fugacity_coefficients`](@ref), [`compressibility`](@ref).
"""
module PVTtool

using JSON3
using LinearAlgebra
using ForwardDiff
using Roots
using Printf

"Universal gas constant [J/(mol·K)]."
const R = 8.314

include("correlations.jl")
include("component.jl")
include("database.jl")
include("mixture.jl")
include("eos.jl")
include("mixing.jl")
include("activity.jl")
include("mixing_gE.jl")
include("fugacity.jl")
include("rachford_rice.jl")
include("flash.jl")
include("properties.jl")
include("saturation.jl")
include("stability.jl")

export Component, Mixture
export component, ncomp
export vapor_pressure, dh_vap, cp_liquid, cp_ideal
export EquationOfState, PR, PR78, SRK
export MixingRule, VanDerWaals, HuronVidal, MHV1, MHV2
export ActivityModel, NRTL, Wilson, UNIQUAC, excess_gibbs
export Liquid, Vapor
export compressibility, fugacity_coefficients, z_roots
export vle_flash, lle_flash, solve_rachford_rice, wilson_k
export residual_properties
export bubble_pressure, dew_pressure, bubble_temperature, dew_temperature
export stability_test

end # module

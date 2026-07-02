# PVTtool.jl

A small, readable Julia library for **PVT / phase-equilibrium thermodynamics** of
multicomponent mixtures with cubic equations of state:

- Equations of state: **Peng-Robinson** (`PR`, `PR78`) and **Soave-Redlich-Kwong** (`SRK`)
- Mixing rules: **van der Waals**, **Huron-Vidal**, **MHV1**, **MHV2**
- Activity models: **NRTL**, **Wilson**, **UNIQUAC**
- Calculations: **VLE flash**, **LLE flash**, **bubble/dew** points, **phase stability**,
  fugacity coefficients, and **residual properties** (H, S, G, V, Cp, Cv)
- A bundled database of **231 pure components**

It is written for researchers: the code reads like the equations, choices are made through
Julia's multiple dispatch rather than option flags, and it is easy to extend.

## Install

```julia
import Pkg
Pkg.develop(path = "path/to/PVTtool")   # or Pkg.add once registered
```

## Quick start

```julia
using PVTtool

# Load components from the built-in database (by formula or name)
comps = component(["Methanol", "Water"])
mix   = Mixture(comps; z = [0.5, 0.5])          # composition only; T, p are call args

eos  = PR()                                     # or SRK(), PR78()
rule = VanDerWaals()                            # or HuronVidal(NRTL(...)), MHV1(...), ...

# Isothermal VLE flash at 350 K, 1 atm
y, x, β = vle_flash(eos, rule, mix; T = 350.0, p = 101325.0)
@show β x y

# Saturation points
bubble_pressure(eos, rule, mix; T = 350.0).P    # Pa
dew_temperature(eos, rule, mix; p = 101325.0).T # K

# Is the single-phase feed stable here?
stability_test(eos, rule, mix; T = 350.0, p = 101325.0).overall   # :stable | :unstable

# Residual (departure) properties of the liquid
residual_properties(eos, rule, mix, 350.0, 101325.0, x, Liquid())
```

## Design in one paragraph

The equation of state (`PR`, `SRK`, …), the mixing rule (`VanDerWaals`, `HuronVidal`, …),
and the phase (`Liquid()`, `Vapor()`) are **types**, and behaviour is selected by dispatch —
so adding a new EOS or mixing rule is just a new `struct` plus a couple of methods, with no
edits to existing code. A `Mixture` holds only the *system* (components, composition,
interaction parameters `kij`); temperature and pressure are passed to each function, keeping
the calculations pure. Residual-property temperature derivatives are obtained with
`ForwardDiff`, so every EOS gets exact H/S/G/Cp/Cv for free.

## Activity-based mixing rules

Activity models own their own parameters and pair with a Gᴱ mixing rule:

```julia
nrtl = NRTL(; cons = [0.0 1500.0; -800.0 0.0], alpha = [0.0 0.3; 0.3 0.0])
rule = HuronVidal(nrtl)                          # or MHV1(nrtl), MHV2(nrtl)
y, x, β = vle_flash(PR(), rule, mix; T = 350.0, p = 101325.0)
```

## Notes on accuracy

This is a from-scratch Julia rewrite of the original MATLAB PVTtool. Two numerical
imprecisions in the original were corrected: the Peng-Robinson `m`-factor constant
(`0.37646` → the canonical `0.37464`) and rounded `√2` constants in the fugacity expression
(`2.414`, `0.414`, `2.828` → exact). With those corrected, results match the reference
implementation to machine precision.

## Tests

```julia
import Pkg; Pkg.test("PVTtool")
```

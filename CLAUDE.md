# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

PVTtool.jl is a Julia library for PVT / phase-equilibrium thermodynamics of multicomponent
mixtures with cubic equations of state. It is a from-scratch Julia rewrite of an original
MATLAB PVTtool, deliberately structured around Julia's multiple dispatch rather than the
option-flag / integer-selector style of the MATLAB original. It targets researchers, so the
code is meant to read like the underlying equations.

## Commands

Run from the package root, with the project activated (`julia --project`).

```julia
# Full test suite
import Pkg; Pkg.test("PVTtool")

# Run a single test file interactively (loads the package once, then the file)
using PVTtool, Test, ForwardDiff
include("test/test_flash.jl")      # or test_eos.jl, test_saturation.jl, etc.

# Run an example
julia --project examples/01_vle_flash.jl
```

`test/runtests.jl` is just an ordered `include` of the per-topic `test_*.jl` files inside one
`@testset`. There is no lint step or build step — it is a pure-Julia package.

## Core architectural conventions

These are the load-bearing design decisions. Follow them; they are what keep the code
extensible without edits to existing files.

1. **Behavior is selected by type + dispatch, never by flags.** The EOS (`PR`, `PR78`,
   `SRK`), the mixing rule (`VanDerWaals`, `HuronVidal`, `MHV1`, `MHV2`), the activity model
   (`NRTL`, `Wilson`, `UNIQUAC`), and the phase (`Liquid()`, `Vapor()`) are all **types**.
   Calculations dispatch on them. Adding a new EOS = a new empty `struct <: EquationOfState`
   plus the five methods `delta1`, `delta2`, `omega_a`, `omega_b`, `m_factor` (see
   `src/eos.jl`). Adding a mixing rule = a `struct <: MixingRule` plus `mixing_a_b` and a
   `fugacity_coefficients` method. No existing code changes.

2. **State (T, p) is never stored — only the system is.** A `Mixture` holds components,
   composition `z`, and EOS binary interaction parameters `kij`. Temperature and pressure are
   passed as arguments to every calculation function, keeping them pure. Do not add T/p fields
   to `Mixture`; this purity is a deliberate departure from the MATLAB original's hidden
   mutation.

3. **Everything on the T-path must accept `ForwardDiff.Dual`s.** Residual/departure
   properties (H, S, G, V, Cp, Cv in `src/properties.jl`) get their temperature derivatives by
   automatically differentiating the EOS through `ForwardDiff`. So `mixing_a_b`, `a_pure`, the
   correlations, and anything they call must be written generically in `T` (e.g. use
   `zero(eltype(...))` for accumulators, not `0.0`). Breaking this silently breaks every
   thermodynamic property, not just the derivative.

4. **Activity models own their parameters and pair with a Gᴱ mixing rule.** An excess-Gibbs
   mixing rule carries its `ActivityModel` as a field (`HuronVidal(NRTL(...))`), which keeps
   the two consistent by construction — unlike MATLAB where a rule number and a model handle
   were separate and had to agree manually.

## Source layout (load order matters — see `src/PVTtool.jl`)

- `correlations.jl` — callable structs (`Antoine`, `WatsonHvap`, `Cp*`) wrapping coefficients;
  the struct *type* encodes which equation form (replacing MATLAB `_equation_num` selectors).
- `component.jl` / `database.jl` — `Component` struct and the loader for the bundled
  `data/puredata.json` (231 components, column-oriented JSON, lazily loaded and cached in a
  `Ref`). Build components via `component("Methanol")` / `component(["Methanol","Water"])`,
  not by hand.
- `mixture.jl` — the `Mixture` system type.
- `eos.jl` — the generic two-parameter cubic and Cardano root solver.
- `mixing.jl`, `activity.jl`, `mixing_gE.jl` — mixing rules and activity models.
- `fugacity.jl` — `fugacity_coefficients`, dispatched per mixing rule.
- `rachford_rice.jl`, `flash.jl` — VLE/LLE flash and Rachford-Rice solver.
- `properties.jl`, `saturation.jl`, `stability.jl` — residual properties, bubble/dew points,
  tangent-plane stability test.

## Numerical fidelity notes

Two constants in the MATLAB original were numerical typos and were corrected here: the
Peng-Robinson `m`-factor lead constant (`0.37646` → canonical `0.37464`) and rounded `√2`
constants in the fugacity expression (now exact `sqrt(2)`). With those fixed, results match
the reference to machine precision — keep them exact. `const R = 8.314` is the gas constant
used throughout.

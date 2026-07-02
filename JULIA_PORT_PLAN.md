# PVTtool.jl — Julia Rewrite & Redesign Plan

Branch: `pvttool-jl-claude-opus-48` (forked from `master`, the authoritative MATLAB source + `PureData/puredata.mat`).

## 1. Context & Goal

PVTtool is a mature MATLAB/Octave library for PVT thermodynamics: cubic equations of state
(PR, SRK, PR78), VLE/LLE flash, saturation points, phase stability, activity models
(NRTL, Wilson, UNIQUAC), and residual properties for multicomponent mixtures.

We are rewriting it in **idiomatic Julia** — not transliterating MATLAB. The audience is
**researchers, not software engineers**: the code should read like the equations in a
thermodynamics textbook, stay flat and direct, and be trivially extendable by adding a new
`struct` + a couple of methods. We deliberately avoid enterprise-style abstraction
(factories, deep class hierarchies, config objects, dependency injection).

At the same time we fix the genuinely bad design decisions in the MATLAB code (see §3) so the
result is *more* efficient and *more* extendable than the original — just not through
ceremony.

**This document is the plan.** Implementation follows the milestones in §12.

## 2. Design Philosophy (the "Julia flavor")

1. **Multiple dispatch replaces integer flags and function handles.** The single biggest
   change. MATLAB encodes choices as magic numbers (`mixingrule = 3`, `phase = 1`) and
   `@FunctionHandle` fields inside config objects, then branches on them with long
   `if/elseif` chains. In Julia the *choice is a type*, and the branch is *the method table*.
   Adding an EOS or mixing rule becomes "define a struct and a method", with zero edits to
   existing code.

2. **Small immutable structs with SI-unit fields.** Value semantics like MATLAB's value
   classes, but plain `struct`s. No getters/setters.

3. **Functions take what they use.** State (`T`, `p`, `z`) is passed explicitly, not hidden
   in a mutable object that gets copied and re-mutated (the MATLAB code does
   `thermo.phase = 2; mixture1.mole_fraction = y; ...` all over the flash routines).

4. **Automatic differentiation instead of hand-coded derivatives.** Residual entropy/enthalpy/
   Cp/Cv need `da/dT` and `d²a/dT²`. MATLAB spells these out by hand (error-prone, and must be
   re-derived for every new EOS). We use `ForwardDiff.jl` on `a(T)`, so *every* EOS gets exact
   residual properties for free.

5. **Lean, textbook algorithms.** Analytic cubic root solver (Cardano) instead of a companion-
   matrix eigensolve; the general vectorized NRTL formula instead of an `N==2` special case;
   `Roots.jl` for the 1-D Rachford-Rice / saturation solves.

6. **One clear public name per concept**, `snake_case` functions, `CamelCase` types, following
   Julia convention.

## 3. Redesign Decisions (MATLAB smell → Julia fix)

| # | MATLAB decision | Problem | Julia redesign |
|---|---|---|---|
| 1 | `ThermoModel.EOS = @PREOS`, `mixingrule = 1..5`, `phase = 1|2`, `fugacity_switch = 0|1` | Stringly/numerically-typed config; giant `if/elseif` in every EOS; not extendable without editing core files | `EquationOfState`, `MixingRule`, `Phase` are **types**. Dispatch selects behavior. `fugacity_switch` deleted — call the function you want. |
| 2 | One `BIP` god-object with **14** matrices (`EOScons`, `NRTLtdeplog`, `UNIQUACR`, …), mostly zeros, always allocated | Couples unrelated models; wasteful; confusing which fields matter | Interaction parameters live **with the model that uses them**: `kij` on the EOS/`Mixture`; NRTL/Wilson/UNIQUAC each own their parameter matrices. |
| 3 | EOS returns 5-tuple `(zl, zv, fug, HR, props)`; phase chosen via `thermo.phase`; `fugacity_switch` gates work | Every caller mutates `thermo`/`mixture` copies to pick a phase; awkward, wasteful | Separate concerns: `compressibility(...)` returns the roots; `fugacity_coefficients(model, T, p, z, phase)`; `residual_properties(...)`. Each does one thing. |
| 4 | Component correlations stored as `@handle` + an `_eq_num` integer selecting which handle (`cp_ig_equation_1/2/3`) | Data-as-code; branchy loader duplicated in `fromDatabaseArray` | Each correlation is a tiny callable struct (`Antoine`, `WatsonHvap`, `CpPolynomial`, `CpHyperbolic`, …). The DB row picks the type; the `Component` just holds callables. |
| 5 | Hand-coded `dadT`, `d2adT2` in `PREOS.m` for residual props | Must be re-derived per EOS; bug-prone | `ForwardDiff.derivative(a, T)` — exact, generic, one line. |
| 6 | Z-roots via `roots([...])` (companion matrix) | Overkill for a cubic; allocates; not AD-friendly | Analytic Cardano solver returning real roots; type-stable, allocation-free, differentiable. |
| 7 | `NRTL.m` special-cases `N==2` with a separate hand-expanded formula | Duplicate code paths, one is dead weight | Single vectorized formula valid for all `N`. |
| 8 | `mixing_rule` rule 5 (Wong-Sandler) references undefined vars; rule dispatch by number | Broken/incomplete branch shipped inside a working function | Wong-Sandler simply *not defined yet*; `mixing_a_b` has no method for it → clear `MethodError`, and it's a one-struct add later. |
| 9 | Flash routines copy `mixture` and overwrite `mole_fraction`/`phase` each iteration | Hidden mutation, hard to read | Pure functions: `fugacity_coefficients(eos, mix, T, p, x, Liquid())`. |
| 10 | `Mixture` bundles components **and** `T`, `p`, composition, `bip` | State and system definition tangled; encourages mutation | `Mixture` = components + composition + `kij` (the *system*). `T`, `p` are arguments to calculations (the *state*). |
| 11 | Data shipped as `puredata.mat` (binary, MATLAB-only) | Not portable | Ship `puredata.json` (reuse the one already generated on `pvt-claudecode-sonnet`, or regenerate from `.mat`), read with `JSON3.jl`, cache. |
| 12 | `PVTinitialize` mutates the MATLAB path | Global side effect | A normal Julia package + module; `using PVTtool`. |

## 4. Package Layout

Standard Julia package (works with `] add`, `] test`, `import Pkg; Pkg.develop`):

```
PVTtool/
├── Project.toml
├── README.md
├── JULIA_PORT_PLAN.md          ← this file
├── src/
│   ├── PVTtool.jl              ← module: includes + exports
│   ├── correlations.jl         ← Antoine, WatsonHvap, Cp* callable structs
│   ├── component.jl            ← Component struct
│   ├── database.jl             ← JSON loader + component(name) lookup (cached)
│   ├── mixture.jl              ← Mixture struct (components, z, kij)
│   ├── eos.jl                  ← EquationOfState types, a_i/b_i, Cardano, compressibility
│   ├── mixing.jl               ← MixingRule types + mixing_a_b
│   ├── activity.jl             ← NRTL, Wilson, UNIQUAC (gᴱ/RT and γ)
│   ├── fugacity.jl             ← fugacity_coefficients per (eos, mixing rule)
│   ├── properties.jl           ← residual_properties via ForwardDiff
│   ├── rachford_rice.jl        ← solve_rachford_rice
│   ├── flash.jl                ← vle_flash, lle_flash (+ GDEM acceleration)
│   ├── saturation.jl           ← bubble/dew pressure & temperature
│   └── stability.jl            ← stability_test (Michelsen TPD)
├── data/
│   └── puredata.json
└── test/
    ├── runtests.jl
    ├── test_eos.jl
    ├── test_flash.jl
    ├── test_saturation.jl
    ├── test_stability.jl
    └── test_properties.jl
```

Flat `src/` — no nested sub-packages. A researcher can open any one file and read one topic.

## 5. Core Types

### Correlations (`correlations.jl`) — data-as-values, callable

```julia
"Extended Antoine vapor pressure [Pa]:  exp(c1 + c2/T + c3·ln T + c4·T^c5)"
struct Antoine
    c::NTuple{5,Float64}
end
(f::Antoine)(T) = exp(f.c[1] + f.c[2]/T + f.c[3]*log(T) + f.c[4]*T^f.c[5])

"Watson ΔHvap [J/mol], argument is reduced temperature Tr."
struct WatsonHvap
    c::NTuple{4,Float64}
end
(f::WatsonHvap)(Tr) = f.c[1]*(1 - Tr)^(f.c[2] + f.c[3]*Tr + f.c[4]*Tr^2) / 1000

# Cp forms: CpPolynomial, CpHyperbolic (DIPPR-107), CpLog, CpRiedel — same pattern.
```

Each is a zero-cost struct wrapping its coefficients; calling it evaluates the correlation.
This is the Julia replacement for MATLAB's `@handle` + `_eq_num` selector: the *type* records
which equation it is, dispatch/`(f)(T)` records how to evaluate it.

### `Component` (`component.jl`)

```julia
struct Component
    name::String
    formula::String
    Mw::Float64          # kg/mol
    Tc::Float64          # K
    Pc::Float64          # Pa
    Vc::Float64          # m³/mol
    Zc::Float64
    ω::Float64           # acentric factor
    psat::Antoine
    hvap::WatsonHvap
    cp_liq::Function     # one of the Cp* callables
    cp_ig::Function
    # formation/combustion scalars kept as-is: ΔHf, ΔGf, ΔS, ΔHcomb
end

vapor_pressure(c::Component, T) = c.psat(T)
dh_vap(c::Component, T)         = c.hvap(T / c.Tc)
```

(`cp_liq`/`cp_ig` typed as `Function` keeps `Vector{Component}` homogeneous and the code
simple; the small dynamic-dispatch cost is irrelevant next to a flash iteration. If profiling
ever demands it, make `Component` parametric — but we won't pre-optimize.)

### `Mixture` (`mixture.jl`) — the *system*, not the state

```julia
struct Mixture
    components::Vector{Component}
    z::Vector{Float64}          # overall composition, Σ = 1
    kij::Matrix{Float64}        # EOS binary interaction params (n×n, default 0)
end

Mixture(comps; z = fill(1/length(comps), length(comps)),
               kij = zeros(length(comps), length(comps))) =
    Mixture(comps, z, kij)

ncomp(m::Mixture) = length(m.components)
```

`T` and `p` are **arguments** to every calculation, never stored here.

### Equations of State (`eos.jl`) — one generic cubic, three parameterizations

All three EOS are the generic cubic `Z³ + c₂Z² + c₁Z + c₀ = 0` with two constants
(δ₁, δ₂) and an α(T) function. Encode the differences as methods:

```julia
abstract type EquationOfState end
struct PR   <: EquationOfState end   # Peng-Robinson 1976
struct PR78 <: EquationOfState end   # Peng-Robinson 1978 (ω-dependent m)
struct SRK  <: EquationOfState end   # Soave-Redlich-Kwong

# EOS-specific constants (Ωa, Ωb, δ1, δ2) and the α(T) m-correlation:
delta1(::PR)  =  1 + √2 ;  delta2(::PR)  = 1 - √2
delta1(::SRK) =  1      ;  delta2(::SRK) = 0
omega_a(::Union{PR,PR78}) = 0.457235 ; omega_b(::Union{PR,PR78}) = 0.077796
omega_a(::SRK) = 0.42748           ; omega_b(::SRK) = 0.08664

m_factor(::PR,   ω) = 0.37464 + 1.54226ω - 0.26992ω^2
m_factor(::PR78, ω) = ω ≤ 0.491 ? 0.374640 + 1.54226ω - 0.26992ω^2 :
                                  0.379642 + 1.48503ω - 0.164423ω^2 + 0.016666ω^3
m_factor(::SRK,  ω) = 0.480 + 1.574ω - 0.176ω^2
```

Pure-component attractive/repulsive parameters (vectorized over the mixture):

```julia
function a_pure(eos, comps, T)
    Tr = T ./ getfield.(comps, :Tc)
    ac = omega_a(eos) .* (R .* getfield.(comps,:Tc)).^2 ./ getfield.(comps,:Pc)
    α  = (1 .+ m_factor.(Ref(eos), getfield.(comps,:ω)) .* (1 .- sqrt.(Tr))).^2
    ac .* α
end
b_pure(eos, comps) = omega_b(eos) .* R .* getfield.(comps,:Tc) ./ getfield.(comps,:Pc)
```

Cardano solver + phase selection (replaces `roots` + `select_z_roots`):

```julia
struct Liquid end
struct Vapor  end

"Return the real roots Z > B of the cubic, sorted ascending."
function cubic_z_roots(A, B) ... end   # analytic Cardano, no allocation

compressibility(eos, mix, T, p, x, ::Liquid) = minimum(_z_roots(eos, mix, T, p, x))
compressibility(eos, mix, T, p, x, ::Vapor)  = maximum(_z_roots(eos, mix, T, p, x))
```

Adding an EOS = one `struct` + four one-line methods. No existing file changes.

### Mixing rules (`mixing.jl`) — types, not integers

```julia
abstract type MixingRule end
struct VanDerWaals <: MixingRule end
struct HuronVidal{A}  <: MixingRule; activity::A; end   # carries its activity model
struct MHV1{A}        <: MixingRule; activity::A; end
struct MHV2{A}        <: MixingRule; activity::A; end

# a, b for the mixture:
mixing_a_b(::VanDerWaals, eos, mix, T, x) = (
    a = sum(x[i]*x[j]*√(aᵢ[i]*aᵢ[j])*(1 - mix.kij[i,j]) for i in ..., j in ...),
    b = dot(x, bᵢ))
mixing_a_b(r::HuronVidal, eos, mix, T, x) = ...   # uses r.activity
# MHV1, MHV2 similarly.  Wong-Sandler: intentionally no method yet.
```

The mixing rule *owns* the activity model — this replaces the awkward pairing of
`thermo.mixingrule` (a number) with `thermo.activity_model` (a handle) that had to agree.

### Activity models (`activity.jl`)

```julia
struct NRTL    ; A::Matrix; B::Matrix; C::Matrix; D::Matrix; E::Matrix; α::Matrix; end
struct Wilson  ; A::Matrix; B::Matrix; end
struct UNIQUAC ; A::Matrix; B::Matrix; r::Vector; q::Vector; end

"Return (gᴱ/RT, γ) for composition x at temperature T."
excess_gibbs(model::NRTL, T, x) -> (gE_RT, γ)
```

Each activity model carries only its own parameters (decomposing the god-`BIP`). The NRTL
τ matrix uses the full `A + B·T + C·T² + D/T + E·ln T` temperature dependence, single
vectorized formula (no `N==2` branch).

## 6. Residual Properties via AD (`properties.jl`)

The residual enthalpy/entropy/Gibbs/volume/Cp/Cv all follow from `a(T)`, `da/dT`, `d²a/dT²`
and the departure functions. Instead of hand-coding derivatives per EOS:

```julia
function residual_properties(eos, mix, T, p, x, phase)
    a(τ) = mixing_a_b(rule, eos, mix, τ, x).a         # a as a function of T
    a0   = a(T)
    da   = ForwardDiff.derivative(a, T)
    d2a  = ForwardDiff.derivative(τ -> ForwardDiff.derivative(a, τ), T)
    b    = mixing_a_b(rule, eos, mix, T, x).b
    Z    = compressibility(eos, mix, T, p, x, phase)
    # standard cubic departure functions in terms of (Z, a0, da, d2a, b, δ1, δ2)
    return (; HR, SR, GR, VR, CpR, CvR)
end
```

Exact, generic, and it means a newly added EOS automatically gets correct residual properties
with no extra math. This is the clearest single win of the Julia rewrite.

## 7. Fugacity (`fugacity.jl`)

```julia
"φᵢ for composition x of a given phase."
fugacity_coefficients(eos, rule::VanDerWaals, mix, T, p, x, phase) -> Vector
fugacity_coefficients(eos, rule::HuronVidal,  mix, T, p, x, phase) -> Vector   # uses γ
# MHV1 / MHV2 methods analogous.
```

Dispatch on the mixing-rule type selects the correct φ expression (the four `if` branches in
`PREOS.m` become four methods). No `fugacity_switch`, no `thermo`/`mixture` copying.

## 8. Flash, Saturation, Stability

- **`rachford_rice.jl`** — `solve_rachford_rice(z, K)` via `Roots.jl` (Brent/Newton) on the
  physical interval `(1/(1-Kmax), 1/(1-Kmin))`, returning the vapor fraction. Clean and robust;
  drops the hand-rolled bounded Newton.
- **`flash.jl`** — `vle_flash(eos, rule, mix, T, p; opts)` and `lle_flash(...)`:
  successive substitution on K-values with the existing GDEM acceleration (ported as a small
  helper `gdem_accelerate(lnK_hist)`), Wilson correlation for the initial K. Returns
  `(y, x, β)`. `lle_flash` uses `Liquid()` for both phases and an LLE K-initialization —
  fixes the MATLAB bug where `lleflash.m` was a copy of `vleflash.m`.
- **`saturation.jl`** — `bubble_pressure`, `bubble_temperature`, `dew_pressure`,
  `dew_temperature`; inner K-loop with an outer 1-D solve (`Roots.jl`) on the unknown P or T.
- **`stability.jl`** — `stability_test(eos, rule, mix, T, p; opts)` implementing Michelsen's
  TPD/tangent-plane test (vapor-like and liquid-like trial phases), returning a small
  `NamedTuple` `(; stable::Bool, message, ...)`. This supersedes the integer `stability_flag`
  vector with a self-explaining result.

## 9. Public API & Example

`src/PVTtool.jl` exports the types and verbs:

```julia
using PVTtool

comps  = component(["Methanol", "Water"])          # DB lookup, cached
mix    = Mixture(comps; z = [0.5, 0.5])
eos    = PR()
rule   = VanDerWaals()

y, x, β = vle_flash(eos, rule, mix; T = 350.0, p = 101_325.0)
props   = residual_properties(eos, rule, mix, 350.0, 101_325.0, x, Liquid())
res     = stability_test(eos, rule, mix; T = 350.0, p = 101_325.0)
```

Compare with the MATLAB `methanol_water_vle.m`; results must match within tolerance (§11).
Keyword `T`/`p` on the top-level verbs read naturally for researchers while internals pass
them positionally.

## 10. Dependencies (`Project.toml`)

Deliberately minimal:

- `JSON3`      — read `puredata.json`.
- `ForwardDiff`— residual-property derivatives.
- `Roots`      — 1-D solves (Rachford-Rice, saturation).
- `LinearAlgebra`, `Printf` — stdlib.

No plotting, no DataFrames, no heavyweight framework. `StaticArrays` is noted as an *optional*
future optimization for small mixtures, not adopted now (avoid premature engineering).

## 11. Testing (`test/`)

Julia `Test` stdlib. Reference values come from the MATLAB `Tests/` suite and the already-
ported Python `tests/` (both encode the same expected numbers), so we have a triangulated
oracle.

| File | Asserts |
|---|---|
| `test_eos.jl` | Z-factors & φ for pure CH₄ and a binary at known T, p; Cardano vs. `roots` agreement |
| `test_properties.jl` | AD residual HR/SR/GR/VR/Cp/Cv vs. MATLAB `test_residual_props.m` values |
| `test_flash.jl` | methanol/water VLE `(y, x, β)` + mass balance; an LLE case |
| `test_saturation.jl` | bubble/dew P and T with convergence |
| `test_stability.jl` | known stable & unstable systems |

Tolerances: `atol=1e-5` for mole fractions, looser absolute tolerances for P/enthalpy, matching
the Python port's choices. Run with `julia --project -e 'using Pkg; Pkg.test()'`.

## 12. Implementation Milestones

1. **Scaffold**: `Project.toml`, `src/PVTtool.jl` module skeleton, `data/puredata.json`
   (copy from `pvt-claudecode-sonnet`, or regenerate from `PureData/puredata.mat`).
2. **Data layer**: `correlations.jl`, `component.jl`, `database.jl` + `component()` lookup;
   test DB round-trips a few components.
3. **EOS core**: `eos.jl` (types, `a_pure`/`b_pure`, Cardano, `compressibility`);
   `mixing.jl` (VanDerWaals first). Test pure-component Z.
4. **Fugacity + VDW**: `fugacity.jl` for VanDerWaals; validate φ against MATLAB.
5. **Flash**: `rachford_rice.jl`, `flash.jl` (VLE + GDEM); validate methanol/water.
6. **Activity + advanced mixing**: `activity.jl` (NRTL, Wilson, UNIQUAC), then HuronVidal/
   MHV1/MHV2 methods in `mixing.jl` and `fugacity.jl`.
7. **Properties**: `properties.jl` via ForwardDiff; validate residual props.
8. **Saturation + stability + LLE**: `saturation.jl`, `stability.jl`, `lle_flash`.
9. **Polish**: exports, docstrings on every public function, `README.md` quick-start, full
   `Pkg.test()` green.

## 13. Naming Map (MATLAB → Julia)

| MATLAB | Julia |
|---|---|
| `@PREOS` / `@SRKEOS` / `@PR78EOS` | `PR()` / `SRK()` / `PR78()` |
| `thermo.mixingrule = 1..4` | `VanDerWaals()` / `HuronVidal(m)` / `MHV1(m)` / `MHV2(m)` |
| `thermo.phase = 1 / 2` | `Liquid()` / `Vapor()` |
| `thermo.activity_model = @NRTL` | `NRTL(...)`, `Wilson(...)`, `UNIQUAC(...)` |
| `addComponents({...})` | `component([...])` |
| `addMixture(c, T, p)` + `.mole_fraction` | `Mixture(c; z=...)` (T, p are call args) |
| `BIP(n)` (god-object) | `mix.kij` + per-activity-model parameter matrices |
| `PREOS(mixture, thermo)` 5-tuple | `compressibility`, `fugacity_coefficients`, `residual_properties` |
| `vleflash` / `lleflash` | `vle_flash` / `lle_flash` |
| `bubblePressure` / `dewTemperature` … | `bubble_pressure` / `dew_temperature` … |
| `stabilityTest` | `stability_test` |
| `select_z_roots` / `roots` | `cubic_z_roots` (Cardano) |
| hand-coded `dadT`, `d2adT2` | `ForwardDiff.derivative` |

## 14. Out of Scope (for now)

- Wong-Sandler mixing rule (was broken in MATLAB) — trivial to add later as one `MixingRule`
  struct + method.
- Transport properties (`puregasviscosity`, `pureliquidviscosity`) and the black-oil example —
  port after the equilibrium core is validated.
- `Margules2` activity model — low priority; add if a test needs it.

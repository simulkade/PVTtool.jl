# Pure-component thermodynamic data.

"""
    Component

Pure-component thermodynamic properties. All fields are in SI units.
Build one from the bundled database with [`component`](@ref) rather than by hand.

Fields: `name`, `formula`, `Mw` [kg/mol], `Tc` [K], `Pc` [Pa], `Vc` [m³/mol],
`Zc`, `ω` (acentric factor), the vapor-pressure and enthalpy-of-vaporisation
correlations, liquid and ideal-gas heat-capacity correlations, and the ideal-gas
formation/combustion scalars `ΔHf`, `ΔGf`, `ΔS`, `ΔHcomb`.
"""
struct Component
    name::String
    formula::String
    Mw::Float64      # kg/mol
    Tc::Float64      # K
    Pc::Float64      # Pa
    Vc::Float64      # m³/mol
    Zc::Float64
    ω::Float64       # acentric factor
    psat::Antoine
    hvap::WatsonHvap
    cp_liq::Union{CpPolynomial,CpRiedel}
    cp_ig::Union{CpHyperbolic,CpIdealPolynomial,CpLog}
    ΔHf::Float64     # ideal-gas enthalpy of formation [J/mol]
    ΔGf::Float64     # ideal-gas Gibbs energy of formation [J/mol]
    ΔS::Float64      # ideal-gas entropy [J/(mol·K)]
    ΔHcomb::Float64  # enthalpy of combustion [J/mol]
end

Base.show(io::IO, c::Component) = print(io, "Component($(c.formula), Tc=$(c.Tc) K)")

"Saturated vapor pressure [Pa] at temperature `T` [K]."
vapor_pressure(c::Component, T) = c.psat(T)

"Enthalpy of vaporisation [J/mol] at temperature `T` [K]."
dh_vap(c::Component, T) = c.hvap(T / c.Tc)

"Liquid heat capacity [J/(mol·K)] at temperature `T` [K]."
cp_liquid(c::Component, T) = c.cp_liq(T / c.Tc)

"Ideal-gas heat capacity [J/(mol·K)] at temperature `T` [K]."
cp_ideal(c::Component, T) = c.cp_ig(T)

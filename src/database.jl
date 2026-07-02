# Bundled pure-component database (231 components, column-oriented JSON).

const _DB_PATH = joinpath(@__DIR__, "..", "data", "puredata.json")

# Loaded and cached on first use.
const _DB = Ref{Any}(nothing)

function _database()
    if _DB[] === nothing
        _DB[] = JSON3.read(read(_DB_PATH, String); allow_inf=true)
    end
    _DB[]
end

_tuple5(v) = (Float64(v[1]), Float64(v[2]), Float64(v[3]), Float64(v[4]), Float64(v[5]))
_tuple4(v) = (Float64(v[1]), Float64(v[2]), Float64(v[3]), Float64(v[4]))

function _component_at(db, i)
    Component(
        String(db.component_name[i]),
        String(db.component_formula[i]),
        Float64(db.MW[i]),
        Float64(db.Tc[i]),
        Float64(db.Pc[i]),
        Float64(db.Vc[i]),
        Float64(db.Zc[i]),
        Float64(db.acentric_factor[i]),
        Antoine(_tuple5(db.vapor_pressure_coefs[i])),
        WatsonHvap(_tuple4(db.dh_vaporization_coefs[i])),
        liquid_cp(db.liquid_heat_capacity_equation_num[i], _tuple5(db.liquid_heat_capacity_coef[i])),
        ideal_cp(db.ideal_gas_heat_capacity_equation_num[i], _tuple5(db.ideal_gas_heat_capacity_coefs[i])),
        Float64(db.dh_formation_ig[i]),
        Float64(db.dg_formation_ig[i]),
        Float64(db.ds_ideal_gas[i]),
        Float64(db.dh_combustion[i]),
    )
end

"""
    component(name) -> Component
    component(names::AbstractVector) -> Vector{Component}

Look up one or more pure components in the bundled database. `name` matches the
chemical formula first (e.g. `"CH4"`), then the full name (e.g. `"Methane"`),
case-insensitively. Throws if a name is not found.
"""
function component(name::AbstractString)
    db = _database()
    key = lowercase(name)
    i = findfirst(f -> lowercase(String(f)) == key, db.component_formula)
    i === nothing && (i = findfirst(n -> lowercase(String(n)) == key, db.component_name))
    i === nothing && error("Component \"$name\" not found in database.")
    _component_at(db, i)
end

component(names::AbstractVector) = [component(n) for n in names]

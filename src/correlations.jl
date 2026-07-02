# Temperature-dependent pure-component property correlations.
#
# Each correlation is a small callable struct that wraps its coefficients.
# The struct *type* records which equation form it is (replacing the MATLAB
# `_equation_num` selector), and calling it evaluates the correlation. All of
# them are written to work with plain Floats and with ForwardDiff Duals.

"Extended Antoine vapor pressure [Pa]:  exp(c1 + c2/T + c3·ln T + c4·T^c5),  T in K."
struct Antoine
    c::NTuple{5,Float64}
end
(f::Antoine)(T) = exp(f.c[1] + f.c[2] / T + f.c[3] * log(T) + f.c[4] * T^f.c[5])

"Watson enthalpy of vaporisation [J/mol]; argument is reduced temperature Tr = T/Tc."
struct WatsonHvap
    c::NTuple{4,Float64}
end
(f::WatsonHvap)(Tr) = f.c[1] * (1 - Tr)^(f.c[2] + f.c[3] * Tr + f.c[4] * Tr^2) / 1000

# --- Heat capacities. Liquid Cp is a function of Tr, ideal-gas Cp of T [K]. ---

"Polynomial liquid Cp [J/(mol·K)] in Tr:  Σ cₖ·Tr^(k-1), /1000."
struct CpPolynomial
    c::NTuple{5,Float64}
end
(f::CpPolynomial)(Tr) =
    (f.c[1] + f.c[2] * Tr + f.c[3] * Tr^2 + f.c[4] * Tr^3 + f.c[5] * Tr^4) / 1000

"Riedel-type liquid Cp [J/(mol·K)], argument Tr."
struct CpRiedel
    c::NTuple{5,Float64}
end
function (f::CpRiedel)(Tr)
    c = f.c
    dt = 1 - Tr
    (c[1]^2 / dt + c[2] - 2c[1] * c[3] * dt - c[1] * c[4] * dt^2 -
     c[3]^(2 / 3) * dt^3 - c[3] * c[4] / 2 * dt^4 - c[4]^(2 / 5) * dt^5) / 1000
end

"DIPPR-107 ideal-gas Cp [J/(mol·K)] in T [K]."
struct CpHyperbolic
    c::NTuple{5,Float64}
end
function (f::CpHyperbolic)(T)
    c = f.c
    t1 = c[3] / T
    t2 = c[5] / T
    (c[1] + c[2] * (t1 / sinh(t1))^2 + c[4] * (t2 / cosh(t2))^2) / 1000
end

"Polynomial ideal-gas Cp [J/(mol·K)] in T [K]:  Σ cₖ·T^(k-1), /1000."
struct CpIdealPolynomial
    c::NTuple{5,Float64}
end
(f::CpIdealPolynomial)(T) =
    (f.c[1] + f.c[2] * T + f.c[3] * T^2 + f.c[4] * T^3 + f.c[5] * T^4) / 1000

"Logarithmic ideal-gas Cp [J/(mol·K)]:  (c1 + c2·ln T + c3/T + c4·T)/1000."
struct CpLog
    c::NTuple{5,Float64}
end
(f::CpLog)(T) = (f.c[1] + f.c[2] * log(T) + f.c[3] / T + f.c[4] * T) / 1000

# Map the database equation number to the correct Cp struct.
liquid_cp(eqnum, coefs) = eqnum == 1 ? CpPolynomial(coefs) : CpRiedel(coefs)
ideal_cp(eqnum, coefs) =
    eqnum == 1 ? CpHyperbolic(coefs) :
    eqnum == 2 ? CpIdealPolynomial(coefs) : CpLog(coefs)

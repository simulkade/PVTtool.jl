# A mixture: the *system* definition (which components, in what proportion, with
# what EOS interaction parameters). Temperature and pressure are NOT stored here
# — they are the thermodynamic *state* and are passed as arguments to every
# calculation. This keeps the calculation functions pure and free of the hidden
# mutation that pervades the original MATLAB code.

"""
    Mixture(components; z, kij)

A multicomponent mixture.

- `components` : `Vector{Component}`
- `z`   : overall mole fractions (defaults to equimolar; need not sum to 1, it is
          normalised on construction)
- `kij` : `n×n` matrix of EOS binary interaction parameters (defaults to zeros)
"""
struct Mixture
    components::Vector{Component}
    z::Vector{Float64}
    kij::Matrix{Float64}
end

function Mixture(components::AbstractVector{Component};
                 z::AbstractVector = fill(1 / length(components), length(components)),
                 kij::AbstractMatrix = zeros(length(components), length(components)))
    n = length(components)
    length(z) == n || throw(DimensionMismatch("z has length $(length(z)), expected $n"))
    size(kij) == (n, n) || throw(DimensionMismatch("kij must be $n×$n"))
    Mixture(collect(components), collect(float.(z)) ./ sum(z), Matrix{Float64}(kij))
end

"Number of components in the mixture."
ncomp(m::Mixture) = length(m.components)

Base.show(io::IO, m::Mixture) =
    print(io, "Mixture(", join((c.formula for c in m.components), "+"), ")")

using PVTtool
using Test
using ForwardDiff

@testset "PVTtool.jl" begin
    include("test_database.jl")
    include("test_eos.jl")
    include("test_flash.jl")
    include("test_properties.jl")
    include("test_saturation.jl")
    include("test_stability.jl")
    include("test_activity.jl")
    include("test_lle.jl")
end

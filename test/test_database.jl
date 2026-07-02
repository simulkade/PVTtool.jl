@testset "database & correlations" begin
    ch4 = component("CH4")
    @test ch4.name == "Methane"
    @test ch4.formula == "CH4"
    @test ch4.Tc ≈ 190.564
    @test ch4.Pc ≈ 4.59e6
    @test ch4.ω ≈ 0.011

    # Lookup by full name, case-insensitive, and by formula agree.
    @test component("methane").Tc == ch4.Tc
    @test component("Methane").Tc == ch4.Tc

    @test_throws ErrorException component("Unobtainium")

    # Correlation values (parity with the reference Python port).
    @test vapor_pressure(ch4, 150.0) ≈ 1.038842234524028e6 rtol = 1e-10
    @test cp_ideal(ch4, 300.0) ≈ 35.750252223066965 rtol = 1e-10
    @test cp_liquid(component("Water"), 350.0) ≈ 275.2419988224682 rtol = 1e-10

    # Correlations must be differentiable (needed later for residual props).
    d = ForwardDiff.derivative(T -> vapor_pressure(ch4, T), 150.0)
    @test d > 0            # vapor pressure increases with T

    # Mixture construction: composition normalised, kij sized and zeroed.
    mix = Mixture(component(["Methanol", "Water"]); z = [2.0, 2.0])
    @test ncomp(mix) == 2
    @test sum(mix.z) ≈ 1.0
    @test mix.z == [0.5, 0.5]
    @test size(mix.kij) == (2, 2)
    @test all(iszero, mix.kij)
    @test_throws DimensionMismatch Mixture(component(["CH4"]); z = [0.5, 0.5])
end

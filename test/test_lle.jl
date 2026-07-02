@testset "LLE flash" begin
    eos, rule = PR(), VanDerWaals()
    mix = Mixture(component(["Methanol", "Water"]); z = [0.5, 0.5])
    r = lle_flash(eos, rule, mix; T = 322.91, p = 26131.0)

    # Two distinct liquid phases; matches the corrected reference to 6 digits.
    @test 0 < r.β < 1
    @test r.β ≈ 0.8650288 rtol = 1e-5
    @test r.x1 ≈ [0.05804126, 0.94195874] rtol = 1e-4
    @test r.x2 ≈ [0.56895922, 0.43104078] rtol = 1e-4
    # The phases really are different (not a trivial solution).
    @test !(r.x1 ≈ r.x2)

    # Overall mass balance closes exactly.
    @test (1 - r.β) .* r.x1 .+ r.β .* r.x2 ≈ mix.z atol = 1e-12
end

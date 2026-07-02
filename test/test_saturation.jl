@testset "saturation points" begin
    eos, rule = PR(), VanDerWaals()
    mix = Mixture(component(["Methanol", "Water"]); z = [0.5, 0.5])

    bp = bubble_pressure(eos, rule, mix; T = 350.0)
    dp = dew_pressure(eos, rule, mix; T = 350.0)
    @test bp.converged && dp.converged
    @test bp.P ≈ 142104.351456 rtol = 1e-6
    @test bp.y ≈ [0.7468868, 0.2531132] rtol = 1e-5
    @test dp.P ≈ 76336.996850 rtol = 1e-6
    @test dp.x ≈ [0.01658719, 0.98341281] rtol = 1e-5
    # Bubble pressure exceeds dew pressure at the same T.
    @test bp.P > dp.P

    bt = bubble_temperature(eos, rule, mix; p = 101325.0)
    dt = dew_temperature(eos, rule, mix; p = 101325.0)
    @test bt.converged && dt.converged
    @test bt.T ≈ 341.131007 rtol = 1e-6
    @test dt.T ≈ 356.829660 rtol = 1e-6
    # Bubble temperature is below dew temperature at the same P.
    @test bt.T < dt.T

    # Consistency: at 350 K, 1 atm lies between dew and bubble P ⇒ two-phase,
    # which the flash confirms.
    _, _, β = vle_flash(eos, rule, mix; T = 350.0, p = 101325.0)
    @test 0 < β < 1
    @test dp.P < 101325.0 < bp.P
end

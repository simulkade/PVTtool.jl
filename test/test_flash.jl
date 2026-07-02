@testset "Rachford-Rice" begin
    # Two components, K straddling 1, equimolar → analytic V.
    # f(V) = 0.5(2-1)/(1+V) + 0.5(0.5-1)/(1-0.5V) = 0  ⇒  V = 1.0? check numerically.
    z, K = [0.5, 0.5], [2.0, 0.5]
    V = solve_rachford_rice(z, K)
    f(V) = sum(z .* (K .- 1) ./ (1 .+ V .* (K .- 1)))
    @test abs(f(V)) < 1e-10

    # All K > 1  ⇒ superheated vapor (V = 1).
    @test solve_rachford_rice([0.4, 0.6], [2.0, 3.0]) == 1.0
    # All K < 1  ⇒ subcooled liquid (V = 0).
    @test solve_rachford_rice([0.4, 0.6], [0.2, 0.5]) == 0.0
end

@testset "VLE flash" begin
    eos, rule = PR(), VanDerWaals()
    mix = Mixture(component(["Methanol", "Water"]); z = [0.5, 0.5])
    T, p = 350.0, 101325.0
    y, x, β = vle_flash(eos, rule, mix; T, p)

    # Regression vs the reference port (with its two imprecisions corrected).
    @test β ≈ 0.786198 rtol = 1e-4
    @test y ≈ [0.626928539425, 0.373071460575] rtol = 1e-5
    @test x ≈ [0.033253, 0.966747] rtol = 1e-3

    # Physics: overall mass balance and isofugacity must hold.
    @test (1 - β) .* x .+ β .* y ≈ mix.z atol = 1e-10
    φL = fugacity_coefficients(eos, rule, mix, T, p, x, Liquid())
    φV = fugacity_coefficients(eos, rule, mix, T, p, y, Vapor())
    @test x .* φL ≈ y .* φV atol = 1e-6

    # High pressure collapses to single liquid phase.
    yh, xh, βh = vle_flash(eos, rule, mix; T = 350.0, p = 5e7)
    @test βh == 0.0
    @test xh == mix.z
end

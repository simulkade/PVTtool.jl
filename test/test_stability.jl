@testset "phase stability" begin
    eos, rule = PR(), VanDerWaals()
    mix = Mixture(component(["Methanol", "Water"]); z = [0.5, 0.5])

    # At 1 atm, 350 K the mixture is two-phase → unstable (both trials split, S>1).
    s = stability_test(eos, rule, mix; T = 350.0, p = 101325.0)
    @test !s.stable
    @test s.overall == :unstable
    @test s.vapor == :split && s.liquid == :split
    @test s.SV ≈ 1.3933012368 rtol = 1e-8
    @test s.SL ≈ 1.3237323805 rtol = 1e-8

    # Compressed to 500 bar it is a stable single liquid (both trials collapse).
    s2 = stability_test(eos, rule, mix; T = 350.0, p = 5e7)
    @test s2.stable
    @test s2.overall == :stable
    @test s2.vapor == :trivial && s2.liquid == :trivial

    # Stability and flash agree: unstable ⇔ 0 < β < 1.
    _, _, β = vle_flash(eos, rule, mix; T = 350.0, p = 101325.0)
    @test (0 < β < 1) == !s.stable
end

@testset "stability agrees with flash across the bubble point" begin
    eos, rule = PR(), VanDerWaals()
    mix = Mixture(component(["CH4", "C10H22"]); z = [0.6, 0.4])
    T = 300.0
    # Bubble pressure ≈ 165 bar. Below it the feed splits; above it the vapor
    # trial converges but with S < 1, so the feed is (correctly) stable — this is
    # where the naive "any non-trivial ⇒ unstable" rule went wrong.
    for (P, want) in ((100e5, false), (150e5, false), (200e5, true), (225e5, true))
        s = stability_test(eos, rule, mix; T, p = P)
        _, _, β = vle_flash(eos, rule, mix; T, p = P)
        @test s.stable == want
        @test s.stable == (β == 0)          # stability and flash agree
    end
end

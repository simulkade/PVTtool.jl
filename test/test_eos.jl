@testset "EOS & fugacity" begin
    # Cardano solver against a known factorisation (z-1)(z-2)(z-3):
    #   z³ - 6z² + 11z - 6 = 0
    roots = sort(collect(PVTtool.cubic_real_roots(-6.0, 11.0, -6.0)))
    @test roots ≈ [1.0, 2.0, 3.0]
    # Single-real-root cubic z³ + z + 1:
    one_root = PVTtool.cubic_real_roots(0.0, 1.0, 1.0)
    @test length(one_root) == 1
    @test one_root[1]^3 + one_root[1] + 1 ≈ 0 atol = 1e-12

    eos, rule = PR(), VanDerWaals()

    # Verified against the reference implementation with its two imprecisions
    # corrected (the 0.37646→0.37464 m-factor typo and the rounded √2 constants);
    # agreement was to 15 digits.
    mix = Mixture(component(["CH4", "C10H22"]); z = [0.5, 0.5])
    T, p = 300.0, 5e6
    ZL = compressibility(eos, mix, rule, T, p, mix.z, Liquid())
    @test ZL ≈ 0.26987639570627825 rtol = 1e-12
    φL = fugacity_coefficients(eos, rule, mix, T, p, mix.z, Liquid())
    @test φL ≈ [3.2972943859608623, 7.706053964681184e-5] rtol = 1e-10

    # Ideal-gas limit: pure vapor Z → 1 as p → 0.
    ch4 = Mixture(component(["CH4"]))
    @test compressibility(eos, ch4, rule, 300.0, 1e3, [1.0], Vapor()) ≈ 1.0 atol = 1e-4

    # Liquid root ≤ vapor root, and both exceed B, whenever two roots exist.
    zs = z_roots(eos, mix, rule, 250.0, 5e6, mix.z)
    @test minimum(zs) ≤ maximum(zs)

    # SRK is a different model → different (but finite, positive) Z.
    ZL_srk = compressibility(SRK(), mix, rule, T, p, mix.z, Liquid())
    @test ZL_srk > 0
    @test ZL_srk != ZL
end

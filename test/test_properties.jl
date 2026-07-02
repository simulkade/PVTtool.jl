@testset "residual properties (AD)" begin
    eos, rule = PR(), VanDerWaals()
    mix = Mixture(component(["CH4", "C10H22"]); z = [0.5, 0.5])
    T, p = 300.0, 5e6
    pr = residual_properties(eos, rule, mix, T, p, mix.z, Liquid())

    # Regression vs the corrected reference (AD derivatives reproduce the
    # hand-coded MATLAB departure functions to 8 significant figures).
    @test pr.HR ≈ -26612.385 rtol = 1e-6
    @test pr.SR ≈ -54.297064 rtol = 1e-6
    @test pr.GR ≈ -10323.266 rtol = 1e-6
    @test pr.VR ≈ -0.00036421486 rtol = 1e-6
    @test pr.CpR ≈ -2.2311655 rtol = 1e-6
    @test pr.CvR ≈ -23.075505 rtol = 1e-6

    # Thermodynamic consistency: G = H - T·S.
    @test pr.GR ≈ pr.HR - T * pr.SR rtol = 1e-12

    # AD path must work through SRK too (no hand-coded derivatives needed).
    prs = residual_properties(SRK(), rule, mix, T, p, mix.z, Liquid())
    @test prs.GR ≈ prs.HR - T * prs.SR rtol = 1e-12
end

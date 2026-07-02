@testset "activity models" begin
    x, T = [0.4, 0.6], 350.0

    # Validated against the reference N=2 closed forms (the reference's general-N
    # forms were defective; these are the corrected standard formulas).
    g, γ = excess_gibbs(NRTL(; cons = [0.0 1500.0; -800.0 0.0],
                              alpha = [0.0 0.3; 0.3 0.0]), T, x)
    @test g ≈ 0.04429396140497685 rtol = 1e-12
    @test γ ≈ [1.076109018402058, 1.0252352370207056] rtol = 1e-12

    gw, γw = excess_gibbs(Wilson(; cons = [1.0 0.5; 0.4 1.0]), T, x)
    @test gw ≈ 0.3073320849965492 rtol = 1e-12
    @test γw ≈ [1.599125470416091, 1.2204856774263073] rtol = 1e-12

    gu, γu = excess_gibbs(UNIQUAC(; cons = [0.0 500.0; -300.0 0.0],
                                  r = [1.4, 0.92], q = [1.4, 1.4]), T, x)
    @test gu ≈ 0.1490472349893271 rtol = 1e-12
    @test γu ≈ [1.2249505955353077, 1.1197943469400127] rtol = 1e-12

    # Consistency: gᴱ/RT = Σ xᵢ ln γᵢ, tested on a 3-component NRTL.
    x3 = [0.2, 0.3, 0.5]
    c3 = [0.0 800 400; -200 0 600; 300 -100 0.0]
    a3 = [0.0 0.3 0.3; 0.3 0 0.3; 0.3 0.3 0]
    g3, γ3 = excess_gibbs(NRTL(; cons = c3, alpha = a3), T, x3)
    @test g3 ≈ sum(x3 .* log.(γ3)) rtol = 1e-12
end

@testset "Gᴱ mixing rules" begin
    mix = Mixture(component(["Methanol", "Water"]); z = [0.5, 0.5])
    nrtl = NRTL(; cons = [0.0 1500.0; -800.0 0.0], alpha = [0.0 0.3; 0.3 0.0])
    T, p = 350.0, 101325.0

    # φ for each Gᴱ rule, validated against the corrected reference to 8 digits.
    φhv = fugacity_coefficients(PR(), HuronVidal(nrtl), mix, T, p, mix.z, Liquid())
    @test φhv ≈ [1.581331546079333, 0.36535304694687043] rtol = 1e-8
    φ1 = fugacity_coefficients(PR(), MHV1(nrtl), mix, T, p, mix.z, Liquid())
    @test φ1 ≈ [1.6794352220095121, 0.40276333622008015] rtol = 1e-8
    φ2 = fugacity_coefficients(PR(), MHV2(nrtl), mix, T, p, mix.z, Liquid())
    @test φ2 ≈ [1.6569033210973922, 0.39463580971429324] rtol = 1e-8

    # A Gᴱ-rule flash still satisfies the equilibrium conditions.
    y, xl, β = vle_flash(PR(), HuronVidal(nrtl), mix; T, p)
    @test (1 - β) .* xl .+ β .* y ≈ mix.z atol = 1e-10
end

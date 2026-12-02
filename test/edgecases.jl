using Test, PowerScaling, OffsetArrays

@testset "Column axes preserve named draw alignment" begin
    x = collect(range(-2.0, 3.0; length=100))
    draws = hcat(x, exp.(x), fill(3.0, length(x)))
    lp, ll = -x.^2 ./ 2, -(x .- 1).^2 ./ 2
    names = [:mu, :exp_mu, :constant]
    expected = powerscale_sensitivity(draws, lp, ll; names)
    for column_offset in (-1, 4), row_offset in (0, -10)
        shifted = OffsetArray(draws, row_offset, column_offset)
        before = copy(shifted)
        result = powerscale_sensitivity(shifted, lp, ll; names)
        @test result.variables == names
        @test result.prior == expected.prior
        @test result.likelihood == expected.likelihood
        @test result.diagnosis == expected.diagnosis
        @test result.pareto_k == expected.pareto_k
        @test result.reliable == expected.reliable
        selected = powerscale_sensitivity(shifted, lp, ll, names;
                                          variables=[:constant, :mu])
        @test selected.prior == expected.prior[[3, 1]]
        @test selected.likelihood == expected.likelihood[[3, 1]]
        default = powerscale_sensitivity(shifted, lp, ll)
        @test default.variables == [Symbol("x", i) for i in collect(axes(shifted, 2))]
        @test default.prior == expected.prior
        @test default.likelihood == expected.likelihood
        @test shifted == before
    end
end

@testset "Finite extreme CJS supports" begin
    wx, wy = [0.2, 0.8], [0.8, 0.2]
    expected = sqrt(0.2log2(0.4) + 0.8log2(1.6))
    for x in ([-1e308, 1e308], [0.0, 1e308], [0.0, 1e-300],
              [0.0, nextfloat(0.0)], [1e308, nextfloat(1e308)])
        before = copy(x)
        @test cjs_dist(x, x; x_weights=wx, y_weights=wy) ≈ expected
        @test cjs_dist(x, x) == 0
        @test cjs_dist(x, x; x_weights=[1, 0], y_weights=[0, 1]) ≈ 1
        @test cjs_dist(-x, -x; x_weights=wx, y_weights=wy) ≈ expected
        @test x == before
    end
    # Distinct point masses exercise the unequal-support grid, whose endpoint
    # convention gives sqrt(9/11) for ten draws per sample.
    for (a, b) in ((-1e308, 1e308), (0.0, 1e308), (0.0, nextfloat(0.0)))
        @test cjs_dist(fill(a, 10), fill(b, 10)) ≈ sqrt(9 / 11)
    end
    a, b = [0.0, 0.25, 1.0], [0.125, 0.5, 0.875, 1.0]
    wa, wb = [1.0, 3.0, 2.0], [2.0, 1.0, 4.0, 3.0]
    d = cjs_dist(a, b; x_weights=wa, y_weights=wb)
    for scale in (1e-300, 1e308)
        @test cjs_dist(scale .* a, scale .* b; x_weights=wa, y_weights=wb) ≈ d
    end
    # The summary uses the same internal CJS primitive as the public distance.
    x = collect(range(-1.0, 1.0; length=100))
    lp, ll = -x.^2, -(x .- 0.5).^2
    s = powerscale_sensitivity(reshape(x, :, 1), lp, ll)
    for scale in (1e-300, 1e308)
        extreme = powerscale_sensitivity(reshape(scale .* x, :, 1), lp, ll)
        @test extreme.prior ≈ s.prior rtol=1e-7
        @test extreme.likelihood ≈ s.likelihood rtol=1e-7
        @test extreme.diagnosis == s.diagnosis
    end
end

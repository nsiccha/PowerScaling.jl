@testset "Cumulative Jensen–Shannon distance" begin
    x = [0.0, 1.0]
    expected = sqrt(0.2 * log2(0.4) + 0.8 * log2(1.6))
    @test cjs_dist(x, x; x_weights=[0.2, 0.8], y_weights=[0.8, 0.2]) ≈ expected
    @test cjs_dist(x, x) == 0
    @test cjs_dist(fill(2.0, 10), fill(2.0, 10)) == 0
    @test cjs_dist(x, x; x_weights=[1.0, 0.0], y_weights=[0.0, 1.0]) ≈ 1

    rng = Xoshiro(481)
    a, b = randn(rng, 501), 0.3 .+ randn(rng, 703)
    wa, wb = rand(rng, 501), rand(rng, 703)
    inputs = deepcopy((a, b, wa, wb))
    d = @inferred cjs_dist(a, b; x_weights=wa, y_weights=wb)
    @test 0 < d < 1
    @test d ≈ cjs_dist(b, a; x_weights=wb, y_weights=wa)
    @test d ≈ cjs_dist(-a, -b; x_weights=wa, y_weights=wb)
    @test d ≈ cjs_dist(3a .+ 5, 3b .+ 5; x_weights=wa, y_weights=wb)
    @test d ≈ cjs_dist(a, b; x_weights=10wa, y_weights=0.1wb)
    @test (a, b, wa, wb) == inputs

    tied = [0.0, 0.0, 1.0, 2.0, 2.0]
    weights = collect(1.0:5.0)
    permutation = [5, 2, 4, 1, 3]
    d_tied = @inferred cjs_dist(tied, tied; y_weights=weights)
    @test d_tied ≈ cjs_dist(tied[permutation], tied[permutation]; y_weights=weights[permutation])
    @test d_tied ≈ cjs_dist(tied, tied[permutation]; y_weights=weights[permutation])
    @test d_tied ≈ cjs_dist(-tied, -tied; y_weights=weights)
    @test weights == 1:5
    @test_throws ArgumentError cjs_dist([1.0], x)
    @test_throws ArgumentError cjs_dist([NaN, 1.0], x)
    @test_throws ArgumentError cjs_dist(x, x; y_weights=[-1, 2])
    @test_throws ArgumentError cjs_dist(x, x; y_weights=[0, 0])
    @test_throws ArgumentError cjs_dist(x, x; y_weights=[Inf, 1])
    @test_throws DimensionMismatch cjs_dist(x, x; y_weights=[1])
end

# Evaluate the original base-2 definition in high precision, independently
# of the production bin formula. The first sample has uniform weights.
function reference_cjs(x, weights)
    order = sortperm(x)
    widths = diff(BigFloat.(x[order]))
    w = BigFloat.(weights[order])
    p = BigFloat.(1:length(widths)) ./ length(x)
    function directed(v, bins)
        q = cumsum(v)[1:end-1] ./ sum(v)
        m = (p .+ q) ./ 2
        terms = p .* log2.(p ./ m) .+ q .* log2.(q ./ m)
        sqrt(sum(bins .* terms) / sum(bins .* (p .+ q)))
    end
    max(directed(w, widths), directed(reverse(w), reverse(widths)))
end

@testset "Near-equal CDFs and the change of bin formula" begin
    setprecision(256) do
        # Only the reflected direction sees a large relative difference at the upper tie.
        tied = [3.0, 1.0, 1.0, 3.0, 2.0]
        weights = [0.01, 2.0, 1.0, 0.02, 2.0]
        @test cjs_dist(tied, tied; y_weights=weights) ≈ reference_cjs(tied, weights)
        x = [0.0, 1.0]
        w = [0.5 + 1e-10, 0.5 - 1e-10]
        @test cjs_dist(x, x; y_weights=w) ≈ reference_cjs(x, w) rtol=2e-15
        @test cjs_dist(x, x; x_weights=w) ≈ reference_cjs(x, w) rtol=2e-15
        for scale in (nextfloat(0.0), floatmax(Float64))
            @test cjs_dist(1:7, 1:7; y_weights=fill(scale, 7)) == 0
            @test cjs_dist(x, x; y_weights=[scale, 0.0]) ≈ cjs_dist(x, x; y_weights=[1, 0])
        end
        # With p = 1/2, q = 1/6 is at relative difference 1/2.
        for q in (prevfloat(1/6), 1/6, nextfloat(1/6), 0.125, 0.25, 0.75)
            w = [q, 1 - q]
            @test cjs_dist(x, x; y_weights=w) ≈ reference_cjs(x, w) rtol=2e-15
        end
    end
end

@testset "Inclusive grid on different supports" begin
    # Distinct point masses give n-1 bins with CDFs (1,0) and one with (1,1).
    for n in (2, 10, 50), (a, b) in ((0.0, 1.0), (1.0, 2.0), (-1.0, 0.2), (4.0, 5.2),
                                     (-1e308, 1e308), (0.0, 1e308),
                                     (0.0, nextfloat(0.0)), (1.0, nextfloat(1.0)))
        x, y = fill(a, n), fill(b, n)
        expected = sqrt((n - 1) / (n + 1))
        @test cjs_dist(x, y) ≈ expected
        @test cjs_dist(y, x) ≈ expected
        @test cjs_dist(-x, -y) ≈ expected
    end
    # range(a, b; length=48) starts above a and would drop its point mass there.
    a, b = -1.1058813857138572, -1.1052773899273087
    for (p, q) in ((a, b), (b, a), (-a, -b))
        @test cjs_dist(fill(p, 48), fill(q, 48)) ≈ sqrt(47 / 49)
    end
    # A tie at the middle grid point must be included in the right-continuous CDF.
    expected = sqrt((2/3 + log2(1.5) + log2(0.5)/3) / 4)
    @test cjs_dist([0, 0, 1], [1, 2, 2]) ≈ expected
end

# Independent numerical integration of analytic (truncated) Normal CDFs.
# Same finite support as the empirical estimator, without reweighting draws.
function analytic_cjs(p, q, lo, hi; bins=40_000)
    z = range(lo, hi; length=bins + 1)
    mid = (z[1:end-1] .+ z[2:end]) ./ 2
    function truncated_cdf(d)
        (cdf.(d, mid) .- cdf(d, lo)) ./ (cdf(d, hi) - cdf(d, lo))
    end
    f, g = truncated_cdf(p), truncated_cdf(q)
    function divergence(a, b)
        total = sum(eachindex(a)) do i
            s = a[i] + b[i]
            s == 0 && return 0.0
            (a[i] == 0 ? 0.0 : a[i] * log2(2a[i] / s)) +
            (b[i] == 0 ? 0.0 : b[i] * log2(2b[i] / s))
        end
        sqrt(max(total, 0) / sum(a .+ b))
    end
    max(divergence(f, g), divergence(1 .- f, 1 .- g))
end

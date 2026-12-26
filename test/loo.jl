using Test, PowerScaling, OffsetArrays, PosteriorStats, PSIS, Distributions, Random, Statistics

# Midpoint quantiles stand in for independent draws without Monte Carlo noise.
midpoints(n) = ((1:n) .- 0.5) ./ n

# If -log_lik / c is standard exponential, the importance ratios are Pareto
# with shape c. The exact score is log(1 - c).
exponential_loglik(n, shapes) = [c * log1p(-u) for u in midpoints(n), c in shapes]

# Seven successes and three failures under a Beta(a, b) prior.
const SUCCESSES = vcat(trues(7), falses(3))
beta_draws(a, b; n=400) = quantile.(Beta(a + 7, b + 3), midpoints(n))
beta_loglik(a, b; n=400) = [y ? log(p) : log1p(-p) for p in beta_draws(a, b; n), y in SUCCESSES]
beta_score(a, b) = [log((y ? a + 6 : b + 2) / (a + b + 9)) for y in SUCCESSES]

@testset "Leave-one-out scores and weights of a Beta posterior" begin
    ll = beta_loglik(1, 1)
    before = copy(ll)
    a, b = psis_loo(ll; reff=1), psis_loo(beta_loglik(4, 4); reff=1)
    @test ll == before
    @test a.observations == 1:10
    @test all(a.reliable) && all(b.reliable)
    @test isempty(a.failed)
    @test a.reff == ones(10)
    @test a.pointwise ≈ beta_score(1, 1) atol=0.002
    @test b.pointwise ≈ beta_score(4, 4) atol=0.002
    @test a.elpd ≈ sum(a.pointwise)
    @test a.se_elpd ≈ sqrt(10) * std(a.pointwise)

    # The weights turn posterior draws into draws without the observation.
    @test size(a.weights) == size(ll)
    @test all(≈(1), sum(a.weights; dims=1))
    p = beta_draws(1, 1)
    for (i, y) in enumerate(SUCCESSES)
        @test sum(a.weights[:, i] .* p) ≈ mean(Beta(8 - y, 4 - !y)) atol=0.002
    end

    d = loo_difference(a, b)
    exact = beta_score(1, 1) .- beta_score(4, 4)
    @test d.elpd_diff ≈ sum(exact) atol=0.01
    @test d.se_elpd_diff ≈ sqrt(10) * std(exact) atol=0.01
    # R loo 2.10.1 on the same draws, from validation/references.jl.
    @test d.elpd_diff ≈ -0.221182335208097 rtol=1e-6
    @test d.se_elpd_diff ≈ 0.512963454626131 rtol=1e-6
    @test occursin("10 observations, 400 draws", sprint(show, MIME"text/plain"(), a))
end

@testset "Finite high Pareto k is flagged and keeps its score" begin
    shapes = [0.2, 0.65, 0.3]
    small = @test_logs (:warn, r"above") psis_loo(exponential_loglik(400, shapes); reff=1)
    # R loo 2.10.1 on the same matrix, from validation/references.jl.
    @test small.pareto_k ≈ [0.255103348164798, 0.617167279173254, 0.335608320582316] rtol=1e-6
    @test small.pointwise ≈ [-0.223126808852212, -0.978771067513803, -0.355565242555286] rtol=1e-6
    @test small.elpd ≈ -1.557463118921301 rtol=1e-6
    @test small.se_elpd ≈ 0.698900452365061 rtol=1e-6
    @test small.reliable == [true, false, true]
    @test isempty(small.failed)
    @test small.pointwise[[1, 3]] ≈ log.(1 .- shapes[[1, 3]]) atol=0.002
    @test all(isfinite, small.pointwise)
    @test isfinite(small.elpd)
    @test_throws "[2]" psis_loo(exponential_loglik(400, shapes); reff=1, strict=true)
    # The same shape passes with enough draws.
    large = @test_logs psis_loo(exponential_loglik(4_000, shapes); reff=1, strict=true)
    @test all(large.reliable)
end

@testset "Scores follow offsets and weights ignore them" begin
    # Multiples of 2^-20 keep the shifted inputs exact.
    ll = round.(exponential_loglik(400, [0.2, 0.5, 0.3]) .* 2^20) ./ 2^20
    reference = psis_loo(ll; reff=1)
    for offsets in ([-801 -800 -799], [-2.0^30 0 2.0^30])
        shifted = psis_loo(ll .+ offsets; reff=1)
        @test shifted.pointwise ≈ reference.pointwise .+ vec(offsets)
        @test shifted.weights == reference.weights
        @test shifted.pareto_k == reference.pareto_k
        chains(x) = reshape(x, 100, 4, 3)
        @test psis_loo(chains(ll .+ offsets)).reff == psis_loo(chains(ll)).reff
    end
end

@testset "Relative efficiency from chains" begin
    rng = Xoshiro(20261224)
    chains = zeros(500, 4, 2)
    for c in axes(chains, 2), o in axes(chains, 3)
        for t in 2:500
            chains[t, c, o] = 0.9 * chains[t-1, c, o] + randn(rng)
        end
    end
    ll = -abs2.(chains .- 1) ./ 40
    estimated = psis_loo(ll)
    @test all(<(0.5), estimated.reff)
    @test estimated.reff ≈ PosteriorStats.loo(ll).pointwise.reff
    @test size(estimated.weights) == size(ll)
    @test all(≈(1), sum(estimated.weights; dims=(1, 2)))
    # Pooled draws reproduce the result once the efficiencies are supplied.
    pooled = psis_loo(reshape(ll, 2_000, 2); reff=estimated.reff)
    @test pooled.pointwise == estimated.pointwise
    @test vec(pooled.weights) == vec(estimated.weights)
    @test pooled.pareto_k == estimated.pareto_k
    @test psis_loo(ll; reff=0.5).reff == [0.5, 0.5]
    # Each efficiency belongs to its own observation.
    @test psis_loo(reshape(ll, 2_000, 2); reff=[1, 0.01]).pareto_k[1] ==
          psis_loo(reshape(ll, 2_000, 2)[:, 1:1]; reff=1).pareto_k[1]
end

@testset "Failed Pareto fits withhold their results" begin
    good = beta_loglik(1, 1)
    # Ten tied draws form most of the tail, so no Pareto shape can be fitted.
    tied = vcat(fill(-801.0, 10), fill(-800.0, 390))
    ll = hcat(good[:, 1], tied, good[:, 10])
    ids = [:first, :tied, :last]
    raw = PSIS.psis(-reshape(tied, :, 1, 1); warn=false)
    @test !isfinite(only(raw.pareto_shape))
    r = @test_logs (:warn, r"withheld") psis_loo(ll; reff=1, observations=ids)
    reference = psis_loo(good[:, [1, 10]]; reff=1)
    @test r.failed == [:tied]
    @test r.reliable == [true, false, true]
    @test !isfinite(r.pareto_k[2])
    @test isnan(r.pointwise[2])
    @test all(isnan, r.weights[:, 2])
    @test isnan(r.elpd) && isnan(r.se_elpd)
    @test r.pointwise[[1, 3]] == reference.pointwise
    @test r.weights[:, [1, 3]] == reference.weights
    @test_throws "tied" psis_loo(ll; reff=1, observations=ids, strict=true)
    complete = psis_loo(good[:, [1, 2, 10]]; reff=1, observations=ids)
    for d in (loo_difference(r, complete), loo_difference(complete, r))
        @test d.failed == [:tied]
        @test d.reliable == [true, false, true]
        @test isnan(d.elpd_diff) && isnan(d.se_elpd_diff)
        @test isnan.(d.pointwise) == [false, true, false]
    end
    @test_throws "tied" loo_difference(complete, r; strict=true)
end

@testset "Constant likelihoods have exact scores" begin
    varying = reshape(beta_loglik(1, 1)[:, 1], 100, 4)
    # The second constant varies by less than the likelihood can represent.
    nearly = [1e-18 * (d % 7) for d in 1:100, c in 1:4]
    ll = cat(varying, fill(-800.0, 100, 4), nearly; dims=3)
    # No efficiency can be estimated, and the result must not depend on roundoff.
    r = @test_logs psis_loo(ll; strict=true)
    @test r.reff[2:3] == [1, 1]
    @test r.pointwise[2:3] ≈ [-800, 0]
    @test r.weights[:, :, 2:3] ≈ fill(1 / 400, 100, 4, 2)
    @test all(r.reliable) && isfinite(r.elpd)
    explicit = @test_logs psis_loo(ll; reff=r.reff)
    @test explicit.pointwise == r.pointwise
    @test explicit.pareto_k == r.pareto_k
end

@testset "Paired differences" begin
    ll = beta_loglik(1, 1)[:, 1:3]
    ids = ["a", "b", "c"]
    a = psis_loo(ll .+ [-1 0 1]; reff=1, observations=ids)
    b = psis_loo(ll; reff=1, observations=ids)
    d = loo_difference(a, b)
    @test d.observations == ids
    @test d.pointwise ≈ [-1, 0, 1]
    @test d.elpd_diff ≈ 0 atol=1e-12
    @test d.se_elpd_diff ≈ sqrt(3)
    @test all(d.reliable) && isempty(d.failed)
    shifted = loo_difference(psis_loo(ll .+ 2; reff=1, observations=ids), b; strict=true)
    @test shifted.elpd_diff ≈ 6
    @test shifted.se_elpd_diff ≈ 0 atol=1e-12
    @test loo_difference(b, a).pointwise == -d.pointwise
    # The two models may have different numbers of draws.
    @test loo_difference(b, psis_loo(beta_loglik(1, 1; n=4_000)[:, 1:3];
                                     reff=1, observations=ids)).elpd_diff ≈ 0 atol=0.01

    reordered = psis_loo(ll[:, [2, 1, 3]]; reff=1, observations=ids[[2, 1, 3]])
    @test_throws ArgumentError loo_difference(a, reordered)
    @test_throws DimensionMismatch loo_difference(a, psis_loo(ll[:, 1:2]; reff=1, observations=ids[1:2]))

    high = @test_logs (:warn, r"above") psis_loo(exponential_loglik(400, [0.2, 0.65, 0.3]);
                                               reff=1, observations=ids)
    flagged = loo_difference(b, high)
    @test flagged.reliable == [true, false, true]
    @test isfinite(flagged.elpd_diff) && isempty(flagged.failed)
    @test_throws "b" loo_difference(b, high; strict=true)

    single = psis_loo(ll[:, 1:1]; reff=1)
    @test isfinite(single.elpd) && isnan(single.se_elpd)
end

@testset "Leave-one-out inputs" begin
    ll = beta_loglik(1, 1)
    @test_throws "reff" psis_loo(ll)
    for reff in (0, -1, Inf, NaN, [ones(9); 0], [ones(9); NaN])
        @test_throws ArgumentError psis_loo(ll; reff)
    end
    @test_throws DimensionMismatch psis_loo(ll; reff=ones(9))
    @test_throws DimensionMismatch psis_loo(ll; reff=1, observations=1:9)
    @test_throws ArgumentError psis_loo(ll; reff=1, observations=fill(1, 10))
    for bad in (NaN, Inf, -Inf)
        broken = copy(ll)
        broken[3, 2] = bad
        @test_throws ArgumentError psis_loo(broken; reff=1)
    end
    @test_throws ArgumentError psis_loo(ll[1:20, :]; reff=1)
    @test_throws ArgumentError psis_loo(zeros(100, 0); reff=1)
    @test_throws ArgumentError psis_loo(repeat([-floatmax(), floatmax()], 50, 1); reff=1)
    @test_throws "four draws" psis_loo(reshape(ll, 4, 100, 10))
    @test psis_loo(ll[1:21, :]; reff=1) isa LOOEstimate

    shifted = OffsetArray(ll, -5, 6)
    r = psis_loo(shifted; reff=OffsetArray(ones(10), 6))
    @test r.observations == 7:16
    @test r.pointwise == psis_loo(ll; reff=1).pointwise
end

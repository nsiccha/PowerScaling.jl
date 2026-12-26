# Executed in Pkg.test's environment with test_args=["references", OUTPUT_DIR].
length(ARGS) == 2 || error("expected references OUTPUT_DIR")
output_dir = ARGS[2]
mkpath(output_dir)

function write_csv(name, header, rows)
    open(joinpath(output_dir, name), "w") do io
        println(io, join(header, ','))
        foreach(row -> println(io, join(row, ',')), rows)
    end
end

# R receives the exact same draws, density values, and Julia-smoothed weights.
# This separates the CJS comparison from differences in the PSIS implementations.
n = 4_000
x = 1 .+ randn(Xoshiro(803), n) ./ sqrt(2)
lp, ll = -x.^2 ./ 2, -(x .- 2).^2 ./ 2
w = powerscale_weights(lp; alpha=1.01).weights
write_csv("draws.csv", ("mu", "lprior", "log_lik", "julia_weights"), zip(x, lp, ll, w))
# The leave-one-out inputs of test/loo.jl, whose R values come from this script.
flagged_ll = exponential_loglik(400, [0.2, 0.65, 0.3])
uniform_ll, informed_ll = beta_loglik(1, 1), beta_loglik(4, 4)
for (name, m) in ("flagged" => flagged_ll, "uniform" => uniform_ll, "informed" => informed_ll)
    write_csv("$name.csv", string.("y", axes(m, 2)), eachrow(m))
end
run(`Rscript $(joinpath(@__DIR__, "reference.R")) $output_dir`)
reference = Dict(map(eachline(joinpath(output_dir, "r_values.csv"))) do line
    name, values = split(line, ','; limit=2)
    Symbol(name) => parse.(Float64, split(values, ','))
end)

summary = powerscale_sensitivity(reshape(x, :, 1), lp, ll)
flagged = psis_loo(flagged_ll; reff=1)
difference = loo_difference(psis_loo(uniform_ll; reff=1), psis_loo(informed_ll; reff=1))
# priorsense and PSIS.jl smooth the tails differently, which shows in the
# sensitivities. R loo and PSIS.jl fit the same tail.
cjs, sensitivity, loo = (; atol=1e-10, rtol=1e-8), (; atol=5e-4, rtol=0.005), (; atol=0, rtol=1e-6)
comparisons = [
    (:distance, cjs_dist(x, x; y_weights=w), cjs),
    (:shifted, cjs_dist(x, 0.3 .+ 1.2 .* x[1:3001]), cjs),
    (:prior, summary.prior, sensitivity),
    (:likelihood, summary.likelihood, sensitivity),
    (:pareto_k, flagged.pareto_k, loo),
    (:pointwise, flagged.pointwise, loo),
    (:elpd, flagged.elpd, loo),
    (:se_elpd, flagged.se_elpd, loo),
    (:elpd_diff, difference.elpd_diff, loo),
    (:se_elpd_diff, difference.se_elpd_diff, loo),
]
@testset "R cross-check" begin
    @testset "$name" for (name, value, tolerance) in comparisons
        @test vcat(value) ≈ reference[name] atol=tolerance.atol rtol=tolerance.rtol
    end
end
for (name, value, _) in comparisons
    println("R_PARITY ", name, " Julia=", join(value, ' '), " R=", join(reference[name], ' '))
end
println("VERSIONS Julia=", VERSION, " PowerScaling=", pkgversion(PowerScaling),
        " PSIS=", pkgversion(PSIS), " PosteriorStats=", pkgversion(PosteriorStats))

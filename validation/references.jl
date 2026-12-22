# Executed in Pkg.test's environment with test_args=["references", OUTPUT_DIR].
length(ARGS) == 2 || error("expected references OUTPUT_DIR")
output_dir = ARGS[2]
mkpath(output_dir)

# R receives the exact same draws, density values, and Julia-smoothed weights.
# This separates the CJS comparison from differences in the PSIS implementations.
n = 4_000
x = 1 .+ randn(Xoshiro(803), n) ./ sqrt(2)
lp, ll = -x.^2 ./ 2, -(x .- 2).^2 ./ 2
w = powerscale_weights(lp; alpha=1.01).weights
open(joinpath(output_dir, "draws.csv"), "w") do io
    println(io, "mu,lprior,log_lik,julia_weights")
    for i in eachindex(x)
        println(io, join((x[i], lp[i], ll[i], w[i]), ','))
    end
end
run(`Rscript $(joinpath(@__DIR__, "reference.R")) $output_dir`)
reference = parse.(Float64, split(strip(read(joinpath(output_dir, "r_values.txt"), String))))
summary = powerscale_sensitivity(reshape(x, :, 1), lp, ll)
distance = cjs_dist(x, x; y_weights=w)
shifted = cjs_dist(x, 0.3 .+ 1.2 .* x[1:3001])
@testset "R priorsense cross-check" begin
    @test distance ≈ reference[1] atol=1e-10 rtol=1e-8
    @test shifted ≈ reference[2] atol=1e-10 rtol=1e-8
    @test summary.prior[1] ≈ reference[3] atol=5e-4 rtol=0.005
    @test summary.likelihood[1] ≈ reference[4] atol=5e-4 rtol=0.005
end
println("R_PARITY CJS Julia=", distance, " R=", reference[1],
        " shifted Julia=", shifted, " R=", reference[2],
        " prior Julia=", summary.prior[1], " R=", reference[3],
        " likelihood Julia=", summary.likelihood[1], " R=", reference[4])
println("VERSIONS Julia=", VERSION, " PowerScaling=", pkgversion(PowerScaling),
        " PSIS=", pkgversion(PSIS))

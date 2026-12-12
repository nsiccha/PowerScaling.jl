@testset "Default names on Base views" begin
    x = collect(range(-2.0, 3.0; length=100))
    draws = view(hcat(x, x, ones(100)), :, Base.IdentityUnitRange(2:3))
    lp, ll = -x.^2 ./ 2, -(x .- 1).^2 ./ 2
    named = powerscale_sensitivity(draws, lp, ll, [:x2, :x3])
    default = powerscale_sensitivity(draws, lp, ll)
    @test default.variables == [:x2, :x3]
    @test default.prior == named.prior
    @test default.likelihood == named.likelihood
    @test default.prior[1] > default.prior[2] == 0
    @test powerscale_sensitivity(draws, lp, ll; variables=[:x2]).prior == named.prior[1:1]
    reordered = powerscale_sensitivity(draws, lp, ll; variables=[:x3, :x2])
    @test reordered.prior == reverse(named.prior)
    @test reordered.likelihood == reverse(named.likelihood)
end

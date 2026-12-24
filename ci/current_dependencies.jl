# Use the maintained current releases with Julia 1.10 support in CI.
# Pkg adds these transitive dependencies to the disposable CI project.
using Pkg

# Julia 1.10 ignores [sources], so pass on the revision declared there.
posterior_stats = Pkg.TOML.parsefile(joinpath(@__DIR__, "..", "Project.toml"))["sources"]["PosteriorStats"]

Pkg.add([
    PackageSpec(url="https://github.com/nsiccha/PrecompileTools.jl.git",
                rev="e1198b45970f68eb507df5088696ce49684c7eff"),
    PackageSpec(url="https://github.com/nsiccha/Plots.jl.git",
                rev="27d626b6ee13fc89bac5a318dba45071931c311f",
                subdir="RecipesBase"),
    PackageSpec(url=posterior_stats["url"], rev=posterior_stats["rev"]),
])

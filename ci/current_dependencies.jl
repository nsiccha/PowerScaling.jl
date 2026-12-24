# Use the maintained current releases with Julia 1.10 support in CI.
# Pkg adds these transitive dependencies to the disposable CI project.
using Pkg

Pkg.add([
    PackageSpec(url="https://github.com/nsiccha/PrecompileTools.jl.git",
                rev="e1198b45970f68eb507df5088696ce49684c7eff"),
    PackageSpec(url="https://github.com/nsiccha/Plots.jl.git",
                rev="27d626b6ee13fc89bac5a318dba45071931c311f",
                subdir="RecipesBase"),
    # Allows DocStringExtensions 0.10 (arviz-devs/PosteriorStats.jl#126, unreleased).
    PackageSpec(url="https://github.com/arviz-devs/PosteriorStats.jl.git",
                rev="7f4cec884aa29c487245eb08b447576bc2fb03f9"),
])

using Test, PowerScaling

include("baseviews.jl")

using PSIS, Distributions, Random, Statistics

include("distance.jl")
include("sensitivity.jl")
include("edgecases.jl")
include("loo.jl")

if !isempty(ARGS) && first(ARGS) == "references"
    include(joinpath(@__DIR__, "..", "validation", "references.jl"))
end

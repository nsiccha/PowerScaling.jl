using Test, PowerScaling

# OffsetArrays extends allocation for unconventional axes. Exercise Base alone first.
include("baseviews.jl")

using PSIS, Distributions, Random, Statistics

include("distance.jl")
include("sensitivity.jl")
include("edgecases.jl")

if !isempty(ARGS) && first(ARGS) == "references"
    include(joinpath(@__DIR__, "..", "validation", "references.jl"))
end

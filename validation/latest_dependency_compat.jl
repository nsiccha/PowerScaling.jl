# Resolver-only reproduction of the current dependency minimum-Julia boundary.
# Run with --startup-file=no. Uses disposable projects and the existing registry;
# never develops a checkout or changes the package/docs environment.
using Pkg, TOML, Test

ENV["JULIA_PKG_PRECOMPILE_AUTO"] = "0"

function resolve_release(name, uuid, version)
    mktempdir() do directory
        project = Dict("deps" => Dict(name => uuid),
                       "compat" => Dict(name => "=" * version))
        open(joinpath(directory, "Project.toml"), "w") do io
            TOML.print(io, project)
        end
        Pkg.activate(directory)
        try
            Pkg.resolve()
        catch error
            error isa Pkg.Resolve.ResolverError || rethrow()
            message = sprint(showerror, error)
            println("RESOLVER_REJECTION ", name, " ", version, " Julia ", VERSION)
            println(message)
            return (; resolved=false, version=nothing, message)
        end
        manifest = TOML.parsefile(joinpath(directory, "Manifest.toml"))
        resolved = only(manifest["deps"][name])["version"]
        println("RESOLVED ", name, " ", resolved, " Julia ", VERSION)
        return (; resolved=true, version=resolved, message="")
    end
end

println("RUNTIME ", VERSION)
for registry in Pkg.Registry.reachable_registries()
    println("REGISTRY ", registry.name, " ", registry.uuid, " ", registry.path)
end

@testset "Current dependency Julia compatibility" begin
    for (name, uuid, compatible, current, boundary) in (
        ("PrecompileTools", "aea7be01-6a6a-4083-8856-8a6e6704d82a", "1.2.1", "1.4.0", ("julia compatibility",)),
        ("RecipesBase", "3cdcf5f2-1ef4-517c-9805-6587b60abb01", "1.3.4", "1.4.0", ("julia compatibility",)),
        ("JET", "c3a54625-cd67-489e-a8e7-0a5a0ff4e31b", "0.9.18", "0.13.5", ("libdl", "package in sysimage")),
    )
        isempty(ARGS) || name in ARGS || continue
        @testset "$name" begin
            control = resolve_release(name, uuid, compatible)
            @test control.resolved
            @test control.version == compatible

            latest = resolve_release(name, uuid, current)
            if VERSION < v"1.12"
                @test !latest.resolved
                @test occursin(name, latest.message)
                @test all(marker -> occursin(marker, lowercase(latest.message)), boundary)
            else
                @test latest.resolved
                @test latest.version == current
            end
        end
    end
end

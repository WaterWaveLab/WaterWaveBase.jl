# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module ReaderTests

using Test, Aqua, Documenter, ExplicitImports, WaterWaveBase

@testset "Explicit imports" begin
    @test isnothing(check_no_implicit_imports(WaterWaveBase))
    @test isnothing(check_no_stale_explicit_imports(WaterWaveBase))
    @test isnothing(check_all_explicit_imports_are_public(WaterWaveBase))
end

help_text(name) = string(Base.Docs.doc(Base.Docs.Binding(WaterWaveBase, name)))

@testset "Every public name has help and a working example" begin
    for name in names(WaterWaveBase)
        text = help_text(name)
        @test !occursin("No documentation found", text)
        @test occursin(string(name), text)
        examples = eachmatch(r"```jldoctest\n(.*?)```"s, text)
        @test any(block -> occursin(string(name), block[1]), examples)
    end
    @test occursin("fixed bed", help_text(:dirichlet_neumann))
    mktempdir() do dir
        mkdir(joinpath(dir, "src"))
        format = Documenter.HTML(edit_link = nothing, disable_git = true)
        Documenter.makedocs(; root = dir, format, sitename = "WaterWaveBase", remotes = nothing,
                            doctest = :only, modules = [WaterWaveBase])
    end
    readme = read(joinpath(pkgdir(WaterWaveBase), "README.md"), String)
    examples = filter(block -> !occursin("Pkg.", block[1]), collect(eachmatch(r"```julia\n(.*?)```"s, readme)))
    @test !isempty(examples)
    for example in examples
        @test (include_string(Module(), example[1], "README.md"); true)
    end
end

@testset "A domain fits on one line" begin
    box = PeriodicBoxDomain(8, 32)
    @test string(box) == "PeriodicBoxDomain{1, Float64}(lengths=(8.0,), sizes=(32,), depth=Inf, g=1.0, density=1.0)"
    tank = BoundedBasinDomain(((0, 4), (-1, 1)); depth = 1)
    coast = CoastalGridDomain(((0, 4),))
    for d in (box, tank, coast)
        @test !occursin('\n', string(d))
        @test occursin("density=$(d.density)", string(d))
    end
end

@testset "Errors identify the input and give a remedy" begin
    @test_throws ["density = -2", "finite positive"] phase_speed(0, Inf, 1; density = -2)
    @test_throws ["surface_tension = -1", "⩾ 0"] group_speed(0, 1, 1; surface_tension = -1)
    # Without the density a ripple of 17 mm would run at 5.2 m/s instead of 0.23 m/s.
    for f in (linear_dispersion, phase_speed, group_speed, wavenumber)
        @test_throws ["density", "fresh_water_density()"] f(370, Inf, 9.81; surface_tension = water_surface_tension())
    end
    @test_throws [":polar", ":spherical"] CoastalGridDomain(((0, 1),); coordinates = :polar)
    @test_throws ["WaterWaveBase.domain", "Int", "Define"] domain(42)
end

Aqua.test_all(WaterWaveBase)

end

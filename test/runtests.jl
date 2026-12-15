using Test
using GrADSDatasets
using YAXArrays
using Dates

include("cases.jl")

const REF = joinpath(@__DIR__, "reference")

function read_reference(name)
    fields = Dict{Tuple{String,Int,Int,Int},Vector{Float64}}()
    coords = Dict{String,Vector{Float64}}()
    times = Dict{Int,String}()
    lines = readlines(joinpath(REF, name * ".txt"))
    i = 1
    parsevals(l) = [t == "U" ? NaN : parse(Float64, t) for t in split(l)]
    while i <= length(lines)
        p = split(lines[i])
        if p[1] == "F"
            fields[(String(p[2]), parse(Int, p[3]), parse(Int, p[4]), parse(Int, p[5]))] = parsevals(lines[i+1])
            i += 2
        elseif p[1] == "C"
            coords[String(p[2])] = parsevals(lines[i+1])
            i += 2
        elseif p[1] == "T"
            times[parse(Int, p[2])] = String(p[3])
            i += 1
        else
            i += 1
        end
    end
    fields, coords, times
end

const MON = ["JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP", "OCT", "NOV", "DEC"]
function grads_timestr(d)
    hh = lpad(Dates.hour(d), 2, '0'); mi = Dates.minute(d)
    hm = mi == 0 ? hh : hh * ":" * lpad(mi, 2, '0')
    string(hm, "Z", lpad(Dates.day(d), 2, '0'), MON[Dates.month(d)], lpad(Dates.year(d), 4, '0'))
end

same(a, b, atol) = (isnan(b) && ismissing(a)) ||
                   (!ismissing(a) && !isnan(b) && isapprox(Float64(a), b; rtol=2e-6, atol=atol))

# GrADS quirk: with a monthly TDEF that starts on day 31, GrADS maps "set t 2"
# (31feb -> 03MAR) back to record 3 when displaying. This package returns record t
# for index t, so these steps are checked against the file layout instead.
const GRADS_QUIRK_STEPS = Dict("monthly31" => (2, 4))

dir = mktempdir()
ctlpaths = Dict(tc.name => setup_case(tc, dir) for tc in CASES)

@testset "GrADSDatasets" begin
    for tc in CASES
        @testset "$(tc.name)" begin
            fields, coords, times = read_reference(tc.name)
            ds = open_dataset(ctlpaths[tc.name])      # backend picked from the .ctl extension
            g = GrADSDataset(ctlpaths[tc.name])
            ctl = g.ctl
            hase = ctl.has_edef
            nbad = 0
            for ((name, z, t, e), ref) in fields
                v = ctl.vars[findfirst(x -> x.name == name, ctl.vars)]
                cube = ds.cubes[Symbol(name)]
                idx = (v.levs > 0 ? (z,) : ())..., t, (hase ? (e,) : ())...
                ours = vec(collect(cube.data[:, :, idx...]))
                if t in get(GRADS_QUIRK_STEPS, tc.name, ())
                    # record t starts at word (t-1)*24 in the counter-filled file
                    exp = [k % 13 == 5 || k % 29 == 7 ? missing : Float32(k) for k in (t-1)*24:(t*24-1)]
                    @test isequal(ours, exp)
                    continue
                end
                # absolute tolerance relative to the field magnitude: GrADS rounds rotated winds
                # to single precision on display, and u*cos(w)-v*sin(w) cancels strongly
                atol = 5e-7 * maximum(abs, filter(!isnan, ref); init=1.0)
                ok = all(same.(ours, ref, atol))
                ok || (nbad += 1; @info "mismatch" tc.name name z t e ours ref)
                @test ok
            end
            # coordinates
            if haskey(coords, "lon")
                @test collect(ds.axes[:lon]) ≈ coords["lon"]
                @test collect(ds.axes[:lat]) ≈ coords["lat"]
            end
            if haskey(coords, "lev") && haskey(ds.axes, :lev)
                @test collect(ds.axes[:lev]) ≈ coords["lev"]
            end
            # time labels
            tax = collect(ds.axes[:time])
            for (t, s) in times
                @test grads_timestr(tax[t]) == s
            end
        end
    end

    @testset "partial reads" begin
        for name in ("basic", "seq_be", "int16", "var_t", "tmpl_daily", "ens_tmpl", "pdef_lccr", "pdef_general")
            ds = open_dataset(ctlpaths[name])
            for (k, cube) in ds.cubes
                full = collect(cube.data)
                nx, ny = size(full, 1), size(full, 2)
                rest = ntuple(d -> size(full, d + 2), ndims(full) - 2)
                last_idx = map(n -> n, rest)
                @test isequal(collect(cube.data[2:nx-1, 2:ny-1, last_idx...]), full[2:nx-1, 2:ny-1, last_idx...])
                @test isequal(collect(cube.data[nx:-2:1, 1:2:ny, last_idx...]), full[nx:-2:1, 1:2:ny, last_idx...])
                @test isequal(cube.data[nx, 1, last_idx...], full[nx, 1, last_idx...])
                sub = collect(cube.data[1:3, 2, ntuple(d -> 1:rest[d], length(rest))...])
                @test isequal(sub, full[1:3, 2, ntuple(d -> 1:rest[d], length(rest))...])
            end
        end
    end

    @testset "pdef native grid" begin
        a = open_dataset(GrADSDataset(ctlpaths["pdef_lccr"]; pdef=:native))
        b = open_dataset(ctlpaths["native_lccr"])
        for v in (:uu, :vv, :t)
            @test isequal(collect(a.cubes[v].data), collect(b.cubes[v].data))
        end
        @test size(a.cubes[:uu]) == (30, 25, 2, 2)
        @test !haskey(a.axes, :lon)
    end

    @testset "metadata" begin
        ds = open_dataset(ctlpaths["basic"])
        @test ds.properties["title"] == "basic layout test"
        @test ds.properties["source"] == "synthetic"
        @test ds.cubes[:t].properties["units"] == "K"
        @test ds.cubes[:t].properties["long_name"] == "temperature"
        @test haskey(ds.cubes, :hum)                       # q=>hum alias
        @test size(ds.cubes[:hum]) == (6, 4, 2, 4)         # 2 of 3 levels -> lev_2
        @test collect(ds.axes[:lev_2]) == [1000.0, 500.0]
        @test eltype(ds.cubes[:t]) == Union{Missing,Float32}
        e = open_dataset(ctlpaths["ens_tmpl"])
        @test collect(e.axes[:ens]) == ["m01", "m02", "m03"]
        @test eltype(open_dataset(ctlpaths["int16"]).cubes[:a]) == Union{Missing,Int16}
    end

    @testset "time and template helpers" begin
        c = GrADSDatasets
        @test c.parse_gtime("00:00Z02JAN0001") == c.GDate(1, 1, 2, 0, 0)
        @test c.parse_gtime("3jan89") == c.GDate(1989, 1, 3, 0, 0)
        @test c.parse_gtime("jan1880") == c.GDate(1880, 1, 1, 0, 0)
        @test c.parse_gtime("12:30z5mar2001") == c.GDate(2001, 3, 5, 12, 30)
        @test c.parse_gincr("1dy12hr") == (0, 0, 1, 12, 0)
    end
end

# Regenerate test/reference/*.txt by running GrADS (needs the `grads` executable).
#
#   GRADS=/path/to/grads julia --project test/make_reference.jl
#
# The reference files store what GrADS itself shows for every variable, level,
# time and ensemble member of each test case, plus its coordinates and time labels.

using GrADSDatasets
include("cases.jl")

const GRADS = get(ENV, "GRADS", "grads")
const OUT = joinpath(@__DIR__, "reference")

function grads_script(ctl::GrADSDatasets.GrADSCtl, ctlpath)
    nx, ny = ctl.xdef.n, ctl.ydef.n
    io = IOBuffer()
    println(io, "function main()")
    println(io, "'open $ctlpath'")
    println(io, "'set gxout print'")
    println(io, "'set prnopts %.10e 1 1'")
    for e in 1:length(ctl.edef), t in 1:ctl.tdef.n
        println(io, "'set e $e'")
        println(io, "'set t $t'")
        for v in ctl.vars
            for z in 1:max(v.levs, 1)
                println(io, "'set x 1 $nx'")
                println(io, "'set y 1 $ny'")
                println(io, "'set z $z'")
                println(io, "'d $(lowercase(v.name))'")
                println(io, "say '@@F $(v.name) $z $t $e'")
                println(io, "say result")
            end
        end
    end
    for t in 1:ctl.tdef.n
        println(io, "'set t $t'")
        println(io, "'q time'")
        println(io, "say '@@T $t'")
        println(io, "say result")
    end
    println(io, "'set t 1'")
    println(io, "'set e 1'")
    println(io, "'set z 1'")
    println(io, "'set x 1 $nx'")
    println(io, "'set y 1'")
    println(io, "'d lon'")
    println(io, "say '@@C lon'")
    println(io, "say result")
    println(io, "'set x 1'")
    println(io, "'set y 1 $ny'")
    println(io, "'d lat'")
    println(io, "say '@@C lat'")
    println(io, "say result")
    if ctl.zdef.n > 1
        println(io, "'set y 1'")
        println(io, "'set z 1 $(ctl.zdef.n)'")
        println(io, "'d lev'")
        println(io, "say '@@C lev'")
        println(io, "say result")
    end
    println(io, "'quit'")
    String(take!(io))
end

function parse_grads_output(out::String)
    lines = split(out, '\n')
    fields = Dict{Tuple{String,Int,Int,Int},Vector{Float64}}()
    coords = Dict{String,Vector{Float64}}()
    times = Dict{Int,String}()
    i = 1
    readgrid(i) = begin
        while i <= length(lines) && !startswith(lines[i], "Printing Grid")
            i += 1
        end
        i > length(lines) && error("no grid")
        m = match(r"Printing Grid -- (\d+) Values -- Undef = (\S+)", lines[i])
        n = parse(Int, m.captures[1]); u = parse(Float64, m.captures[2])
        vals = Float64[]
        i += 1
        while length(vals) < n
            for tok in split(lines[i])
                x = parse(Float64, tok)
                push!(vals, x == u ? NaN : x)
            end
            i += 1
        end
        vals, i
    end
    while i <= length(lines)
        l = lines[i]
        if startswith(l, "@@F")
            _, name, z, t, e = split(l)
            vals, i = readgrid(i + 1)
            fields[(String(name), parse(Int, z), parse(Int, t), parse(Int, e))] = vals
        elseif startswith(l, "@@C")
            name = String(split(l)[2])
            vals, i = readgrid(i + 1)
            coords[name] = vals
        elseif startswith(l, "@@T")
            t = parse(Int, split(l)[2])
            m = match(r"Time (?:is|=) (\S+)", lines[i+1])
            times[t] = m.captures[1]
            i += 2
        else
            i += 1
        end
    end
    fields, coords, times
end

fmt(x) = isnan(x) ? "U" : string(x)

function make_reference(tc::TestCase, dir)
    ctlpath = setup_case(tc, dir)
    ctl = GrADSDatasets.parse_ctl(ctlpath)
    gs = joinpath(dir, tc.name * ".gs")
    write(gs, grads_script(ctl, ctlpath))
    out = withenv("GAUDPT" => get(ENV, "GAUDPT", "")) do
        read(pipeline(`$GRADS -blc "run $gs"`; stderr=devnull), String)
    end
    occursin("Open Error", out) && error("GrADS could not open $(tc.name):\n$out")
    fields, coords, times = parse_grads_output(out)
    mkpath(OUT)
    open(joinpath(OUT, tc.name * ".txt"), "w") do io
        for k in sort(collect(keys(fields)))
            v = fields[k]
            println(io, "F ", join(k, ' '), " ", length(v))
            println(io, join(fmt.(v), ' '))
        end
        for k in sort(collect(keys(coords)))
            v = coords[k]
            println(io, "C ", k, " ", length(v))
            println(io, join(fmt.(v), ' '))
        end
        for t in sort(collect(keys(times)))
            println(io, "T ", t, " ", times[t])
        end
    end
    println(tc.name, ": ", length(fields), " fields")
end

dir = get(ENV, "CASEDIR", mktempdir())
for tc in CASES
    make_reference(tc, dir)
end

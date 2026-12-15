# Synthetic GrADS test cases.
#
# Each data file is filled with a counter sequence (every word gets a unique value,
# with undefs and NaNs sprinkled in), so any mistake in offsets, byte order, headers
# or templates shows up as wrong values. Reference values were produced by GrADS 2.3
# itself (see make_reference.jl) and are stored in test/reference/.

struct DataFile
    rel::String          # path relative to the case directory
    T::DataType
    big::Bool
    nwords::Int
    base::Int
    sprinkle::Bool
end
DataFile(rel, T, big; nwords=60_000, base=0, sprinkle=true) = DataFile(rel, T, big, nwords, base, sprinkle)

struct TestCase
    name::String
    ctl::String
    files::Vector{DataFile}
    extra::Vector{Pair{String,Function}}   # extra files: rel path => writer(path)
end
TestCase(name, ctl, files) = TestCase(name, ctl, files, Pair{String,Function}[])

function counter_value(::Type{T}, k::Int, base::Int, sprinkle::Bool, undef) where {T}
    if T == Float32
        sprinkle && k % 13 == 5 && return Float32(undef)
        sprinkle && k % 29 == 7 && return NaN32
        return Float32(base + k)
    elseif T == UInt8
        sprinkle && k % 13 == 5 && return UInt8(undef)
        return UInt8(10 + k % 200)
    elseif T == UInt16
        sprinkle && k % 13 == 5 && return UInt16(undef)
        return UInt16(10 + (base + k) % 30000)
    elseif T == Int16
        sprinkle && k % 13 == 5 && return Int16(undef)
        return Int16((base + k) % 30000 - 15000)
    elseif T == Int32
        sprinkle && k % 13 == 5 && return Int32(undef)
        return Int32(base + k - 100000)
    end
end

function write_datafile(path, f::DataFile, undef)
    mkpath(dirname(path))
    a = [counter_value(f.T, k, f.base, f.sprinkle, undef) for k in 0:f.nwords-1]
    hostbig = ENDIAN_BOM == 0x01020304
    f.big != hostbig && (a = bswap.(a))
    open(io -> write(io, a), path, "w")
end

function undef_of(ctl::String)
    m = match(r"(?im)^\s*undef\s+(\S+)", ctl)
    parse(Float64, m.captures[1])
end

"Create all files of a test case under `dir`; returns the ctl path."
function setup_case(tc::TestCase, dir::String)
    cdir = joinpath(dir, tc.name)
    mkpath(cdir)
    ctlpath = joinpath(cdir, tc.name * ".ctl")
    write(ctlpath, tc.ctl)
    u = undef_of(tc.ctl)
    for f in tc.files
        write_datafile(joinpath(cdir, f.rel), f, u)
    end
    for (rel, w) in tc.extra
        p = joinpath(cdir, rel)
        mkpath(dirname(p))
        w(p)
    end
    ctlpath
end

# --- helpers for PDEF supplementary files -----------------------------------
function write_records(path, grids; seq::Bool, big::Bool)
    hostbig = ENDIAN_BOM == 0x01020304
    sw(a) = big != hostbig ? bswap.(a) : a
    open(path, "w") do io
        for g in grids
            seq && write(io, sw([Int32(sizeof(g))]))
            write(io, sw(g))
            seq && write(io, sw([Int32(sizeof(g))]))
        end
    end
end

function bilin_grids(nx, ny, isz, jsz)
    fi = Float32[]; fj = Float32[]; fw = Float32[]
    for y in 1:ny, x in 1:nx
        i = 1 + (x - 1) * (isz - 1.5) / (nx - 1) + 0.13 * (y - 1)
        j = 1 + (y - 1) * (jsz - 1.5) / (ny - 1) + 0.07 * (x - 1)
        if (x + y) % 9 == 0
            i = -999.0
        end
        push!(fi, i); push!(fj, j)
        push!(fw, (x * y) % 7 == 3 ? -999.0f0 : Float32(0.1 * (x - y)))
    end
    [fi, fj, fw]
end

function general_grids(nx, ny, isz, jsz, num)
    grids = Any[]
    n = isz * jsz
    for m in 1:num
        idx = Int32[]; w = Float32[]
        for y in 1:ny, x in 1:nx
            k = ((x * 7 + y * 13 + m * 5) % n) + 1
            if (x + 2y + m) % 11 == 0
                k = -999
            end
            push!(idx, Int32(k)); push!(w, Float32(m + 0.5 * x / nx))
        end
        push!(grids, idx); push!(grids, w)
    end
    push!(grids, Float32[((x + y) % 5 == 0 ? 0.3f0 : 0.0f0) for y in 1:ny for x in 1:nx])
    grids
end

const LEV3 = "ZDEF 3 LEVELS 1000 500 100\n"

const CASES = TestCase[
    TestCase("basic", """
DSET ^basic.dat
TITLE basic layout test
UNDEF -999.0
OPTIONS little_endian yrev zrev
FILEHEADER 16
THEADER 8
XYHEADER 12
XYTRAILER 4
TRAILERBYTES 8
XDEF 6 LINEAR 0 60
YDEF 4 LEVELS -60 -20
 20 60
$(LEV3)TDEF 4 LINEAR 00Z01JAN2000 6hr
@ t String units K
@ global String source synthetic
* a comment
VARS 3
ps 0 99 surface pressure
t 3 99 temperature
q=>hum 2 99 humidity
ENDVARS
""", [DataFile("basic.dat", Float32, false)]),

    TestCase("seq_be", """
DSET ^seq.dat
UNDEF 1e20
OPTIONS sequential big_endian
THEADER 8
XDEF 6 LINEAR 0 60
YDEF 4 LINEAR -45 30
$(LEV3)TDEF 3 LINEAR 12Z31DEC1999 1dy
VARS 3
ps 0 99 surface pressure
t 3 99 temperature
q 2 99 humidity
ENDVARS
""", [DataFile("seq.dat", Float32, true)]),

    TestCase("uint8", """
DSET ^u8.dat
UNDEF 7
OPTIONS big_endian
XYHEADER 8
THEADER 8
XDEF 6 LINEAR 0 60
YDEF 4 LINEAR -45 30
$(LEV3)TDEF 3 LINEAR 00Z01JAN2000 1hr
VARS 2
a 0 -1,40,1 byte var
b 3 -1,40,1 byte var 3d
ENDVARS
""", [DataFile("u8.dat", UInt8, true)]),

    TestCase("uint16", """
DSET ^u16.dat
UNDEF 7
OPTIONS big_endian sequential
XYHEADER 8
XDEF 6 LINEAR 0 60
YDEF 4 LINEAR -45 30
$(LEV3)TDEF 3 LINEAR 00Z01JAN2000 1hr
VARS 2
a 0 -1,40,2 uint16
b 3 -1,40,2 uint16 3d
ENDVARS
""", [DataFile("u16.dat", UInt16, true)]),

    TestCase("int16", """
DSET ^i16.dat
UNDEF 7
OPTIONS little_endian yrev
THEADER 4
XDEF 6 LINEAR 0 60
YDEF 4 LINEAR -45 30
$(LEV3)TDEF 3 LINEAR 00Z01JAN2000 1hr
VARS 2
a 0 -1,40,2,-1 int16
b 3 -1, 40, 2, -1 int16 3d
ENDVARS
""", [DataFile("i16.dat", Int16, false)]),

    TestCase("int32", """
DSET ^i32.dat
UNDEF 7
OPTIONS big_endian zrev
FILEHEADER 12
XDEF 6 LINEAR 0 60
YDEF 4 LINEAR -45 30
$(LEV3)TDEF 3 LINEAR 00Z01JAN2000 1hr
VARS 2
a 0 -1,40,4 int32
b 3 -1,40,4 int32 3d
ENDVARS
""", [DataFile("i32.dat", Int32, true)]),

    TestCase("var_t", """
DSET ^vt.dat
UNDEF -999
OPTIONS little_endian
FILEHEADER 8
XDEF 6 LINEAR 0 60
YDEF 4 LINEAR -45 30
$(LEV3)TDEF 4 LINEAR 00Z01JAN2000 1dy
EDEF 2 NAMES r1 r2
VARS 3
a 0 -1,20 var-t transposed 2d
b 3 -1,20 var-t transposed 3d
c 3 -1,20 another
ENDVARS
""", [DataFile("vt.dat", Float32, false)]),

    TestCase("tmpl_daily", """
DSET ^tmpl/d_%y4%m2%d2.dat
UNDEF -999
OPTIONS template big_endian
XDEF 6 LINEAR 0 60
YDEF 4 LINEAR -45 30
$(LEV3)TDEF 10 LINEAR 18Z30DEC1999 6hr
VARS 2
ps 0 99 surface pressure
t 3 99 temperature
ENDVARS
""", [DataFile("tmpl/d_19991230.dat", Float32, true; base=100000),
      DataFile("tmpl/d_19991231.dat", Float32, true; base=200000),
      # 20000101 intentionally missing -> undef
      DataFile("tmpl/d_20000102.dat", Float32, true; base=400000)]),

    TestCase("tmpl_chsub", """
DSET ^chs_%ch.dat
CHSUB 1 3 part1  4 * part2
UNDEF -999
OPTIONS template little_endian
XDEF 6 LINEAR 0 60
YDEF 4 LINEAR -45 30
$(LEV3)TDEF 6 LINEAR jan2000 1mo
VARS 1
t 3 99 temperature
ENDVARS
""", [DataFile("chs_part1.dat", Float32, false; base=100000),
      DataFile("chs_part2.dat", Float32, false; base=200000)]),

    TestCase("tmpl_fcst", """
DSET ^fc/f%iy4%im2%id2%ih2_%f3.dat
UNDEF -999
OPTIONS template little_endian
XDEF 6 LINEAR 0 60
YDEF 4 LINEAR -45 30
$(LEV3)TDEF 5 LINEAR 00Z1jan2000 12hr
VARS 1
t 3 99 temperature
ENDVARS
""", [DataFile("fc/f2000010100_$(lpad(h, 3, '0')).dat", Float32, false; base=100000 * (k + 1))
      for (k, h) in enumerate(0:12:48)]),

    TestCase("tmpl_julian", """
DSET ^tj/x_%y4%j3_%tm2_%h2.dat
UNDEF -999
OPTIONS template little_endian
XDEF 6 LINEAR 0 60
YDEF 4 LINEAR -45 30
ZDEF 1 LINEAR 1 1
TDEF 4 LINEAR 00z30dec2000 12hr
VARS 1
t 0 99 temperature
ENDVARS
""", [DataFile("tj/x_2000365_00_00.dat", Float32, false; base=100000),
      DataFile("tj/x_2000365_01_12.dat", Float32, false; base=200000),
      DataFile("tj/x_2000366_02_00.dat", Float32, false; base=300000),
      DataFile("tj/x_2000366_03_12.dat", Float32, false; base=400000)]),

    TestCase("ens_tmpl", """
DSET ^ens/%e_%y4%m2.dat
UNDEF -999
OPTIONS template big_endian
XDEF 6 LINEAR 0 60
YDEF 4 LINEAR -45 30
$(LEV3)TDEF 3 LINEAR jan2001 1mo
EDEF 3 NAMES m01 m02
 m03
VARS 2
ps 0 99 surface pressure
t 3 99 temperature
ENDVARS
""", [DataFile("ens/$(m)_2001$(lpad(mo, 2, '0')).dat", Float32, true; base=100000 * (3(i - 1) + mo))
      for (i, m) in enumerate(("m01", "m02", "m03")) for mo in 1:3]),

    TestCase("ens_expanded", """
DSET ^ens2/%e.dat
UNDEF -999
OPTIONS template little_endian
XDEF 6 LINEAR 0 60
YDEF 4 LINEAR -45 30
$(LEV3)TDEF 4 LINEAR 00z1jan2000 1dy
EDEF 2
c00 4 00z1jan2000
p01 2 00z2jan2000
ENDEDEF
VARS 1
t 3 99 temperature
ENDVARS
""", [DataFile("ens2/c00.dat", Float32, false; base=100000),
      DataFile("ens2/p01.dat", Float32, false; base=200000)]),

    TestCase("ens_single_file", """
DSET ^ens1.dat
UNDEF -999
OPTIONS little_endian
XDEF 6 LINEAR 0 60
YDEF 4 LINEAR -45 30
$(LEV3)TDEF 3 LINEAR 00z1jan2000 1dy
EDEF 2 NAMES a b
VARS 2
ps 0 99 surface pressure
t 3 99 temperature
ENDVARS
""", [DataFile("ens1.dat", Float32, false)]),

    TestCase("cal365", """
DSET ^c365/d%y4%m2%d2.dat
UNDEF -999
OPTIONS template little_endian 365_day_calendar
XDEF 6 LINEAR 0 60
YDEF 4 LINEAR -45 30
ZDEF 1 LINEAR 1 1
TDEF 4 LINEAR 00z27feb2004 1dy
VARS 1
t 0 99 temperature
ENDVARS
""", [DataFile("c365/d$(d).dat", Float32, false; base=100000 * k)
      for (k, d) in enumerate(("20040227", "20040228", "20040301", "20040302"))]),

    TestCase("monthly31", """
DSET ^m31.dat
UNDEF -999
OPTIONS little_endian
XDEF 6 LINEAR 0 60
YDEF 4 LINEAR -45 30
ZDEF 1 LINEAR 1 1
TDEF 5 LINEAR 12:30Z31jan1999 1mo
VARS 1
t 0 99 temperature
ENDVARS
""", [DataFile("m31.dat", Float32, false)]),

    TestCase("gauss", """
DSET ^g.dat
UNDEF -999
OPTIONS little_endian
XDEF 5 LEVELS 0 10 20 35 50
YDEF 6 GAUST62 45
ZDEF 2 LINEAR 100 100
TDEF 2 LINEAR 00z1jan2000 1yr
VARS 1
t 2 99 temperature
ENDVARS
""", [DataFile("g.dat", Float32, false)]),

    # ---------------- PDEF ----------------
    TestCase("pdef_nps", """
DSET ^nps.dat
UNDEF -999
OPTIONS little_endian
PDEF 25 20 nps 13 30 -105 190.5
XDEF 37 LINEAR -180 10
YDEF 10 LINEAR 0 10
ZDEF 2 LEVELS 850 500
TDEF 2 LINEAR 00z1jan2000 6hr
VARS 3
u 2 33,100 u wind
v 2 34,100 v wind
t 0 99 temperature
ENDVARS
""", [DataFile("nps.dat", Float32, false; sprinkle=false)]),

    TestCase("pdef_sps", """
DSET ^sps.dat
UNDEF -999
OPTIONS big_endian
PDEF 25 20 sps 13 10 -105 -190.5
XDEF 37 LINEAR -180 10
YDEF 10 LINEAR -90 10
ZDEF 1 LEVELS 850
TDEF 1 LINEAR 00z1jan2000 6hr
VARS 2
u 0 33,100 u wind
v 0 34,100 v wind
ENDVARS
""", [DataFile("sps.dat", Float32, true; sprinkle=false)]),

    TestCase("pdef_lccr", """
DSET ^lcc.dat
UNDEF -999
OPTIONS little_endian
PDEF 30 25 lccr 30 -100 15 12 30 60 -100 200000 200000
XDEF 41 LINEAR -140 2
YDEF 21 LINEAR 15 2
ZDEF 2 LEVELS 850 500
TDEF 2 LINEAR 00z1jan2000 6hr
VECTORPAIRS uu,vv
VARS 3
uu 2 99 u wind
vv 2 99 v wind
t 2 99 temperature
ENDVARS
""", [DataFile("lcc.dat", Float32, false)]),

    TestCase("pdef_lcc", """
DSET ^../pdef_lccr/lcc.dat
UNDEF -999
OPTIONS little_endian
PDEF 30 25 lcc 30 -100 15 12 30 60 -100 200000 200000
XDEF 41 LINEAR -140 2
YDEF 21 LINEAR 15 2
ZDEF 2 LEVELS 850 500
TDEF 2 LINEAR 00z1jan2000 6hr
VECTORPAIRS uu,vv
VARS 3
uu 2 99 u wind
vv 2 99 v wind
t 2 99 temperature
ENDVARS
""", DataFile[]),

    TestCase("pdef_rotllr", """
DSET ^rot.dat
UNDEF -999
OPTIONS little_endian
PDEF 30 20 rotllr -170 43 0.5 0.5 -7 -5
XDEF 31 LINEAR -10 1
YDEF 21 LINEAR 40 1
ZDEF 1 LEVELS 850
TDEF 1 LINEAR 00z1jan2000 6hr
VECTORPAIRS u,v
VARS 2
u 0 99 u wind
v 0 99 v wind
ENDVARS
""", [DataFile("rot.dat", Float32, false; sprinkle=false)]),

    TestCase("pdef_rotll", """
DSET ^../pdef_rotllr/rot.dat
UNDEF -999
OPTIONS little_endian
PDEF 30 20 rotll -170 43 0.5 0.5 -7 -5
XDEF 31 LINEAR -10 1
YDEF 21 LINEAR 40 1
ZDEF 1 LEVELS 850
TDEF 1 LINEAR 00z1jan2000 6hr
VECTORPAIRS u,v
VARS 2
u 0 99 u wind
v 0 99 v wind
ENDVARS
""", DataFile[]),

    TestCase("pdef_etau", """
DSET ^eta.dat
UNDEF -999
OPTIONS little_endian
PDEF 30 20 eta.u -97 41 0.5 0.5
XDEF 41 LINEAR -110 0.75
YDEF 21 LINEAR 35 0.6
ZDEF 1 LEVELS 850
TDEF 1 LINEAR 00z1jan2000 6hr
VARS 3
u 0 33,105 u wind
v 0 34,105 v wind
t 0 99 temperature
ENDVARS
""", [DataFile("eta.dat", Float32, false; sprinkle=false)]),

    TestCase("pdef_pse", """
DSET ^pse.dat
UNDEF -999
OPTIONS little_endian
PDEF 30 30 pse 60 -45 15 15 200 200 1
XDEF 37 LINEAR 0 10
YDEF 10 LINEAR 40 5
ZDEF 1 LEVELS 850
TDEF 1 LINEAR 00z1jan2000 6hr
VARS 1
t 0 99 temperature
ENDVARS
""", [DataFile("pse.dat", Float32, false; sprinkle=false)]),

    TestCase("pdef_ops", """
DSET ^ops.dat
UNDEF -999
OPTIONS little_endian
PDEF 26 16 ops 40.0 -100.0 90000.0 90000.0 14.0 9.0 180000.0 180000.0
XDEF 41 LINEAR -130 1.5
YDEF 21 LINEAR 25 1.5
ZDEF 1 LEVELS 850
TDEF 1 LINEAR 00z1jan2000 6hr
VARS 1
t 0 99 temperature
ENDVARS
""", [DataFile("ops.dat", Float32, false; sprinkle=false)]),

    TestCase("pdef_bilin", """
DSET ^bil.dat
UNDEF -999
OPTIONS little_endian
PDEF 12 10 bilin stream binary-little ^bil.pdef
XDEF 8 LINEAR 0 1
YDEF 6 LINEAR 0 1
ZDEF 1 LEVELS 850
TDEF 2 LINEAR 00z1jan2000 6hr
VECTORPAIRS u,v
VARS 3
u 0 99 u
v 0 99 v
t 0 99 t
ENDVARS
""", [DataFile("bil.dat", Float32, false)],
        ["bil.pdef" => p -> write_records(p, bilin_grids(8, 6, 12, 10); seq=false, big=false)]),

    TestCase("pdef_bilin_seq", """
DSET ^bils.dat
UNDEF -999
OPTIONS big_endian
PDEF 12 10 bilin sequential binary-big ^bils.pdef
XDEF 8 LINEAR 0 1
YDEF 6 LINEAR 0 1
ZDEF 1 LEVELS 850
TDEF 1 LINEAR 00z1jan2000 6hr
VARS 1
t 0 99 t
ENDVARS
""", [DataFile("bils.dat", Float32, true)],
        ["bils.pdef" => p -> write_records(p, bilin_grids(8, 6, 12, 10); seq=true, big=true)]),

    TestCase("pdef_general", """
DSET ^gen.dat
UNDEF -999
OPTIONS little_endian
PDEF 12 10 general 4 sequential binary-big ^gen.pdef
XDEF 8 LINEAR 0 1
YDEF 6 LINEAR 0 1
ZDEF 2 LEVELS 850 500
TDEF 2 LINEAR 00z1jan2000 6hr
VECTORPAIRS u,v
VARS 3
u 2 99 u
v 2 99 v
t 0 99 t
ENDVARS
""", [DataFile("gen.dat", Float32, false)],
        ["gen.pdef" => p -> write_records(p, general_grids(8, 6, 12, 10, 4); seq=true, big=true)]),

    TestCase("pdef_file", """
DSET ^lp.dat
UNDEF -999
OPTIONS little_endian
PDEF 20 1 file 1 stream binary ^lp.pdef
XDEF 8 LINEAR 0 1
YDEF 6 LINEAR 0 1
ZDEF 1 LEVELS 850
TDEF 3 LINEAR 00z1jan2000 1mo
VARS 1
ndvi 0 99 vector of land points
ENDVARS
""", [DataFile("lp.dat", Float32, false)],
        ["lp.pdef" => p -> write_records(p, Any[
            Int32[((x + y) % 3 == 0) ? -999 : ((x * 3 + y) % 20) + 1 for y in 1:6 for x in 1:8],
            Float32[1.0 for _ in 1:48], zeros(Float32, 48)]; seq=false, big=ENDIAN_BOM == 0x01020304)]),

    # native-grid twins (no PDEF) used to check pdef=:native
    TestCase("native_lccr", """
DSET ^../pdef_lccr/lcc.dat
UNDEF -999
OPTIONS little_endian
XDEF 30 LINEAR 1 1
YDEF 25 LINEAR 1 1
ZDEF 2 LEVELS 850 500
TDEF 2 LINEAR 00z1jan2000 6hr
VARS 3
uu 2 99 u wind
vv 2 99 v wind
t 2 99 temperature
ENDVARS
""", DataFile[]),
]

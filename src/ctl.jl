# Parser for GrADS data descriptor (.ctl) files, following gaddes.c

"Axis definition from XDEF/YDEF/ZDEF."
struct AxisDef
    n::Int
    mapping::String               # "linear", "levels", or a gaussian table name
    values::Vector{Float64}
end

"One variable record between VARS and ENDVARS."
mutable struct VarDef
    name::String                  # name exposed to the user (alias if `a=>b`)
    sdfname::String
    levs::Int
    levcodes::Vector{Float64}     # extra comma separated values of the levs field
    units::Vector{Float64}        # units field (letters x,y,z,t,e → -100..-104)
    description::String
    var_t::Bool                   # units -1,20 : VAR and T transposed
    dfrm::Int                     # 0 float32, 1 uint8, 2 uint16, -2 int16, 4 int32
    vecpair::Int
    isu::Bool
end

struct EnsDef
    name::String
    length::Int
    gt::Int                       # index of the initial time on the TDEF axis
end

struct PDef
    isize::Int
    jsize::Int
    kind::String                  # nps sps lcc lccr eta.u pse ops bilin file general rotll rotllr
    vals::Vector{Float64}
    fileformat::Symbol            # :stream / :sequential (bilin/file/general)
    byteorder::Symbol             # :native / :big / :little
    fname::String
end

struct ChSub
    t1::Int
    t2::Int                       # -99 = open ended
    str::String
end

struct GrADSCtl
    path::String
    dset::String
    title::String
    undef::Float64
    dtype::String
    sequential::Bool
    yrev::Bool
    zrev::Bool
    template::Bool
    cal365::Bool
    bigendian::Bool               # byte order of the data file
    fileheader::Int               # bytes
    xyheader::Int                 # bytes
    xytrailer::Int                # bytes
    theader::Int                  # bytes
    trailerbytes::Int             # bytes
    toff::Int
    xdef::AxisDef
    ydef::AxisDef
    zdef::AxisDef
    tdef::TDef
    edef::Vector{EnsDef}
    has_edef::Bool
    pdef::Union{Nothing,PDef}
    chsub::Vector{ChSub}
    vars::Vector{VarDef}
    attrs::Dict{String,Vector{Pair{String,Any}}}   # keys: "global", "lon", ..., lowercase var names
    vectorpairs::Vector{Tuple{String,String}}
end

# ---------------------------------------------------------------------------

"Expand a `^` (relative to the ctl file) or `\$VAR` path as GrADS' fnmexp does."
function expand_fname(s::AbstractString, ctlpath::AbstractString)
    if startswith(s, "^")
        return joinpath(dirname(abspath(ctlpath)), s[2:end])
    elseif startswith(s, "\$")
        m = match(r"^\$([^/]+)(.*)$", s)
        m === nothing && return s
        return get(ENV, m.captures[1], "") * m.captures[2]
    end
    return s
end

const _NUMCHARS = Set("0123456789.eE+-")

"Scan a comma separated list of numbers (and optionally x,y,z,t,e letters) at position i."
function scan_list(s::String, i::Int; letters::Bool=false, allow_empty::Bool=false)
    vals = Float64[]
    n = ncodeunits(s)
    skipsp(i) = (while i <= n && (s[i] == ' ' || s[i] == '\t'); i += 1; end; i)
    i = skipsp(i)
    while true
        i > n && error("Unexpected end of variable record: \"$s\"")
        c = s[i]
        if letters && c in ('x', 'y', 'z', 't', 'e') && (i == n || s[i+1] in (',', ' ', '\t'))
            push!(vals, Float64(-100 - findfirst(==(c), "xyzte") + 1))
            i += 1
        else
            j = i
            while j <= n && s[j] in _NUMCHARS
                j += 1
            end
            j == i && error("Cannot parse number in variable record: \"$s\"")
            v = tryparse(Float64, s[i:j-1])
            v === nothing && error("Cannot parse number \"$(s[i:j-1])\" in variable record: \"$s\"")
            push!(vals, v)
            i = j
        end
        i = skipsp(i)
        if i <= n && s[i] == ','
            i += 1
            while allow_empty && i <= n && s[i] == ','
                push!(vals, NaN)   # empty value (back to back commas)
                i += 1
            end
            i = skipsp(i)
        else
            break
        end
    end
    return vals, i
end

function parse_var(line::String)
    s = lstrip(line)
    s = String(s)
    m = match(r"^(\S+)", s)
    m === nothing && error("Invalid variable record: \"$line\"")
    tok = m.captures[1]
    if occursin("=>", tok)
        a, b = split(tok, "=>"; limit=2)
        sdf = replace(String(a), '~' => ' ')
        name = String(b)
    else
        sdf = String(tok)
        name = String(tok)
    end
    i = ncodeunits(tok) + 1
    levlist, i = scan_list(s, i; allow_empty=true)
    levs = round(Int, levlist[1])
    levcodes = levlist[2:end]
    n = ncodeunits(s)
    if i <= n && s[i] == 'a'
        _, i = scan_list(s, i + 1)   # additional grib2 codes: ignored
    end
    units, i = scan_list(s, i; letters=true)
    desc = i <= n ? strip(s[i:end]) : ""
    var_t = length(units) >= 2 && units[1] == -1 && units[2] == 20
    dfrm = 0
    if length(units) >= 2 && units[1] == -1
        if units[2] == 40
            length(units) >= 3 || error("Units -1,40 needs a data type argument: \"$line\"")
            if units[3] == 1
                dfrm = 1
            elseif units[3] == 2
                dfrm = (length(units) >= 4 && units[4] == -1) ? -2 : 2
            elseif units[3] == 4
                dfrm = 4
            else
                error("Unsupported data type code in \"$line\"")
            end
        elseif units[2] == 10 || units[2] == 30
            @warn "Units -1,$(Int(units[2])) is not supported by GrADS 2.x either; variable $name is read with the default X,Y,Z,VAR,T order."
        end
    end
    VarDef(name, sdf, levs, levcodes, units, String(desc), var_t, dfrm, -999, false)
end

function parse_attr!(attrs, line::String)
    s = strip(line)
    if startswith(s, "*:attr")
        s = strip(s[7:end])
    else
        s = strip(s[2:end])   # drop '@'
    end
    m = match(r"^(\S+)\s+(\S+)\s+(\S+)\s*(.*)$", s)
    if m === nothing
        @warn "Ignoring malformed attribute record: $line"
        return
    end
    target, typ, name, val = m.captures
    tl = lowercase(typ)
    v = if tl == "string"
        String(val)
    elseif tl in ("byte", "int16", "uint16", "int32", "uint32")
        something(tryparse(Int, strip(val)), String(val))
    elseif tl in ("float32", "float64", "float", "double")
        something(tryparse(Float64, strip(val)), String(val))
    else
        String(val)
    end
    push!(get!(attrs, lowercase(target), Pair{String,Any}[]), String(name) => v)
    nothing
end

"Read `n` numbers starting with the tokens `toks`, continuing on following lines."
function read_levels!(toks, lines, li, n)
    vals = Float64[]
    for t in toks
        push!(vals, parse(Float64, t))
    end
    while length(vals) < n
        li += 1
        li > length(lines) && error("Unexpected end of file while reading LEVELS")
        for t in split(strip(lines[li]), r"[\s,]+"; keepempty=false)
            push!(vals, parse(Float64, t))
        end
    end
    length(vals) > n && (vals = vals[1:n])
    return vals, li
end

function parse_axis(kw, toks, lines, li)
    n = parse(Int, toks[1])
    n < 1 && (n = 1)
    length(toks) >= 2 || error("$(uppercase(kw)) mapping missing")
    mapping = lowercase(toks[2])
    if mapping == "linear"
        length(toks) >= 4 || error("$(uppercase(kw)) LINEAR needs start and increment")
        v0 = parse(Float64, toks[3]); dv = parse(Float64, toks[4])
        vals = [v0 + (i - 1) * dv for i in 1:n]
    elseif mapping == "levels"
        vals, li = read_levels!(toks[3:end], lines, li, n)
    elseif haskey(GAUSS_TABLES, mapping) && kw == "ydef"
        tab = GAUSS_TABLES[mapping]
        i0 = parse(Int, toks[3])
        i0 - 1 + n > length(tab) && error("Invalid $(uppercase(mapping)) scaling: maximum $(length(tab)) latitudes exceeded")
        vals = tab[i0:i0+n-1]
    else
        error("Unsupported $(uppercase(kw)) mapping: $(toks[2])")
    end
    return AxisDef(n, mapping, vals), li
end

const PDEF_NPARAMS = Dict("nps" => 4, "sps" => 4, "lcc" => 9, "lccr" => 9, "eta.u" => 4,
    "pse" => 7, "ops" => 8, "bilin" => 0, "file" => 1, "general" => 1, "rotll" => 6, "rotllr" => 6)

function parse_pdef(toks, mtoks, ctlpath)
    isize = parse(Int, toks[1]); jsize = parse(Int, toks[2])
    kind = lowercase(toks[3])
    haskey(PDEF_NPARAMS, kind) || error("Unsupported PDEF type: $(toks[3])")
    np = PDEF_NPARAMS[kind]
    length(toks) >= 3 + np || error("PDEF $kind needs $np parameters")
    vals = [parse(Float64, toks[3+k]) for k in 1:np]
    fmt = :none; bo = :native; fname = ""
    if kind in ("bilin", "file", "general")
        length(toks) >= 6 + np || error("PDEF $kind needs format, byte order and file name")
        f = lowercase(toks[4+np])
        fmt = f == "stream" ? :stream : f == "sequential" ? :sequential : error("Invalid PDEF file format: $f")
        b = lowercase(toks[5+np])
        bo = b == "binary" ? :native : b == "binary-big" ? :big : b == "binary-little" ? :little :
             error("PDEF byte order \"$b\" is not supported")
        fname = expand_fname(mtoks[6+np], ctlpath)
        if kind in ("file", "general")
            num = round(Int, vals[1])
            1 <= num <= 9 || error("PDEF $kind: num must be between 1 and 9")
        end
    end
    PDef(isize, jsize, kind, vals, fmt, bo, fname)
end

"""
    parse_ctl(path) -> GrADSCtl

Parse a GrADS descriptor file.
"""
function parse_ctl(path::AbstractString)
    path = abspath(path)
    lines = [replace(l, '\r' => "") for l in readlines(path)]
    dset = ""; title = ""; undef = NaN; dtype = ""
    seq = yrev = zrev = tmpl = cal365 = false
    big = (ENDIAN_BOM == 0x01020304)
    fhdr = xyhdr = xytrlr = thdr = trlb = 0
    toff = 0
    xdef = ydef = zdef = nothing
    tdef = nothing
    edef_raw = nothing
    pdef = nothing
    chsub = ChSub[]
    vars = VarDef[]
    attrs = Dict{String,Vector{Pair{String,Any}}}()
    vpairs = Tuple{String,String}[]
    li = 0
    while li < length(lines)
        li += 1
        raw = lines[li]
        s = lstrip(raw)
        isempty(s) && continue
        if startswith(s, "@") || startswith(s, "*:attr")
            parse_attr!(attrs, String(s))
            continue
        end
        isletter(s[1]) || isdigit(s[1]) || continue   # comment
        mtoks = split(s)                               # mixed case tokens
        toks = lowercase.(mtoks)
        kw = toks[1]
        args = toks[2:end]; margs = mtoks[2:end]
        if kw == "dset"
            isempty(margs) && error("DSET entry: data file name is missing")
            dset = expand_fname(String(margs[1]), path)
        elseif kw == "title"
            title = strip(s[6:end])
        elseif kw == "dtype"
            dtype = isempty(args) ? "" : args[1]
        elseif kw == "undef"
            undef = parse(Float64, args[1])
        elseif kw == "options" || kw == "format"
            for o in args
                if o == "sequential"
                    seq = true
                elseif o == "yrev"
                    yrev = true
                elseif o == "zrev"
                    zrev = true
                elseif o == "template"
                    tmpl = true
                elseif o == "byteswapped"
                    big = !big
                elseif o == "365_day_calendar"
                    cal365 = true
                elseif o == "big_endian"
                    big = true
                elseif o == "little_endian"
                    big = false
                elseif o == "pascals"
                    # grib2 only; nothing to do for binary data
                elseif o == "cray_32bit_ieee"
                    error("OPTIONS cray_32bit_ieee is not supported")
                else
                    error("Unknown OPTIONS keyword: $o")
                end
            end
        elseif kw == "byteswapped"
            big = !big
        elseif kw == "fileheader"
            fhdr = parse(Int, args[1])
        elseif kw == "xyheader"
            xyhdr = parse(Int, args[1])
        elseif kw == "xytrailer"
            xytrlr = parse(Int, args[1])
        elseif kw == "theader" || kw == "headerbytes"
            thdr = parse(Int, args[1])
        elseif kw == "trailerbytes"
            trlb = parse(Int, args[1])
        elseif kw == "toff"
            toff = parse(Int, args[1])
        elseif kw == "chsub"
            k = 1
            while k + 2 <= length(margs)
                t1 = parse(Int, margs[k])
                t2 = margs[k+1] == "*" ? -99 : parse(Int, margs[k+1])
                push!(chsub, ChSub(t1, t2, String(margs[k+2])))
                k += 3
            end
        elseif kw == "xdef"
            xdef, li = parse_axis("xdef", args, lines, li)
        elseif kw == "ydef"
            ydef, li = parse_axis("ydef", args, lines, li)
        elseif kw == "zdef"
            zdef, li = parse_axis("zdef", args, lines, li)
        elseif kw == "tdef"
            n = max(parse(Int, args[1]), 1)
            lowercase(args[2]) == "linear" || error("TDEF mapping must be LINEAR")
            start = parse_gtime(args[3], false)   # re-parsed below once OPTIONS are known
            inc = parse_gincr(args[4])
            tdef = (n, args[3], inc, args[4])
        elseif kw == "edef"
            ne = max(parse(Int, args[1]), 1)
            if length(args) >= 2 && args[2] == "names"
                names = String.(margs[3:end])
                while length(names) < ne
                    li += 1
                    append!(names, String.(split(strip(lines[li]))))
                end
                edef_raw = [(n, 0, "") for n in names[1:ne]]
            else
                recs = Tuple{String,Int,String}[]
                while length(recs) < ne
                    li += 1
                    li > length(lines) && error("Unexpected end of file in EDEF")
                    r = lstrip(lines[li])
                    isempty(r) && continue
                    if startswith(r, "@") || startswith(r, "*:attr")
                        parse_attr!(attrs, String(r)); continue
                    end
                    (isletter(r[1]) || isdigit(r[1])) || continue
                    t = split(r)
                    lowercase(t[1]) == "endedef" && error("Unexpected ENDEDEF record")
                    push!(recs, (String(t[1]), parse(Int, t[2]), String(t[3])))
                end
                # skip to ENDEDEF
                while li < length(lines)
                    li += 1
                    lowercase(strip(lines[li])) == "endedef" && break
                end
                edef_raw = recs
            end
        elseif kw == "pdef"
            pdef = parse_pdef(args, margs, path)
        elseif kw == "vectorpairs"
            for p in margs
                a = split(p, ',')
                length(a) == 2 && push!(vpairs, (String(a[1]), String(a[2])))
            end
        elseif kw == "vars"
            nv = parse(Int, args[1])
            while length(vars) < nv
                li += 1
                li > length(lines) && error("Unexpected EOF reading variables: expected $nv, found $(length(vars))")
                r = lstrip(lines[li])
                isempty(r) && continue
                if startswith(r, "@") || startswith(r, "*:attr")
                    parse_attr!(attrs, String(r)); continue
                end
                (isletter(r[1]) || isdigit(r[1]) || r[1] == '/') || continue
                lowercase(split(r)[1]) == "endvars" &&
                    error("Unexpected ENDVARS record: expected $nv variables, found $(length(vars))")
                push!(vars, parse_var(String(r)))
            end
        elseif kw == "endvars"
            # ignore
        elseif kw in ("stnmap", "index", "unpack", "cachesize", "xvar", "yvar", "zvar", "stid", "tvar", "toffvar")
            # not relevant for gridded binary data
        else
            @warn "Ignoring unknown descriptor record: $raw"
        end
    end
    isempty(dset) && error("Missing DSET entry")
    isnan(undef) && error("Missing UNDEF entry")
    xdef === nothing && error("Missing XDEF entry")
    ydef === nothing && error("Missing YDEF entry")
    zdef === nothing && error("Missing ZDEF entry")
    tdef === nothing && error("Missing TDEF entry")
    isempty(vars) && error("Missing VARS entry")
    if !isempty(dtype)
        error("DTYPE $dtype is not supported: only gridded flat binary data can be read")
    end
    # TDEF with the final calendar
    n, startstr, inc, incstr = tdef
    start = parse_gtime(startstr, cal365)
    v1 = inc[1] * 12 + inc[2]
    v2 = inc[3] * 1440 + inc[4] * 60 + inc[5]
    (v1 == 0 && v2 == 0) && error("TDEF increment is zero")
    td = TDef(n, start, v1, v2, String(incstr))
    # ensembles
    has_edef = edef_raw !== nothing
    ens = EnsDef[]
    if !has_edef
        push!(ens, EnsDef("", n, 1))
    else
        for (nm, len, st) in edef_raw
            if isempty(st)
                push!(ens, EnsDef(nm, n, 1))
            else
                d0 = parse_gtime(st, cal365)
                gt = findfirst(t -> gr2t(td, t, cal365) == d0, 1:n)
                gt === nothing && error("EDEF: initial time $st of ensemble $nm is not on the TDEF axis")
                push!(ens, EnsDef(nm, len, gt))
            end
        end
    end
    for v in vars
        v.levs > zdef.n && error("Variable $(v.name) has more levels ($(v.levs)) than ZDEF ($(zdef.n))")
    end
    # vector pairs (needed for wind rotation with PDEF)
    np = 0
    if !isempty(vpairs)
        for (u, v) in vpairs
            iu = findfirst(x -> lowercase(x.name) == lowercase(u), vars)
            iv = findfirst(x -> lowercase(x.name) == lowercase(v), vars)
            (iu === nothing || iv === nothing) && (@warn "VECTORPAIRS $u,$v: variable not found"; continue)
            np += 1
            vars[iu].vecpair = np; vars[iu].isu = true
            vars[iv].vecpair = np
        end
    else
        for (k, v) in enumerate(vars)
            (isempty(v.units) || !(v.units[1] in (33.0, 34.0)) || v.vecpair > 0) && continue
            want = v.units[1] == 33 ? 34.0 : 33.0
            k2 = findfirst(w -> w.vecpair < 0 && !isempty(w.units) && w.units[1] == want &&
                               isequal(w.levcodes, v.levcodes), vars)
            k2 === nothing && continue
            np += 1
            v.vecpair = np; vars[k2].vecpair = np
            v.units[1] == 33 ? (v.isu = true) : (vars[k2].isu = true)
        end
    end
    if any(v -> v.var_t, vars)
        tmpl && error("Variables with transposed VAR-T dimensions cannot be templated together")
        thdr > 0 && error("Variables with transposed VAR-T dimensions are incompatible with time headers")
        trlb > 0 && error("Variables with transposed VAR-T dimensions are incompatible with TRAILERBYTES")
    end
    toff >= n && error("Invalid TOFF value")
    GrADSCtl(path, dset, String(title), undef, dtype, seq, yrev, zrev, tmpl, cal365, big,
        fhdr, xyhdr, xytrlr, thdr, trlb, toff, xdef, ydef, zdef, td, ens, has_edef, pdef,
        chsub, vars, attrs, vpairs)
end

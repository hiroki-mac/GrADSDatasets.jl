# Binary layout of GrADS gridded files (port of the offset logic in gaddes.c / gaio.c)

wordsize(dfrm::Int) = dfrm == 1 ? 1 : abs(dfrm) == 2 ? 2 : 4
eltype_of(dfrm::Int) = dfrm == 0 ? Float32 : dfrm == 1 ? UInt8 : dfrm == 2 ? UInt16 : dfrm == -2 ? Int16 : Int32

"Positions of every variable inside one time block, in words (as GrADS computes them)."
struct Layout
    nx::Int          # x size of a stored grid (native isize with PDEF)
    ny::Int
    gsiz::Int        # words per xy grid incl. headers/trailers/record markers
    tsiz::Int        # words per time block
    xyhdr::Int       # words
    offsets::Vector{Int}
end

function Layout(ctl::GrADSCtl)
    nx, ny = ctl.pdef === nothing ? (ctl.xdef.n, ctl.ydef.n) : (ctl.pdef.isize, ctl.pdef.jsize)
    d1 = ctl.vars[1].dfrm
    scale(w) = d1 == 1 ? w * 4 : abs(d1) == 2 ? (w * 4) ÷ 2 : w
    xyhdr = scale(ctl.xyheader ÷ 4)
    xytrlr = scale(ctl.xytrailer ÷ 4)
    hdrb = scale(ctl.theader ÷ 4)
    trlb = scale(ctl.trailerbytes ÷ 4)
    gsiz = nx * ny + xyhdr + xytrlr
    nt = ctl.tdef.n
    if ctl.sequential
        pad = d1 == 1 ? 8 : abs(d1) == 2 ? 4 : 2
        gsiz += pad
        hdrb > 0 && (hdrb += pad)
        acum = (d1 == 1 ? 4 : abs(d1) == 2 ? 2 : 1) + hdrb
    else
        acum = hdrb
    end
    offsets = zeros(Int, length(ctl.vars))
    offsets[1] = acum
    levs = max(ctl.vars[1].levs, 1)
    for i in 2:length(ctl.vars)
        if ctl.vars[i].var_t
            acum += levs * gsiz * nt
        else
            acum += levs * gsiz
        end
        offsets[i] = acum
        levs = max(ctl.vars[i].levs, 1)
    end
    acum += levs * gsiz
    tsiz = acum
    ctl.sequential && (tsiz -= 1)
    tsiz += trlb
    Layout(nx, ny, gsiz, tsiz, xyhdr, offsets)
end

"""
Word position of the first element (x=1, file row 0) of the xy grid of variable `iv`
at level `z`, time `tt` and ensemble `ee` (already relative to the data file).
"""
function grid_position(ctl::GrADSCtl, L::Layout, iv::Int, z::Int, tt::Int, ee::Int)
    v = ctl.vars[iv]
    levs = max(v.levs, 1)
    nt = ctl.tdef.n
    tl = tt
    if ctl.toff > 0
        tl += ctl.toff
        tl > nt && (tl -= nt)
    end
    zz = ctl.zrev ? levs - z : z - 1
    if v.var_t
        ltmpe = (ee - 1) * nt * length(ctl.vars) * levs * L.gsiz
        ltmpt = (tl - 1) * L.gsiz * levs
    else
        ltmpe = (ee - 1) * nt * L.tsiz
        ltmpt = (tl - 1) * L.tsiz
    end
    ltmpe + ltmpt + L.offsets[iv] + zz * L.gsiz + L.xyhdr
end

"Byte offset of a word position for variable `iv`."
byte_position(ctl::GrADSCtl, iv::Int, wordpos::Int) = ctl.fileheader + wordpos * wordsize(ctl.vars[iv].dfrm)

# ---------------------------------------------------------------------------
# Templates (port of gafndt / the fnums logic of gaddes.c)

"Substitute a GrADS file name template for time index `t` and ensemble `e`."
function template_fname(ctl::GrADSCtl, t::Int, e::Int)
    cal = ctl.cal365
    ens = ctl.edef[e]
    d = gr2t(ctl.tdef, t, cal)
    di = gr2t(ctl.tdef, ens.gt, cal)
    # %ch substitution first
    s = ctl.dset
    if occursin("%ch", s)
        sub = ""
        for c in ctl.chsub
            if t >= c.t1 && (c.t2 == -99 || t <= c.t2)
                sub = c.str
                break
            end
        end
        s = replace(s, "%ch" => sub)
    end
    io = IOBuffer()
    i = 1
    n = ncodeunits(s)
    tused = false; eused = false
    p2(x) = lpad(x, 2, '0'); p3(x) = lpad(x, 3, '0')
    has(str) = i + ncodeunits(str) - 1 <= n && s[i:i+ncodeunits(str)-1] == str
    fcmin() = absminutes(d, cal) - absminutes(di, cal)
    while i <= n
        c = s[i]
        if c != '%'
            print(io, c); i += 1; continue
        end
        if i + 1 <= n && s[i+1] == 'i'
            dd = di
            k = i + 2
            code = k + 1 <= n ? s[k:k+1] : ""
            tused = true
            if code == "x1"; print(io, dd.yr ÷ 10)
            elseif code == "x3"; print(io, p3(dd.yr ÷ 10))
            elseif code == "y2"; print(io, p2(dd.yr % 100))
            elseif code == "y4"; print(io, lpad(dd.yr, 4, '0'))
            elseif code == "m1"; print(io, dd.mo)
            elseif code == "m2"; print(io, p2(dd.mo))
            elseif code == "mh"; print(io, dd.dy < 16 ? 'a' : 'b')
            elseif code == "mH"; print(io, dd.dy < 16 ? 'A' : 'B')
            elseif code == "mc"; print(io, MONTHS[dd.mo])
            elseif code == "d1"; print(io, dd.dy)
            elseif code == "d2"; print(io, p2(dd.dy))
            elseif code == "h1"; print(io, dd.hr)
            elseif code == "h2"; print(io, p2(dd.hr))
            elseif code == "h3"; print(io, p3(dd.hr))
            elseif code == "n2"; print(io, p2(dd.mn))
            elseif code == "j3"; print(io, p3(dayofyear(dd, cal)))
            else
                print(io, c); i += 1; continue
            end
            i += 4
            continue
        end
        if has("%fdhn")
            m = fcmin(); dys = m ÷ 1440; hrs = (m - dys * 1440) ÷ 60; mns = m - dys * 1440 - hrs * 60
            print(io, dys < 99 ? p2(dys) : string(dys), p2(hrs), p2(mns)); i += 5; tused = true
        elseif has("%fhn")
            m = fcmin(); hrs = m ÷ 60; mns = m - hrs * 60
            print(io, hrs < 99 ? p2(hrs) : string(hrs), p2(mns)); i += 4; tused = true
        elseif has("%fn2")
            m = fcmin(); print(io, m < 99 ? p2(m) : string(m)); i += 4; tused = true
        elseif has("%f2")
            h = fcmin() ÷ 60; print(io, h < 99 ? p2(h) : string(h)); i += 3; tused = true
        elseif has("%f3")
            h = fcmin() ÷ 60; print(io, h < 999 ? p3(h) : string(h)); i += 3; tused = true
        elseif has("%tm") && i + 3 <= n && s[i+3] in '1':'6'
            w = s[i+3] - '0'
            print(io, w == 1 ? string(t - 1) : lpad(t - 1, w, '0')); i += 4; tused = true
        elseif has("%t") && i + 2 <= n && s[i+2] in '1':'6'
            w = s[i+2] - '0'
            print(io, w == 1 ? string(t) : lpad(t, w, '0')); i += 3; tused = true
        elseif has("%x1"); print(io, d.yr ÷ 10); i += 3; tused = true
        elseif has("%x3"); print(io, p3(d.yr ÷ 10)); i += 3; tused = true
        elseif has("%y2"); print(io, p2(d.yr % 100)); i += 3; tused = true
        elseif has("%y4"); print(io, lpad(d.yr, 4, '0')); i += 3; tused = true
        elseif has("%m1"); print(io, d.mo); i += 3; tused = true
        elseif has("%m2"); print(io, p2(d.mo)); i += 3; tused = true
        elseif has("%mh"); print(io, d.dy < 16 ? 'a' : 'b'); i += 3; tused = true
        elseif has("%mH"); print(io, d.dy < 16 ? 'A' : 'B'); i += 3; tused = true
        elseif has("%mc"); print(io, MONTHS[d.mo]); i += 3; tused = true
        elseif has("%d1"); print(io, d.dy); i += 3; tused = true
        elseif has("%d2"); print(io, p2(d.dy)); i += 3; tused = true
        elseif has("%h1"); print(io, d.hr); i += 3; tused = true
        elseif has("%h2"); print(io, p2(d.hr)); i += 3; tused = true
        elseif has("%h3"); print(io, p3(d.hr)); i += 3; tused = true
        elseif has("%n2"); print(io, p2(d.mn)); i += 3; tused = true
        elseif has("%j3"); print(io, p3(dayofyear(d, cal))); i += 3; tused = true
        elseif has("%e")
            isempty(ens.name) && error("Template uses %e but there is no EDEF entry")
            print(io, ens.name); i += 2; eused = true
        else
            print(io, c); i += 1
        end
    end
    occursin("%ch", ctl.dset) && (tused = true)
    flag = eused && tused ? 3 : eused ? 2 : tused ? 1 : 0
    return String(take!(io)), flag
end

"""
Maps (t, e) of the dataset to (file name, t within file, e within file).
"""
struct FileMap
    templated::Bool
    fnums::Matrix{Int}            # first time index of the file, -1 if no file (nt × ne)
    fnames::Matrix{String}        # file name for (t, e) ("" if none)
    tmplflag::Int
end

function FileMap(ctl::GrADSCtl)
    nt = ctl.tdef.n; ne = length(ctl.edef)
    if !ctl.template
        return FileMap(false, zeros(Int, 0, 0), fill("", 0, 0), 0)
    end
    fnums = fill(-1, nt, ne)
    fnames = fill("", nt, ne)
    tflag = 0
    for e in 1:ne
        ens = ctl.edef[e]
        gt = ens.gt
        fn, flag = template_fname(ctl, gt, e)
        tflag = flag == 0 ? 1 : flag
        if tflag == 1 && ne > 1
            error("For gridded binary data with an E dimension larger than 1 and a template in T, the template must also use %e")
        end
        j = gt
        cur = fn
        fnums[gt, e] = j; fnames[gt, e] = cur
        for t in gt+1:min(gt + ens.length - 1, nt)
            f, _ = template_fname(ctl, t, e)
            if f != cur
                j = t
                cur = f
            end
            fnums[t, e] = j
            fnames[t, e] = cur
        end
    end
    FileMap(true, fnums, fnames, tflag)
end

"Return (filename, tt, ee) for dataset indices (t, e); filename is `nothing` if no file."
function locate(ctl::GrADSCtl, fm::FileMap, t::Int, e::Int)
    if !fm.templated
        return ctl.dset, t, e
    end
    j = fm.fnums[t, e]
    j < 0 && return nothing, 0, 0
    ee = fm.tmplflag == 1 ? e : 1
    return fm.fnames[t, e], 1 + t - j, ee
end

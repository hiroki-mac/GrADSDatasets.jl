# PDEF support: lat/lon -> native (i,j) conversions and interpolation tables.
# Faithful ports of w3fb04, ll2lc, ll2eg, ll2pse, ll2ops, ll2rotll and gappcn (gaddes.c).

function w3fb04(alat, along, xmeshl, orient)
    d2r = pi / 180.0
    earthr = 6371.2
    re = (earthr * 1.86603) / xmeshl
    xlat = alat * d2r
    if xmeshl > 0.0
        wlong = (along + 180.0 - orient) * d2r
        r = (re * cos(xlat)) / (1.0 + sin(xlat))
        return r * sin(wlong), r * cos(wlong)
    else
        re = -re
        xlat = -xlat
        wlong = (along - orient) * d2r
        r = (re * cos(xlat)) / (1.0 + sin(xlat))
        return r * sin(wlong), -r * cos(wlong)
    end
end

function ll2lc(vals, grdlat, grdlon)
    d2r = pi / 180.0
    radius = 6371229.0
    latref, lonref, iref, jref, stdlt1, stdlt2, stdlon, delx, dely = vals
    if stdlt1 == stdlt2
        gcon = sin(d2r * abs(stdlt1))
    else
        gcon = (log(sin((90.0 - abs(stdlt1)) * d2r)) - log(sin((90.0 - abs(stdlt2)) * d2r))) /
               (log(tan((90.0 - abs(stdlt1)) * 0.5 * d2r)) - log(tan((90.0 - abs(stdlt2)) * 0.5 * d2r)))
    end
    ogcon = 1.0 / gcon
    H = abs(stdlt1) / stdlt1
    cn1 = sin((90.0 - abs(stdlt1)) * d2r)
    cn2 = radius * cn1 * ogcon
    cn3 = tan((90.0 - abs(stdlt1)) * d2r * 0.5)
    cn4 = tan((90.0 - abs(latref)) * d2r * 0.5)
    rih = cn2 * (cn4 / cn3)^gcon
    xih = rih * sin((lonref - stdlon) * d2r * gcon)
    yih = -rih * cos((lonref - stdlon) * d2r * gcon) * H
    cn4 = tan((90.0 - grdlat * H) * 0.5 * d2r)
    rrih = cn2 * (cn4 / cn3)^gcon
    check = 180.0 - stdlon
    alnfix = stdlon + check
    alon = grdlon + check
    while alon < 0.0
        alon += 360.0
    end
    while alon > 360.0
        alon -= 360.0
    end
    deg = (alon - alnfix) * gcon * d2r
    x = rrih * sin(deg)
    y = -rrih * cos(deg) * H
    grdi = iref + (x - xih) / delx
    grdj = jref + (y - yih) / dely
    wrot = gcon * (stdlon - grdlon) * d2r
    return grdi, grdj, wrot
end

function ll2eg(im, jm, vals, grdlon, grdlat)
    d2r = pi / 180.0
    tlm0d = -vals[1]
    tph0d = vals[2]
    phi = grdlat * d2r
    lam = -grdlon * d2r
    phi0 = tph0d * d2r
    lam0 = tlm0d * d2r
    x = cos(phi0) * cos(phi) * cos(lam - lam0) + sin(phi0) * sin(phi)
    y = -cos(phi) * sin(lam - lam0)
    z = -sin(phi0) * cos(phi) * cos(lam - lam0) + cos(phi0) * sin(phi)
    biglam = atan(y, x) / d2r
    bigphi = atan(z, sqrt(x * x + y * y)) / d2r
    dlmd = vals[3]
    dphd = vals[4]
    wbd = -0.5 * (im - 1) * dlmd
    sbd = -0.5 * (jm - 1) * dphd
    grdi = 1.0 + (biglam - wbd) / dlmd
    grdj = 1.0 + (bigphi - sbd) / dphd
    xx = sin(phi0) * sin(biglam * d2r) / cos(phi)
    xx = clamp(xx, -1.0, 1.0)
    alpha = -asin(xx)
    return grdi, grdj, alpha
end

function ll2pse(im, jm, vals, lon, lat)
    rearth = 6378.273e3
    eccen2 = 0.006693883
    slat, slon, polei, polej = vals[1], vals[2], vals[3], vals[4]
    dx = vals[5] * 1000; dy = vals[6] * 1000; sgn = vals[7]
    xorig = -polei * dx
    yorig = -polej * dy
    cdr = 180.0 / pi
    alat = lat / cdr
    along = lon / cdr
    e2 = eccen2
    e = sqrt(eccen2)
    abs(lat) > 90.0 && return -1.0, -1.0
    t = tan(pi / 4.0 - alat / 2.0) / ((1.0 - e * sin(alat)) / (1.0 + e * sin(alat)))^(e / 2.0)
    if abs(90.0 - slat) < 1.0e-3
        rho = 2.0 * rearth * t / ((1.0 + e)^(1.0 + e) * (1.0 - e)^(1.0 - e))^(e / 2.0)
    else
        sl = slat / cdr
        tc = tan(pi / 4.0 - sl / 2.0) / ((1.0 - e * sin(sl)) / (1.0 + e * sin(sl)))^(e / 2.0)
        mc = cos(sl) / sqrt(1.0 - e2 * sin(sl) * sin(sl))
        rho = rearth * mc * t / tc
    end
    x = rho * sgn * cos(sgn * (along + slon / cdr))
    y = rho * sgn * sin(sgn * (along + slon / cdr))
    return (x - xorig) / dx + 1, (y - yorig) / dy + 1
end

function ll2ops(vals, lni, lti)
    radius = 6371229.0
    stdlat, stdlon, xref, yref, xiref, yjref, delx, dely = vals
    c1 = 1.0
    pi180 = asin(c1) / 90.0
    hsign = stdlat >= 0.0 ? 1.0 : -1.0
    glor = lni
    glor <= 0.0 && (glor = 360.0 + glor)
    rstdlon = stdlon
    rstdlon < 0.0 && (rstdlon = 360.0 + stdlon)
    plt = 0.0; pln = 0.0
    done = false
    if stdlat == 90.0
        plt = lti; pln = mod(glor + 270.0, 360.0); done = true
    elseif stdlat == -90.0
        plt = -lti; pln = mod(glor + 270.0, 360.0); done = true
    elseif glor == rstdlon
        if lti > stdlat
            plt = 90.0 - lti + stdlat; pln = 90.0
        else
            plt = 90.0 - stdlat + lti; pln = 270.0
        end
        done = true
    elseif mod(glor + 180.0, 360.0) == rstdlon
        plt = stdlat - 90.0 + lti
        if plt < -90.0
            plt = -180.0 - plt; pln = 270.0
        else
            pln = 90.0
        end
        done = true
    end
    if !done
        argu1 = glor - rstdlon
        argu1 > 180.0 && (argu1 -= 360.0)
        argu1 < -180.0 && (argu1 += 360.0)
        c2 = lti * pi180
        c3 = argu1 * pi180
        arg2a = clamp(cos(c2) * cos(c3), -c1, c1)
        bb = acos(arg2a)
        c4 = hsign * lti * pi180
        arg2a = clamp(sin(c4) / sin(bb), -c1, c1)
        alpha = asin(arg2a)
        c5 = stdlat * pi180
        c6 = hsign * stdlat * pi180
        arg2a = clamp(cos(c5) * cos(bb) + sin(c6) * sin(c4), -c1, c1)
        plt1 = asin(arg2a)
        arg2a = clamp(sin(bb) * cos(alpha) / cos(plt1), -c1, c1)
        pln1 = asin(arg2a)
        arg2a = clamp(sin(c4) / sin(c6), -c1, c1)
        plt90 = asin(arg2a)
        arg2a = clamp(cos(c5) * sin(plt90), -c1, c1)
        bb = acos(arg2a)
        arg2a = clamp(sin(c4) / sin(bb), -c1, c1)
        alpha = asin(arg2a)
        argu2 = cos(c2) * cos(bb) / (1.0 - sin(c4) * sin(bb) * sin(alpha))
        glolim = abs(argu2) > c1 ? 999.0 : acos(argu2) / pi180
        if (abs(argu1) > glolim && lti <= stdlat) || (lti > stdlat)
            pln1 = pi180 * 180.0 - pln1
        end
        argu1 < 0.0 && (pln1 = -pln1)
        plt = plt1 / pi180
        pln = pln1 / pi180
        pln = mod(pln + 270.0, 360.0)
    end
    facpla = radius * 2.0 / (1.0 + sin(plt * pi180)) * cos(plt * pi180)
    x = facpla * cos(pln * pi180)
    y = facpla * sin(pln * pi180)
    return (x - xref) / delx + xiref, (y - yref) / dely + yjref
end

function ll2rotll(vals, grdlat, grdlon)
    lon_pole = vals[1] / 180.0 * pi
    lat_pole = vals[2] / 180.0 * pi
    dlon = vals[3] / 180.0 * pi
    dlat = vals[4] / 180.0 * pi
    lon_ll = vals[5] / 180.0 * pi
    lat_ll = vals[6] / 180.0 * pi
    lat_RW = grdlat / 180 * pi
    lon_RW = grdlon / 180 * pi
    lat_rot = asin(sin(lat_RW) * sin(lat_pole) + cos(lat_RW) * cos(lat_pole) * cos(lon_RW - lon_pole))
    lon_rot = atan(cos(lat_RW) * sin(lon_RW - lon_pole) /
                   (cos(lat_RW) * sin(lat_pole) * cos(lon_RW - lon_pole) - sin(lat_RW) * cos(lat_pole)))
    grdj = (lat_rot - lat_ll) / dlat + 1
    grdi = (lon_rot - lon_ll) / dlon + 1
    wrot = -atan(cos(lat_pole) * sin(lon_pole - lon_RW) /
                 (cos(lat_RW) * sin(lat_pole) - sin(lat_RW) * cos(lat_pole) * cos(lon_pole - lon_RW)))
    return grdi, grdj, wrot
end

# ---------------------------------------------------------------------------

"""
Interpolation table from the native PDEF grid to the XDEF/YDEF lat/lon grid.

`kind == :bilinear`: `ioff[k]` is the 0-based native offset of the lower-left point
(-1: no value), `dx`, `dy` the fractional position.
`kind == :general`: `idx[n][k]` are 1-based native offsets (<1: unused), `wts[n][k]` weights.
`wrot` holds wind rotation angles (or is `nothing` if no rotation is done).
"""
struct PdefTable
    kind::Symbol
    isize::Int
    jsize::Int
    ioff::Vector{Int}
    dx::Vector{Float64}
    dy::Vector{Float64}
    idx::Vector{Vector{Int32}}
    wts::Vector{Vector{Float64}}
    wrot::Union{Nothing,Vector{Float64}}
end

struct _RecReader
    io::IO
    seq::Bool
    swap::Bool
end

function _read_grid(r::_RecReader, ::Type{T}, n) where {T}
    r.seq && read(r.io, Int32)           # record header
    a = Vector{T}(undef, n)
    read!(r.io, a)
    r.swap && (a .= bswap.(a))
    r.seq && read(r.io, Int32)           # record footer
    a
end

function PdefTable(ctl::GrADSCtl)
    p = ctl.pdef
    nx, ny = ctl.xdef.n, ctl.ydef.n
    size = nx * ny
    isz, jsz = p.isize, p.jsize
    hostbig = ENDIAN_BOM == 0x01020304
    swap = p.byteorder == :big ? !hostbig : p.byteorder == :little ? hostbig : false
    if p.kind == "bilin"
        ioff = fill(-1, size); dx = zeros(size); dy = zeros(size)
        open(p.fname) do io
            r = _RecReader(io, p.fileformat == :sequential, swap)
            fi = _read_grid(r, Float32, size)
            fj = _read_grid(r, Float32, size)
            fw = _read_grid(r, Float32, size)
            wflg = false
            for k in 1:size
                if fi[k] < 0
                    ioff[k] = -1
                else
                    ii = unsafe_trunc(Int, fi[k]); jj = unsafe_trunc(Int, fj[k])
                    dx[k] = fi[k] - ii; dy[k] = fj[k] - jj
                    ioff[k] = (ii < 1 || ii > isz - 1 || jj < 1 || jj > jsz - 1) ? -1 : (jj - 1) * isz + ii - 1
                end
                abs(fw[k]) > 0.00001 && (wflg = true)
            end
            return PdefTable(:bilinear, isz, jsz, ioff, dx, dy, Vector{Int32}[], Vector{Float64}[],
                wflg ? Float64.(fw) : nothing)
        end
    elseif p.kind in ("file", "general")
        num = round(Int, p.vals[1])
        idx = Vector{Int32}[]; wts = Vector{Float64}[]
        open(p.fname) do io
            r = _RecReader(io, p.fileformat == :sequential, swap)
            for _ in 1:num
                push!(idx, _read_grid(r, Int32, size))
                push!(wts, Float64.(_read_grid(r, Float32, size)))
            end
            fw = _read_grid(r, Float32, size)
            for a in idx
                any(==(0), a) && error("PDEF $(uppercase(p.kind)): the offsets in the pdef file must be 1-based (> 0 and <= isize*jsize)")
            end
            wflg = any(w -> abs(w) > 0.00001, fw)
            return PdefTable(:general, isz, jsz, Int[], Float64[], Float64[], idx, wts,
                wflg ? Float64.(fw) : nothing)
        end
    else
        rot = p.kind in ("nps", "sps", "lccr", "eta.u", "rotllr")
        ioff = fill(-1, size); dx = zeros(size); dy = zeros(size)
        wrot = rot ? zeros(size) : nothing
        v = p.vals
        k = 0
        for j in 1:ny
            lat = ctl.ydef.values[j]
            for i in 1:nx
                lon = ctl.xdef.values[i]
                k += 1
                w = 0.0
                if p.kind in ("lcc", "lccr")
                    rii, rjj, w = ll2lc(v, lat, lon)
                elseif p.kind == "eta.u"
                    rii, rjj, w = ll2eg(isz, jsz, v, lon, lat)
                elseif p.kind == "pse"
                    rii, rjj = ll2pse(isz, jsz, v, lon, lat)
                elseif p.kind == "ops"
                    rii, rjj = ll2ops(v, lon, lat)
                elseif p.kind in ("rotll", "rotllr")
                    rii, rjj, w = ll2rotll(v, lat, lon)
                else  # nps, sps
                    rii, rjj = w3fb04(lat, -lon, v[4], -v[3])
                    rii += v[1]; rjj += v[2]
                    w = (v[3] - lon) * pi / 180.0
                    p.kind == "sps" && (w = pi - w)
                end
                rot && (wrot[k] = w)
                if !(isfinite(rii) && isfinite(rjj)) || abs(rii) > 1e15 || abs(rjj) > 1e15
                    continue
                end
                ii = unsafe_trunc(Int, rii); jj = unsafe_trunc(Int, rjj)
                dx[k] = rii - ii; dy[k] = rjj - jj
                if !(ii < 1 || ii > isz - 1 || jj < 1 || jj > jsz - 1)
                    ioff[k] = (jj - 1) * isz + ii - 1
                end
            end
        end
        return PdefTable(:bilinear, isz, jsz, ioff, dx, dy, Vector{Int32}[], Vector{Float64}[], wrot)
    end
end

"""
Interpolate one lat/lon point `k` from a native plane `g` (Float64, NaN = undefined).
Returns NaN for undefined.
"""
@inline function pdef_interp(tab::PdefTable, g::AbstractVector{Float64}, k::Int)
    if tab.kind === :bilinear
        o = tab.ioff[k]
        o < 0 && return NaN
        isz = tab.isize
        p0 = g[o+1]; p1 = g[o+2]; p2 = g[o+isz+1]; p3 = g[o+isz+2]
        (isnan(p0) || isnan(p1) || isnan(p2) || isnan(p3)) && return NaN
        dx = tab.dx[k]; dy = tab.dy[k]
        g1 = p0 + (p1 - p0) * dx
        g2 = p2 + (p3 - p2) * dx
        return g1 + (g2 - g1) * dy
    else
        n = length(g)
        any(a -> 1 <= a[k] <= n, tab.idx) || return NaN
        s = 0.0; w = 0.0
        for m in eachindex(tab.idx)
            o = tab.idx[m][k]
            o >= 1 || continue
            o > n && return NaN
            val = g[o]
            isnan(val) && return NaN
            s += val * tab.wts[m][k]
            w += tab.wts[m][k]
        end
        return w != 0.0 ? s / w : NaN
    end
end

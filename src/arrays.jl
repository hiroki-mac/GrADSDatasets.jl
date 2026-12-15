# Lazy DiskArrays for GrADS variables

"Everything needed to read data from a parsed descriptor."
struct GrADSReader
    ctl::GrADSCtl
    layout::Layout
    fmap::FileMap
    swap::Bool
    ulow::Float64
    uhi::Float64
end

function GrADSReader(ctl::GrADSCtl)
    hostbig = ENDIAN_BOM == 0x01020304
    tol = abs(ctl.undef / 1e5)
    GrADSReader(ctl, Layout(ctl), FileMap(ctl), ctl.bigendian != hostbig, ctl.undef - tol, ctl.undef + tol)
end

"GrADS' test for undefined values (undef within a relative tolerance, NaN, Inf)."
@inline isundef(r::GrADSReader, v) = (x = Float64(v); (r.ulow <= x <= r.uhi) || isnan(x) || isinf(x))

const IOCache = Dict{String,IOStream}

function _getio(cache::IOCache, fname::String)
    get!(cache, fname) do
        open(fname, "r")
    end
end
_closeall(cache::IOCache) = foreach(close, values(cache))

"""
Read raw (undecoded) values of variable `iv` at (z, t, e) for native columns `xr` and
rows `yr`. Returns `nothing` when no data file exists (templated data sets).
"""
function read_block_raw(r::GrADSReader, cache::IOCache, iv::Int, z::Int, t::Int, e::Int,
                        xr::AbstractUnitRange, yr::AbstractUnitRange)
    ctl = r.ctl; L = r.layout
    T = eltype_of(ctl.vars[iv].dfrm)
    fname, tt, ee = locate(ctl, r.fmap, t, e)
    fname === nothing && return nothing
    if !isfile(fname)
        r.fmap.templated && return nothing     # GrADS returns undef for missing template files
        error("Data file not found: $fname")
    end
    base = grid_position(ctl, L, iv, z, tt, ee)
    nx, ny = L.nx, L.ny
    frow(y) = ctl.yrev ? ny - y : y - 1
    fr0, fr1 = extrema(frow(y) for y in yr)
    x0 = first(xr)
    p0 = base + fr0 * nx + (x0 - 1)
    p1 = base + fr1 * nx + (last(xr) - 1)
    buf = Vector{T}(undef, p1 - p0 + 1)
    io = _getio(cache, fname)
    pos = byte_position(ctl, iv, p0)
    nbytes = sizeof(buf)
    if pos + nbytes > filesize(io)
        error("Data file $fname is too short: need bytes $pos-$(pos + nbytes) for variable $(ctl.vars[iv].name) (z=$z, t=$t, e=$e), file size is $(filesize(io)). Check the descriptor.")
    end
    seek(io, pos)
    read!(io, buf)
    r.swap && (buf .= bswap.(buf))
    out = Matrix{T}(undef, length(xr), length(yr))
    for (jj, y) in enumerate(yr)
        o = (frow(y) - fr0) * nx
        for (ii, x) in enumerate(xr)
            out[ii, jj] = buf[o+(x-x0)+1]
        end
    end
    out
end

"Full native plane as Float64 with NaN for undefined values (used for PDEF interpolation)."
function native_plane(r::GrADSReader, cache::IOCache, iv::Int, z::Int, t::Int, e::Int)
    L = r.layout
    g = fill(NaN, L.nx * L.ny)
    (z > max(r.ctl.vars[iv].levs, 1)) && return g
    raw = read_block_raw(r, cache, iv, z, t, e, 1:L.nx, 1:L.ny)
    raw === nothing && return g
    @inbounds for k in eachindex(raw)
        v = raw[k]
        g[k] = isundef(r, v) ? NaN : Float64(v)
    end
    g
end

@inline _slab(hasz, hase, iz, it, ie) =
    (Colon(), Colon(), (hasz ? (iz,) : ())..., it, (hase ? (ie,) : ())...)

function _split_ranges(hasz, hase, r)
    xr, yr = r[1], r[2]
    k = 3
    zr = hasz ? r[k] : 1:1
    hasz && (k += 1)
    tr = r[k]
    er = hase ? r[k+1] : 1:1
    xr, yr, zr, tr, er
end

"""
    GrADSVariable

Lazy array of a variable on its stored grid. Dimensions are
(x, y, [z], t, [e]); undefined values are returned as `missing`.
"""
struct GrADSVariable{T,N} <: DiskArrays.AbstractDiskArray{Union{Missing,T},N}
    r::GrADSReader
    iv::Int
    hasz::Bool
    hase::Bool
    size::NTuple{N,Int}
end

Base.size(a::GrADSVariable) = a.size
DiskArrays.haschunks(::GrADSVariable) = DiskArrays.Chunked()
DiskArrays.eachchunk(a::GrADSVariable) =
    DiskArrays.GridChunks(a, (a.size[1], a.size[2], ntuple(_ -> 1, length(a.size) - 2)...))

function DiskArrays.readblock!(a::GrADSVariable, aout, r::AbstractUnitRange...)
    xr, yr, zr, tr, er = _split_ranges(a.hasz, a.hase, r)
    cache = IOCache()
    try
        for (ie, e) in enumerate(er), (it, t) in enumerate(tr), (iz, z) in enumerate(zr)
            dest = view(aout, _slab(a.hasz, a.hase, iz, it, ie)...)
            raw = read_block_raw(a.r, cache, a.iv, z, t, e, xr, yr)
            if raw === nothing
                fill!(dest, missing)
            else
                @inbounds for k in eachindex(raw)
                    v = raw[k]
                    dest[k] = isundef(a.r, v) ? missing : v
                end
            end
        end
    finally
        _closeall(cache)
    end
    aout
end

"""
    GrADSPdefVariable

Lazy array of a PDEF variable interpolated to the XDEF/YDEF lat/lon grid exactly as
GrADS does it (bilinear, BILIN or FILE/GENERAL weights, plus wind rotation of
vector pairs). Values are Float64; undefined values are `missing`.
"""
struct GrADSPdefVariable{N} <: DiskArrays.AbstractDiskArray{Union{Missing,Float64},N}
    r::GrADSReader
    iv::Int
    hasz::Bool
    hase::Bool
    size::NTuple{N,Int}
    tab::PdefTable
    partner::Int          # index of the other vector component (0 = none / no rotation)
    isu::Bool
end

Base.size(a::GrADSPdefVariable) = a.size
DiskArrays.haschunks(::GrADSPdefVariable) = DiskArrays.Chunked()
DiskArrays.eachchunk(a::GrADSPdefVariable) =
    DiskArrays.GridChunks(a, (a.size[1], a.size[2], ntuple(_ -> 1, length(a.size) - 2)...))

function DiskArrays.readblock!(a::GrADSPdefVariable, aout, r::AbstractUnitRange...)
    xr, yr, zr, tr, er = _split_ranges(a.hasz, a.hase, r)
    nx = a.size[1]
    tab = a.tab
    rotate = a.partner > 0 && tab.wrot !== nothing
    cache = IOCache()
    try
        for (ie, e) in enumerate(er), (it, t) in enumerate(tr), (iz, z) in enumerate(zr)
            dest = view(aout, _slab(a.hasz, a.hase, iz, it, ie)...)
            g = native_plane(a.r, cache, a.iv, z, t, e)
            g2 = rotate ? native_plane(a.r, cache, a.partner, z, t, e) : g
            for (jj, y) in enumerate(yr), (ii, x) in enumerate(xr)
                k = (y - 1) * nx + x
                val = pdef_interp(tab, g, k)
                if rotate
                    val2 = pdef_interp(tab, g2, k)
                    if isnan(val) || isnan(val2)
                        val = NaN
                    else
                        w = tab.wrot[k]
                        if w < -900.0
                            val = NaN
                        elseif w != 0.0
                            u, v = a.isu ? (val, val2) : (val2, val)
                            val = a.isu ? u * cos(w) - v * sin(w) : u * sin(w) + v * cos(w)
                        end
                    end
                end
                dest[ii, jj] = isnan(val) ? missing : val
            end
        end
    finally
        _closeall(cache)
    end
    aout
end

# YAXArrayBase dataset interface

"""
    GrADSDataset(ctlfile; pdef = :latlon)

Read-only YAXArrays backend for GrADS gridded binary data described by a
descriptor (`.ctl`) file.

With `using GrADSDatasets` loaded, `open_dataset("file.ctl")` picks this backend
automatically. To pass options, construct it yourself:
`open_dataset(GrADSDataset("file.ctl"; pdef = :native))`.

Keyword arguments
- `pdef = :latlon`: for descriptors with a PDEF entry, interpolate to the XDEF/YDEF
  lat/lon grid as GrADS does (including wind rotation of vector pairs).
  `pdef = :native` returns the data on the native grid (dimensions `x`, `y`).
"""
struct GrADSDataset
    ctl::GrADSCtl
    reader::GrADSReader
    mode::Symbol
    varnames::Vector{String}
    handles::Dict{String,Any}
    dims::Dict{String,Vector{String}}
    attrs::Dict{String,Dict{String,Any}}
    gattrs::Dict{String,Any}
end

function _attrs_for(ctl::GrADSCtl, key::AbstractString)
    d = Dict{String,Any}()
    for (k, v) in get(ctl.attrs, lowercase(key), Pair{String,Any}[])
        d[k] = v
    end
    d
end

function GrADSDataset(path::AbstractString; pdef::Symbol=:latlon)
    pdef in (:latlon, :native) || throw(ArgumentError("pdef must be :latlon or :native"))
    ctl = parse_ctl(path)
    r = GrADSReader(ctl)
    names = String[]
    handles = Dict{String,Any}()
    dims = Dict{String,Vector{String}}()
    attrs = Dict{String,Dict{String,Any}}()
    reserved = Set(["lon", "lat", "time", "ens", "x", "y"])
    usepdef = ctl.pdef !== nothing && pdef == :latlon
    native = ctl.pdef !== nothing && pdef == :native

    # horizontal coordinates
    if native
        xd, yd = "x", "y"
        nxo, nyo = ctl.pdef.isize, ctl.pdef.jsize
    else
        xd, yd = "lon", "lat"
        nxo, nyo = ctl.xdef.n, ctl.ydef.n
        push!(names, "lon"); handles["lon"] = copy(ctl.xdef.values); dims["lon"] = ["lon"]
        attrs["lon"] = merge(Dict{String,Any}("units" => "degrees_east", "long_name" => "longitude",
            "grads_mapping" => ctl.xdef.mapping), _attrs_for(ctl, "lon"))
        push!(names, "lat"); handles["lat"] = copy(ctl.ydef.values); dims["lat"] = ["lat"]
        attrs["lat"] = merge(Dict{String,Any}("units" => "degrees_north", "long_name" => "latitude",
            "grads_mapping" => ctl.ydef.mapping), _attrs_for(ctl, "lat"))
    end
    # vertical coordinates
    nz = ctl.zdef.n
    levdim(levs) = levs == nz ? "lev" : "lev_$levs"
    for lv in sort(unique(v.levs for v in ctl.vars if v.levs > 0))
        dn = levdim(lv)
        push!(reserved, dn)
        push!(names, dn); handles[dn] = ctl.zdef.values[1:lv]; dims[dn] = [dn]
        attrs[dn] = merge(Dict{String,Any}("long_name" => "level", "grads_mapping" => ctl.zdef.mapping),
            _attrs_for(ctl, "lev"))
    end
    # time coordinate
    td = ctl.tdef
    t0 = td.start
    m0 = absminutes(t0, ctl.cal365)
    tvals = [absminutes(gr2t(td, t, ctl.cal365), ctl.cal365) - m0 for t in 1:td.n]
    push!(names, "time"); handles["time"] = tvals; dims["time"] = ["time"]
    attrs["time"] = merge(Dict{String,Any}(
            "units" => "minutes since " * cfstring(t0),
            "calendar" => ctl.cal365 ? "noleap" : "proleptic_gregorian",
            "long_name" => "time", "grads_increment" => td.incrstr), _attrs_for(ctl, "time"))
    # ensembles
    hase = ctl.has_edef
    if hase
        push!(names, "ens"); handles["ens"] = [e.name for e in ctl.edef]; dims["ens"] = ["ens"]
        attrs["ens"] = merge(Dict{String,Any}("long_name" => "ensemble member"), _attrs_for(ctl, "ens"))
    end
    ne = length(ctl.edef)

    tab = usepdef ? PdefTable(ctl) : nothing
    for (iv, v) in enumerate(ctl.vars)
        v.name in reserved && error("Variable name $(v.name) clashes with a coordinate name")
        haskey(handles, v.name) && error("Duplicate variable name $(v.name)")
        hasz = v.levs > 0
        d = [xd, yd]
        sz = [nxo, nyo]
        hasz && (push!(d, levdim(v.levs)); push!(sz, v.levs))
        push!(d, "time"); push!(sz, td.n)
        hase && (push!(d, "ens"); push!(sz, ne))
        N = length(sz)
        if usepdef
            partner = 0
            if v.vecpair > 0
                k = findfirst(w -> w !== v && w.vecpair == v.vecpair, ctl.vars)
                k !== nothing && (partner = k)
            end
            a = GrADSPdefVariable{N}(r, iv, hasz, hase, Tuple(sz), tab, partner, v.isu)
        else
            T = eltype_of(v.dfrm)
            a = GrADSVariable{T,N}(r, iv, hasz, hase, Tuple(sz))
        end
        push!(names, v.name)
        handles[v.name] = a
        dims[v.name] = d
        at = Dict{String,Any}()
        isempty(v.description) || (at["long_name"] = v.description)
        at["grads_undef"] = ctl.undef
        merge!(at, _attrs_for(ctl, v.name))
        attrs[v.name] = at
    end
    gattrs = Dict{String,Any}("title" => ctl.title, "grads_descriptor" => ctl.path,
        "grads_dset" => ctl.dset)
    if ctl.pdef !== nothing
        gattrs["grads_pdef"] = join([string(ctl.pdef.isize), string(ctl.pdef.jsize), ctl.pdef.kind,
            string.(ctl.pdef.vals)...], " ")
        gattrs["grads_pdef_mode"] = string(pdef)
    end
    merge!(gattrs, _attrs_for(ctl, "global"))
    GrADSDataset(ctl, r, pdef, names, handles, dims, attrs, gattrs)
end

Base.haskey(ds::GrADSDataset, k::AbstractString) = haskey(ds.handles, k)
Base.haskey(ds::GrADSDataset, k::Symbol) = haskey(ds.handles, string(k))
Base.getindex(ds::GrADSDataset, k::AbstractString) = ds.handles[k]
Base.keys(ds::GrADSDataset) = ds.varnames

function Base.show(io::IO, ds::GrADSDataset)
    print(io, "GrADSDataset(\"", ds.ctl.path, "\"; ", length(ds.ctl.vars), " variables",
        ds.ctl.pdef === nothing ? "" : ", pdef=:$(ds.mode)", ")")
end

YAXArrayBase.get_var_handle(ds::GrADSDataset, name; persist=true) = ds.handles[string(name)]
YAXArrayBase.get_varnames(ds::GrADSDataset) = copy(ds.varnames)
YAXArrayBase.get_var_dims(ds::GrADSDataset, name) = copy(ds.dims[string(name)])
YAXArrayBase.get_var_attrs(ds::GrADSDataset, name) = copy(ds.attrs[string(name)])
YAXArrayBase.get_global_attrs(ds::GrADSDataset) = copy(ds.gattrs)
YAXArrayBase.allow_missings(::GrADSDataset) = true

"""
    GrADSDatasets

Read-only YAXArrays.jl backend for GrADS gridded binary data (`.ctl` descriptor
files), supporting templates, ensembles, non-float data types, sequential files,
headers/trailers and PDEF (pre-projected) grids.

    using YAXArrays, GrADSDatasets
    ds = open_dataset("model.ctl")
"""
module GrADSDatasets

import DiskArrays
import YAXArrayBase

export GrADSDataset

include("times.jl")
include("gausstables.jl")
include("ctl.jl")
include("layout.jl")
include("pdef.jl")
include("arrays.jl")
include("dataset.jl")

function __init__()
    YAXArrayBase.backendlist[:grads] = GrADSDataset
    # put the .ctl rule first so that it wins over catch-all rules of other backends
    filter!(p -> first(p) != r"\.ctl$"i, YAXArrayBase.backendregex)
    pushfirst!(YAXArrayBase.backendregex, r"\.ctl$"i => GrADSDataset)
end

end

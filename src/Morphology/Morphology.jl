module Morphology

export bridge,
    branch,
    bwareamaxfilt,
    bwareamaxfilt!,
    bwperim,
    fill_holes,
    hbreak,
    hbreak!,
    make_hbreak_dict,
    morph_fill,
    imextendedmin,
    imhmin,
    imregionalmin,
    strel_octagon,
    strel_disk,
    reconstruct,
    impose_minima,
    get_areas,
    get_max_label,
    filt_except_label

include("branch.jl")
include("bridge.jl")
include("bwareamaxfilt.jl")
include("bwperim.jl")
include("dilate-by-row-runs.jl")
include("fill-holes.jl")
include("hbreak.jl")
include("lut/lutbridge.jl")
include("lut/lutfill.jl")
include("minima-transform.jl")
include("morph-fill.jl")
include("operator.jl")
include("reconstruction.jl")
include("special-strels.jl")

end

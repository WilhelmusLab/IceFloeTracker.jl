"""

This module documents the simplified IFT pipeline calibrated and validated in the paper
"Automatic sea ice classification, floe detection, and tracking with IceFloeTracker.jl" by
Watkins et al., submitted to IEEE Transactions in Geoscience and Remote Sensing (TGRS).

The pipeline contains distinct struct/functor pairs and uses both semantic and object-based 
analysis techniques. It introduces Preprocess() and Classify() functors, extending the Segment()
and Track() functors in LopezAcosta2019 and LopezAcosta2019Tiling.

"""

module TGRS2026

using Images
using DataFrames
import Dates: Day
import StatsBase: mean

import ..Filtering:
    ContrastLimitedAdaptiveHistogramEqualization,
    nonlinear_diffusion,
    PeronaMalikDiffusion,
    unsharp_mask

import ..ImageUtils:
    get_tiles

import ..Morphology:
    strel_disk

import ..Preprocessing:
    apply_landmask,
    apply_landmask!,
    Watkins2026CloudMask

import ..Segmentation:
    objectwise_comparison,
    dist_morph_split,
    ExternalBoundary,
    kmeans_binarization,
    IceDetectionBrightnessMidpoint,
    PolygonConvexArea,
    regionprops_table,
    remove_small_segments!,
    remove_large_segments!,
    view_seg,
    view_seg_random

import ..Tracking:
    ChainedFilterFunction,
    DistanceThresholdFilter,
    FloeTracker,
    LogLogQuadraticTimeDistanceFunction,
    MinimumWeightMatchingFunction,
    PiecewiseLinearThresholdFunction,
    RelativeErrorThresholdFilter,
    ShapeDifferenceThresholdFilter,
    PsiSCorrelationThresholdFilter

import ..Pipeline: 
    IceFloeSegmentationAlgorithm,
    IceFloePreprocessingAlgorithm

abstract type IceFloeClassificationAlgorithm end

"""
   Preprocess(
        diffusion_algorithm = PeronaMalikDiffusion(λ=0.1, K=0.1, niters=5, g="exponential")
        adapthisteq_params = (nbins=256, rblocks=8, cblocks=8, clip=0.99) # rblocks/cblocks not used yet -- add with CLAHE.jl
        unsharp_mask_params = (radius=50, amount=0.2, threshold=0.01)
    )
    Preprocess()(img, cloudmask, landmask)

    Converts input image to grayscale, then preprocesses by applying nonlinear diffusion,
    adaptive histogram equalization, and unsharp masking. Diffusion and unsharp masking are applied
    to each tile, while the adaptive histogram equalization is divided according to the parameter
    specifications.

    Note: results are strongly sensitive to the choice of rblocks, cblocks, and clipping. Large clipping parameters with
    small blocks results in noisy images and poor performance. With larger blocks, a higher clipping parameter can help.

"""
@kwdef struct Preprocess <: IceFloePreprocessingAlgorithm
    diffusion_algorithm = PeronaMalikDiffusion(; λ=0.1, K=0.1, niters=7, g="exponential")
    adapthisteq_algorithm = ContrastLimitedAdaptiveHistogramEqualization(;
            nbins=255,
            rblocks=4,
            cblocks=4,
            clip=1,
        )
    unsharp_mask_params = (radius=50, amount=0.3, threshold=0.01) # TODO: Replace with a sharpen functor
end

function (p::Preprocess)(
    truecolor_image::AbstractArray{<:Union{AbstractRGB,TransparentRGB, AbstractGray, TransparentGray}},
    landmask, 
    tiles
)
    # Cast to grayscale first to save compute time
    proc_img = Gray.(truecolor_image)

    # Diffusion and sharpening
    proc_img .= nonlinear_diffusion(proc_img, tiles, p.diffusion_algorithm)

    adjust_histogram!(
        proc_img, p.adapthisteq_algorithm
    )

    proc_img .= unsharp_mask(
        proc_img,
        p.unsharp_mask_params.radius,
        p.unsharp_mask_params.amount,
        p.unsharp_mask_params.threshold,
    )

    # Re-apply mask so sharpening doesn't bleed into land
    apply_landmask!(proc_img, landmask)
    return proc_img
end

function (p::Preprocess)(
    truecolor_image::AbstractArray{<:Union{AbstractRGB,TransparentRGB, AbstractGray, TransparentGray}},
    landmask,
)
    # Cast to grayscale first to save compute time
    proc_img = Gray.(truecolor_image)

    # Diffusion and sharpening
    proc_img .= nonlinear_diffusion(proc_img, p.diffusion_algorithm)

    adjust_histogram!(
        proc_img, p.adapthisteq_algorithm
    )

    proc_img .= unsharp_mask(
        proc_img,
        p.unsharp_mask_params.radius,
        p.unsharp_mask_params.amount,
        p.unsharp_mask_params.threshold,
    )

    # Re-apply mask so sharpening doesn't bleed into land
    apply_landmask!(proc_img, landmask)
    return proc_img
end

# Q: Is using both Band 1 and Band 2 necessary? 
"""
   Classify(
        bright_ice_band_1_minimum=0.681
        cloud_band_2_minimum=0.147
        cloud_band_7_minimum=0.254
        water_band_1_maximum=0.106
        key=Dict("land"=>0, "water"=>1, "dark_ice"=>2, "bright_ice"=>3, "cloud"=>4)
        cloud_mask_algorithm=Watkins2026CloudMask(band_2_threshold=cloud_band_2_minimum, band_7_threshold=cloud_band_7_minimum)
        ice_mask_algorithm=IceDetectionBrightnessMidpoint(; minimum_reflectance=bright_ice_band_1_minimum)
    )
    Classify()(false_color_image, land_mask)

Classifies an image into land, water, ice, and cloud using the Watkins2026 cloud mask
and the IceDetectionBrightnessMidpoint algorithm.

Inputs
- `bright_ice_band_1_minimum`: Reflectance minimum passed to the default ice mask algortihm
- `cloud_band_2_minimum`: Passed to cloud mask algorithm
- `cloud_band_7_minimum`: Passed to cloud mask algorithm
- `water_band_1_maximum`: Threshold to divide ocean pixels into water and ice categories.
- `key`: Specifies the integers used to encode the classification for the returned label map.
- `cloud_mask_algorithm`: Function mapping a falsecolor image to a cloud mask
- `ice_mask_algorithm`: Function mapping a grayscale image to an ice mask

"""
@kwdef struct Classify <: IceFloeClassificationAlgorithm
    bright_ice_band_1_minimum=0.681
    cloud_band_2_minimum=0.147
    cloud_band_7_minimum=0.254
    water_band_1_maximum=0.106
    key=Dict("land"=>0, "water"=>1, "dark_ice"=>2, "bright_ice"=>3, "cloud"=>4)
    cloud_mask_algorithm=Watkins2026CloudMask(band_2_threshold=cloud_band_2_minimum, band_7_threshold=cloud_band_7_minimum)
    ice_mask_algorithm=IceDetectionBrightnessMidpoint(; minimum_reflectance=bright_ice_band_1_minimum)
end

function (c::IceFloeClassificationAlgorithm)(false_color_image, land_mask)::Matrix{Int64}
    fc_masked = apply_landmask(false_color_image, land_mask)
    clouds = c.cloud_mask_algorithm(fc_masked)
    bright_ice = Gray.(blue.(apply_landmask(fc_masked, clouds))) |> c.ice_mask_algorithm
    water = apply_landmask(blue.(fc_masked) .< c.water_band_1_maximum, land_mask)
    
    classified_image = zeros(Int64, size(false_color_image)) .+ c.key["land"]
    classified_image[land_mask .== 0] .= c.key["dark_ice"] # set all ocean pixels to dark ice
    classified_image[water .> 0] .= c.key["water"] # then apply the explicit masks
    classified_image[bright_ice .> 0] .= c.key["bright_ice"]
    classified_image[clouds .> 0] .= c.key["cloud"]
    classified_image[land_mask .> 0] .= c.key["land"]
    
    return classified_image
end

"""
    Segment(
        coastal_buffer_structuring_element::AbstractMatrix{Bool} = strel_disk(25)
        tile_settings = (; rblocks=1, cblocks=1)
        min_ocean_pixel_count = 5000
        preprocessing_algorithm = TGRS2026.Preprocess()
        classification_algorithm = TGRS2026.Classify()
        kmeans_binarization_params = (k=4, maxiter=50, random_seed=19),
        adaptive_binarization_params = (window_size=399, percentage=0),
        binary_cleanup_params = (erosion_strel=strel_box((3, 3)), init_max_fill=50, conditional_max_fill=100),
        floe_splitting_params = (
            max_hole_fill=500, 
            max_depth=15, 
            max_depth_ratio=0.5, 
            max_expand=2, 
            opening_strel=strel_box((3, 3))
        ),
        floe_merging_params = (
            minimum_floe_size=64,
            maximum_floe_size=50e4,
            tol_area_fraction=0.01,
            max_coast_mask_overlap=50,
            minimum_probability=0.01,
        )
    )

Function to identify pixel types and detect ice floes from MODIS true color and false color imagery.
Uses k-means and adaptive threshold binarization to generate binary floe masks, then applies the 
@ref[`dist_morph_split`] algorithm to separate floes. A single set of floes is derived from the two candidate
sets using a probability-based sequential merge algorithm. The coastal buffer mask is used to identify 
and remove likely landfast ice segments. Returns a `SegmentedImage` of the true color image.

Inputs
- `coastal_buffer_structuring_element`: Structuring element to dilate the coast mask. Used to identify landfast ice.
- `tile_settings`: Keyword arguments for `get_tiles`.
- `min_ocean_pixel_count`: Minimum number of non-land pixels to run the algorithm on a tile.
- `preprocessing_algorithm`: Algorithm to generate the grayscale image to send to the binarization stage.
    It is called as `preprocessing_algorithm(truecolor, landmask, tiles)`.
- `classification_algorithm`: Algorithm to identify land, water, dark ice, bright ice, and clouds.
- `kmeans_binarization_params`: Keyword arguments for `kmeans_binarization`.
- `adaptive_binarization_params`: Keyword arguments for `AdaptiveThreshold`.
- `binary_cleanup_params`: Keyword arguments for `clean_binary_floes`, applied to both binarized images.
- `floe_splitting_params`: Keyword arguments for `dist_morph_split`, applied to both binarized images.
- `floe_merging_params`: Keyword arguments for `sequential_merge_floes`.
- `intermediate_results_callback`: Optional function called with keyword arguments holding the intermediate images.

""" 
@kwdef struct Segment <: IceFloeSegmentationAlgorithm # TODO: Add type-stabilization for inputs
    coastal_buffer_structuring_element = strel_disk(25)
    tile_settings = (; rblocks=1, cblocks=1)
    min_ocean_pixel_count = 5000
    preprocessing_algorithm::IceFloePreprocessingAlgorithm = Preprocess()
    classification_algorithm::IceFloeClassificationAlgorithm = Classify()
    kmeans_binarization_params = (k=4, maxiter=50, random_seed=19)
    adaptive_binarization_params = (window_size=399, percentage=0)
    binary_cleanup_params = (erosion_strel=strel_box((3, 3)), init_max_fill=50, conditional_max_fill=100)
    floe_splitting_params = (
        max_hole_fill=500, 
        max_depth=15, 
        max_depth_ratio=0.5, 
        max_expand=2, 
        opening_strel=strel_box((3, 3))
    )
    floe_merging_params = (
        minimum_floe_size=64,
        maximum_floe_size=50e4,
        tol_area_fraction=0.01,
        max_coast_mask_overlap=50,
        minimum_probability=0.01,
    )
end

function (s::Segment)(
    truecolor::T₁,
    falsecolor::T₂,
    landmask::T₃,
    coastal_buffer_mask::T₄;
    intermediate_results_callback::Union{Nothing,Function}=nothing,
) where {
    T₁<:AbstractMatrix{<:Union{AbstractRGB,TransparentRGB}},
    T₂<:AbstractMatrix{<:Union{AbstractRGB,TransparentRGB}},
    T₃<:AbstractMatrix{<:Union{Bool,Gray{Bool}}},
    T₄<:AbstractMatrix{<:Union{Bool,Gray{Bool}}},
}
    # Move these conversions down through the function as each step gets support for
    # the full range of image formats
    truecolor_image = float64.(RGB.(truecolor))
    falsecolor_image = float64.(RGB.(falsecolor))
    coastal_buffer_mask = reinterpret(Bool, coastal_buffer_mask)
    landmask = reinterpret(Bool, landmask)

    #TODO: warn if the tile size ends up smaller than 400 px
    tiles = get_tiles(truecolor; s.tile_settings...)

    @info "Preprocess"
    preproc_gray = s.preprocessing_algorithm(truecolor_image, landmask, tiles)

    @info "Classify"
    classifier = s.classification_algorithm
    classified_image = classifier(falsecolor_image, landmask)
    masks = Dict(k => classified_image .== classifier.key[k] for k in keys(classifier.key))
    push!(masks, "coastal_buffer_mask" => coastal_buffer_mask)

    # Then check for sufficient ocean pixels (speed up for large images)
    filtered_tiles = filter(
        t -> sum(.!masks["land"][t...]) > s.min_ocean_pixel_count, tiles
    )

    @info "Detect Floes"
    kmeans_binarized_image = kmeans_binarization(
        preproc_gray, masks, filtered_tiles;
        cluster_selection_algorithm = r -> r["bright_ice"], # Selects the bright ice mask for cluster selection
        s.kmeans_binarization_params...
    ) .> 0
    kmeans_binarized_image = clean_binary_floes(
        kmeans_binarized_image, masks; s.binary_cleanup_params...
    )
    
    adaptive_binarized_image = binarize(
        preproc_gray, AdaptiveThreshold(; s.adaptive_binarization_params...)
    ) .> 0
    adaptive_binarized_image = clean_binary_floes(
        adaptive_binarized_image, masks; s.binary_cleanup_params...
    )

    # Alternatively: Same settings, but multiple binarizations
    candidate_splits = dist_morph_split.(
        [kmeans_binarized_image, 
         adaptive_binarized_image]; s.floe_splitting_params...
    )

    @info "Joining segmentation results"
    final_floes = sequential_merge_floes(candidate_splits, falsecolor_image, masks; s.floe_merging_params...)

    # Re-label so there are no missing numbers in the component list
    final_floes .= label_components(final_floes)

    # Return the original truecolor image, segmented
    segments_tc = SegmentedImage(truecolor_image, final_floes)
    segments_fc = SegmentedImage(falsecolor_image, final_floes)
    

    if !isnothing(intermediate_results_callback)
        colorview_random = n0f8.(view_seg_random(segments_tc))
        segment_mean_truecolor = n0f8.(view_seg(segments_tc))
        segment_mean_falsecolor = n0f8.(view_seg(segments_fc))
        classified = colorize_classification(classified_image;
            color_map=Dict(
                 classifier.key["land"] => RGB(0),
                 classifier.key["water"] => RGB(0.018, 0.49, 0.64),
                 classifier.key["dark_ice"] => RGB(0.278, 0.654, 0.82),
                 classifier.key["bright_ice"] => RGB(1),
                 classifier.key["cloud"] => RGB(0.84, 0.73, 0.94),
             ))
        intermediate_results_callback(;
            truecolor,
            falsecolor,
            coastal_buffer_mask = Gray.(masks["coastal_buffer_mask"]),
            cloud_mask = Gray.(masks["cloud"]),
            ice_mask = Gray.(masks["bright_ice"]),
            preprocessed = n0f8.(preproc_gray),
            classified = n0f8.(classified),
            kmeans_binarized = kmeans_binarized_image .> 0,
            adaptive_binarized = adaptive_binarized_image .> 0,
            final_floes = colorview_random,
            labels_map = final_floes,
            segment_mean_falsecolor = segment_mean_falsecolor,
            segment_mean_truecolor = segment_mean_truecolor,
        )
    end
    return segments_tc
end

"""
    extended_regionprops_table(
        img_indexmap,
        falsecolor_image,
        masks;
        boundary_radius=15,
        properties=[
            :label, :area, :perimeter, :bbox,
            :centroid, :convex_area, :major_axis_length,
            :minor_axis_length, :orientation,
            :circularity, :solidity],
        probability_function=LogisticRegressionFilter,
        convex_area_algorithm=PolygonConvexArea(),
    )

Calls @ref[`regionprops_table`] with the provided `properties` list. Then, adds information on
floe-average overlap with the provided `masks` (expects Dict with mask name => binary mask), 
band-average reflectances from the falsecolor image, and band-average boundary contrast. Finally, uses
a provided probability function to add a `probability` column indicating the likelihood the object
is an ice floe.

"""
function extended_regionprops_table(
    img_indexmap,
    falsecolor_image,
    masks;
    boundary_radius=15,
    properties=[
        :label, :area, :perimeter, :bbox,
        :centroid, :convex_area, :major_axis_length,
        :minor_axis_length, :orientation,
        :circularity, :solidity],
    probability_function=LogisticRegressionFilter,
    convex_area_algorithm=PolygonConvexArea(),
)
    img_indexmap = copy(img_indexmap)
    indices = component_indices(img_indexmap)

    props_df = regionprops_table(
        img_indexmap, falsecolor_image;
        properties=properties,
        extra_properties=[
              :b7_mean_reflectance => r -> mean(red.(r)),
              :b2_mean_reflectance => r -> mean(green.(r)),
              :b1_mean_reflectance => r -> mean(blue.(r)),
              :b7_mean_boundary_reflectance => ExternalBoundary(r -> mean(red.(r)); radius=boundary_radius),
              :b2_mean_boundary_reflectance => ExternalBoundary(r -> mean(green.(r)); radius=boundary_radius),
              :b1_mean_boundary_reflectance => ExternalBoundary(r -> mean(blue.(r)); radius=boundary_radius),
        ],
        convex_area_algorithm=convex_area_algorithm,
    )

    props_df[:, :b7_mean_boundary_contrast] = props_df[:, :b7_mean_reflectance] .- props_df[:, :b7_mean_boundary_reflectance]
    props_df[:, :b2_mean_boundary_contrast] = props_df[:, :b2_mean_reflectance] .- props_df[:, :b2_mean_boundary_reflectance]
    props_df[:, :b1_mean_boundary_contrast] = props_df[:, :b1_mean_reflectance] .- props_df[:, :b1_mean_boundary_reflectance]

    # Return empty dataframe if no floes in image
    if nrow(props_df) == 0
         props_df[!, :length_scale] = Float64[]
         for k in keys(masks)
             props_df[!, Symbol(k, "_fraction")] = Float64[]
         end
         props_df[!, :probability] = Float64[]
         return props_df
     end

    transform!(props_df, :area => ByRow(x -> x^0.5) => :length_scale)

    # Don't allow circularity or solidity greater than 1
    transform!(props_df, :solidity => ByRow(x -> minimum([x, 1])) => :solidity)
    transform!(props_df, :circularity => ByRow(x -> minimum([x, 1])) => :circularity)

    # Add eccentricity
    transform!(props_df, [:major_axis_length, :minor_axis_length] => ByRow((a,b) -> sqrt(a^2 - b^2) ./ a) => :eccentricity)

    # Get the average area coverage for each of the masks
    mask_mean(r, mask) = mean(mask[indices[r]])
    for k in keys(masks)
        props_df[:, Symbol(k, "_fraction")] = mask_mean.(props_df[:, :label], [masks[k]])
    end

    # TODO: generalize to include inplace option
    props_df[:, :probability] .= probability_function(props_df)

    return props_df
end

"""LogisticRegressionFilter(df;
    coefs = Dict(
        "intercept"           => -24.2176,
        "b1_mean_reflectance" => 14.7871,
        "b1_mean_boundary_contrast" => 12.7095,
        "b7_mean_boundary_contrast" => -10.1608,
        "solidity"            => 12.8616,
        "eccentricity"        => -2.6240,
        )
    )

Apply the logistic regression function with the provided set of coefficients. Returns a vector
with probabilities. 

"""
function LogisticRegressionFilter(df;
    coefs=Dict(
        "intercept"           => -24.2176,
        "b1_mean_reflectance" => 14.7871,
        "b1_mean_boundary_contrast" => 12.7095,
        "b7_mean_boundary_contrast" => -10.1608,
        "solidity"            => 12.8616,
        "eccentricity"        => -2.6240,
    )
)
    colnames = [x for x in keys(coefs)]
    b = [x for x in values(coefs)]
    df_ = copy(df)
    df_[:, :intercept] .= 1
    return 1 ./ (1 .+ exp.(-Matrix(df_[:, colnames]) * b))
end

"""
    clean_binary_floes(binary_img, masks;
        erosion_strel=strel_box((3,3)),
        init_max_fill=100,
        conditional_max_fill=500
    )

Fill holes in a binary mask. First, fill holes in the eroded floe shapes
up to size `init_max_fill`. Then, fill holes up to `conditional_max_fill`
if those holes are either "ice" or "cloud" in the corresponding `masks` dictionary.
Finally, reset any filled holes that intersect with the boundary.

"""
function clean_binary_floes(
    binary_img,
    masks;
    erosion_strel=strel_box((3, 3)),
    init_max_fill=100,
    conditional_max_fill=500,
)
    out = deepcopy(binary_img)
    apply_landmask!(out, masks["land"])
    apply_landmask!(out, masks["water"])

    # 1. Shrink objects using the provided structuring element
    eroded_img = erode(out, erosion_strel)

    # 2. After shrinking, fill holes
    filled = .!imfill(.!eroded_img, (0, init_max_fill)) # Test how permissive this is. Should we use imfill instead?

    # 3. Identify filled holes which are part of the ice mask or the cloud mask
    filled .= filled .&& (masks["dark_ice"] .|| masks["bright_ice"] .|| masks["cloud"])
    filled .= .!imfill(.!filled, (0, conditional_max_fill))

    # 4. Use morphological closing to further limit openings
    filled .= closing(filled, erosion_strel)
    filled .= filled .&& (masks["dark_ice"] .|| masks["bright_ice"] .|| masks["cloud"])

    # 5. Set any of these filled pixels to 1 in the output image.
    out[filled .> 0] .= 1
    opening!(out)

    # 6. If the filled region intersects with a boundary, remove it
    filled .= out .!= binary_img
    out[filled .&& .! clearborder(filled)] .= 0

    return out
end

"""
    sequential_merge_floes(
        labeled_imgs, falsecolor_image, masks;
        minimum_floe_size=100,
        maximum_floe_size=50e4,
        max_coast_mask_overlap=50,
        tol_area_fraction=0.01,
        minimum_probability=0.01,
    )
Sequentially compare the images in `labeled_imgs` using `objectwise_comparison`.
Use the area-weighted average of object probabilities within clusters of mutually
overlapping objects to select objects to keep--winner take all. Returns a single
labeled image.
"""
function sequential_merge_floes(labeled_imgs, falsecolor_image, masks;
    minimum_floe_size=100,
    maximum_floe_size=50e4,
    max_coast_mask_overlap=50,
    tol_area_fraction=0.01,
    minimum_probability=0.01,
)
    n = length(labeled_imgs)
    labeled_imgs = copy(labeled_imgs)
    remove_small_segments!.(labeled_imgs, [minimum_floe_size])
    remove_large_segments!.(labeled_imgs, [maximum_floe_size])

    # Initialize with the first image
    init_img = labeled_imgs[1]
    init_indices = component_indices(init_img) 
    df1 = extended_regionprops_table(
        init_img, falsecolor_image, masks
    )

    drop_segments(a, r, c) = (r < minimum_probability) || 
        (a < minimum_floe_size) || (maximum_floe_size < a) ||
        (a * c > max_coast_mask_overlap)
    remove_labels = subset(df1, [:area, :probability, :coastal_buffer_mask_fraction] => ByRow(drop_segments)).label
    _remove_labels!(init_img, init_indices, remove_labels)
    subset!(df1, :label => ByRow(l -> l ∉ remove_labels))

    for i in 2:n
        comp_img = copy(labeled_imgs[i])
        comp_indices = component_indices(comp_img)

        df2 = extended_regionprops_table(
            comp_img, falsecolor_image, masks
        )
        remove_labels = subset(df2, [:area, :probability, :coastal_buffer_mask_fraction] => ByRow(drop_segments)).label
        _remove_labels!(comp_img, comp_indices, remove_labels)
        subset!(df2, :label => ByRow(l -> l ∉ remove_labels))

        df_comp = objectwise_comparison(
            df1, df2,
            init_img, comp_img;
            minimum_area_fraction=tol_area_fraction
        )
        df_comp[:, :cluster] .= df_comp[:, :label1]
       
        if nrow(df_comp) > 0
            # Identify clusters of mutually overlapping objects
            while true
                previous_clusters = copy(df_comp[:, :cluster])
                transform!(groupby(df_comp, :label1), [:cluster] => (r -> minimum(r)) => :cluster)
                transform!(groupby(df_comp, :label2), [:cluster] => (r -> minimum(r)) => :cluster)
                (df_comp[:, :cluster] == previous_clusters) && break
            end

            # Compute area-weighted probability within clusters
            # Note: Dropping duplicate rows first is necessary!
            _weighted_average(a, p) = sum(p .* a) / sum(a)
            cluster_scores = innerjoin(
                combine(groupby(unique(df_comp, :label1), :cluster), [:area1, :probability1] => _weighted_average => :weighted_probability1),
                combine(groupby(unique(df_comp, :label2), :cluster), [:area2, :probability2] => _weighted_average => :weighted_probability2),
                on=:cluster
            )
            transform!(cluster_scores,
                [:weighted_probability1, :weighted_probability2] =>
                    ByRow((w1, w2) -> w1 < w2) => :select_cluster2
            )
            df_comp = outerjoin(df_comp, cluster_scores, on=:cluster)
            

            # Remove labels if cluster 2 is more probable
            remove_labels1 = subset(df_comp, :select_cluster2).label1
            
            # Add labels from current image with no overlaps or with higher probability clusters
            no_matches = setdiff(df2.label, df_comp.label2)
            add_labels2 = union(no_matches, subset(df_comp, :select_cluster2).label2)

            if (length(remove_labels1) > 0) || (length(add_labels2) > 0)
                _merge_arrays!(
                    init_img, init_indices, comp_indices,
                    remove_labels1, add_labels2
                )
                
                remove_small_segments!(init_img, minimum_floe_size)
                init_img .= label_components(init_img)
                init_indices = component_indices(init_img)
                df1 = extended_regionprops_table(
                    init_img, falsecolor_image, masks
                )
            end
        else
            _merge_arrays!(init_img, init_indices, comp_indices, Int64[], df2.label)
            remove_small_segments!(init_img, minimum_floe_size)
            init_img .= label_components(init_img)
            init_indices = component_indices(init_img)
            if i < n
                df1 = extended_regionprops_table(
                     init_img, falsecolor_image, masks; properties=properties
                )
            end
        end
    end

    # Cleanup: merging floes can produce isolated pixels where boundaries collide.
    init_img .= label_components(init_img)
    remove_small_segments!(init_img, minimum_floe_size)
    init_img .= label_components(init_img)
    return init_img
end

"""
    _merge_arrays!(
        output,
        indices1,
        indices2,
        remove_labels,
        add_labels
    )

Update output by (1) removing the labels for each `L1` the list `remove_labels` by setting everything in `indices1[L1]` to 0 and then (2)
writing `L2` into labels1 for each `L2` in `add_labels`.
"""
function _merge_arrays!(output, indices1, indices2, remove_labels, add_labels)
    _remove_labels!(output, indices1, remove_labels)
    _assign_labels!(output, indices2, add_labels;
        offset=maximum(output))
end

"""
    _assign_labels!(output, indices, labels; offset=0)

Insert each label from list `labels` into `output` using 
the indices dictionary `indices`. Optional `offset` integer
can be added to avoid duplicating an existing label.

"""
function _assign_labels!(output, indices, labels; offset=0)
    foreach(labels) do label
        output[indices[label]] .= label + offset
    end
end

"""
    _remove_labels!(output, indices, remove_labels)

Remove regions of `output` by setting the indices to 0.
The labels in `remove_labels` correspond to the dictionary
keys in `indices`.

"""
function _remove_labels!(output, indices, remove_labels)
    foreach(remove_labels) do label
        output[indices[label]] .= 0
    end
end


"""
    colorize_classification(labeled_image; color_map)

Convenience function to make an image from a classified image, using
the dictionary `color_map=Dict(label_integer => color)`. Defaults correspond
to the categories in Classify().
"""
function colorize_classification(labeled_image;
    color_map=Dict(
        0=>RGB(0),
        1=>RGB(0.018, 0.49, 0.64),
        2=>RGB(0.278, 0.654, 0.82),
        3=>RGB(1),
        4=>RGB(0.84, 0.73, 0.94)
    )
)
    return n0f8.(map(i -> color_map[i], labeled_image))
end


#### Tracker parameters ####
const max_travel_distance_filter = DistanceThresholdFilter(;
    threshold_function=LogLogQuadraticTimeDistanceFunction()
)

const area_relative_error_filter = RelativeErrorThresholdFilter(;
    variable=:area,
    threshold_function=PiecewiseLinearThresholdFunction(;
        minimum_area=100, maximum_area=700, minimum_value=0.43, maximum_value=0.17
    ),
)

const convex_area_relative_error_filter = RelativeErrorThresholdFilter(;
    variable=:convex_area,
    threshold_function=PiecewiseLinearThresholdFunction(;
        minimum_area=100, maximum_area=700, minimum_value=0.44, maximum_value=0.25
    ),
)

const major_axis_relative_error_filter = RelativeErrorThresholdFilter(;
    variable=:major_axis_length,
    threshold_function=PiecewiseLinearThresholdFunction(;
        minimum_area=100, maximum_area=700, minimum_value=0.27, maximum_value=0.13
    ),
)

const minor_axis_relative_error_filter = RelativeErrorThresholdFilter(;
    variable=:minor_axis_length,
    threshold_function=PiecewiseLinearThresholdFunction(;
        minimum_area=100, maximum_area=700, minimum_value=0.28, maximum_value=0.1
    ),
)

const shape_difference_filter = ShapeDifferenceThresholdFilter(;
    threshold_function=PiecewiseLinearThresholdFunction(;
        minimum_area=100, maximum_area=700, minimum_value=0.47, maximum_value=0.31
    ),
)

const psi_s_correlation_filter = PsiSCorrelationThresholdFilter(;
    threshold_function=PiecewiseLinearThresholdFunction(;
        minimum_area=100, maximum_area=700, minimum_value=0.86, maximum_value=0.96
    ),
)

const FilterFunctions = [
    max_travel_distance_filter,
    area_relative_error_filter,
    convex_area_relative_error_filter,
    major_axis_relative_error_filter,
    minor_axis_relative_error_filter,
    shape_difference_filter,
    psi_s_correlation_filter,
]

const MatchingColumns = [
    :scaled_distance,
    :relative_error_area,
    :relative_error_convex_area,
    :relative_error_major_axis_length,
    :relative_error_minor_axis_length,
    :psi_s_correlation_score,
    :scaled_shape_difference,
]
"""
    Track()

Track shapes across images using the LogLogQuadratic distance filter, the ChainedFilterFunction,
and the MinimumWeightMatchingFunction.

"""
function Track(;
    filter_function=ChainedFilterFunction(; filters=FilterFunctions),
    matching_function=MinimumWeightMatchingFunction(
        columns=MatchingColumns,
        weights=ones(7),
    ),
    minimum_area=300, # Minimum floe area for tracking
    maximum_area=90e3, # Maximum floe area for tracking
    maximum_time_step=Day(1), # Maximum length of time to skip
)
    return FloeTracker(;
        filter_function, matching_function, minimum_area, maximum_area, maximum_time_step
    )
end
end

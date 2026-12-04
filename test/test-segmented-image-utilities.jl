@testitem "segmentation_summary" begin
    using Images: SegmentedImage
    """
    Test the segmentation measurements for one label map.
    """
    function test_segmentation_summary_properties(label_map; kwargs...)
        segmented = SegmentedImage(label_map, label_map)
        summary = segmentation_summary(segmented)
        for (key, value) in kwargs
            @test isequal(summary[key], value)
        end
    end

    test_segmentation_summary_properties([0]; labeled_fraction=0.0)
    test_segmentation_summary_properties([1]; labeled_fraction=1.0)
    test_segmentation_summary_properties([0 0]; labeled_fraction=0.0)
    test_segmentation_summary_properties([0 1]; labeled_fraction=0.5)
    test_segmentation_summary_properties([1 0]; labeled_fraction=0.5)
    test_segmentation_summary_properties([1 1]; labeled_fraction=1.0)
    test_segmentation_summary_properties([1 0 0]; labeled_fraction=1 / 3)
    test_segmentation_summary_properties([1 1 0]; labeled_fraction=2 / 3)
    test_segmentation_summary_properties(
        [
            1 1
            1 1
        ];
        labeled_fraction=1.0,
    )
end
@testitem "segmentation_comparison" begin
    using Images: SegmentedImage

    """
    Test the segmentation comparison for two label maps.
    """
    function test_segmentation_properties(label_map_1, label_map_2; kwargs...)
        segmented_1 = SegmentedImage(label_map_1, label_map_1)
        segmented_2 = SegmentedImage(label_map_2, label_map_2)
        comparison = segmentation_comparison(segmented_1, segmented_2)
        for (key, value) in kwargs
            @test isequal(comparison[key], value)
        end
    end

    """
    Test the segmentation comparison for the same label_map.
    """
    function test_identical_segmentation_properties(label_map; kwargs...)
        return test_segmentation_properties(label_map, label_map; kwargs...)
    end

    # Self-similar results with zero labels
    test_identical_segmentation_properties([0]; recall=NaN)
    test_identical_segmentation_properties([0 0]; recall=NaN)
    test_identical_segmentation_properties([0 0 0]; recall=NaN)
    test_identical_segmentation_properties(
        [
            0 0 0
            0 0 0
            0 0 0
        ];
        recall=NaN,
    )

    # Self-similar results with all non-zero labels
    test_identical_segmentation_properties([1]; recall=1)
    test_identical_segmentation_properties([1 2]; recall=1)
    test_identical_segmentation_properties([1 2 3]; recall=1)

    # Different label indices
    # The checks should be agnostic to what the label indices are
    test_segmentation_properties([1], [2]; recall=1)
    test_segmentation_properties([1, 2], [2, 1]; recall=1)
    test_segmentation_properties([1 2 3], [3 1 2]; recall=1)

    # recall, precision and F_score
    test_segmentation_properties([0 0], [0 1]; recall=NaN, precision=0, F_score=NaN)
    test_segmentation_properties([0 1], [0 0]; recall=0.0, precision=NaN, F_score=NaN)
    test_segmentation_properties([0 1], [1 0]; recall=0.0, precision=0.0, F_score=NaN)
    test_segmentation_properties([0 1], [0 1]; recall=1.0, precision=1.0, F_score=1.0)
    test_segmentation_properties(
        [0 1], [1 1]; recall=1.0, precision=0.5, F_score=2 * (1 * 0.5) / (1 + 0.5)
    )
    test_segmentation_properties(
        [1 1], [0 1]; recall=0.5, precision=1.0, F_score=2 * (1 * 0.5) / (1 + 0.5)
    )
    test_segmentation_properties([1 1], [1 1]; recall=1.0, precision=1.0)
    test_segmentation_properties(
        [1 1 1],
        [1 0 0];
        recall=1 / 3,
        precision=1.0,
        F_score=2 * (1 * (1 / 3)) / (1 + (1 / 3)),
    )
    test_segmentation_properties([1 1 1], [1 1 0]; recall=2 / 3, precision=1.0)
    test_segmentation_properties([1 1 1], [1 1 1]; recall=3 / 3, precision=1.0)
    test_segmentation_properties([1 0 0], [1 1 1]; recall=1, precision=1 / 3)
    test_segmentation_properties([1 1 0], [1 1 1]; recall=1, precision=2 / 3)
    test_segmentation_properties([1 1 1], [1 1 1]; recall=1, precision=1.0)
end

@testitem "stitch_clusters" begin

    # test stitch_clusters by creating an image indexmap with
    # a rectangle divided into 4 clusters, and use the stitch_clusters
    # function to put it back together again

    import IceFloeTracker: get_tiles, stitch_clusters
    import Images: SegmentedImage, labels_map, Gray

    test_im = zeros(Int64, (10, 10))
    test_im[2:5, 2:5] .= 1
    test_im[6:9, 2:5] .= 2
    test_im[2:5, 6:9] .= 3
    test_im[6:9, 6:9] .= 4
    tiles = get_tiles(test_im, 5) # divide into 4 tiles
    segments = SegmentedImage(Gray.(ones(size(test_im))), test_im)
    stitched_segments = labels_map(stitch_clusters(segments, tiles))
    @test all(stitched_segments[2:9, 2:9] .== 1)
end

@testitem "expand_regions" begin
    import IceFloeTracker: expand_labels
    # No regions
    @test expand_labels(zeros(Int64, (6, 6)), 1) == zeros(Int64, (6, 6))

    # Two well-separated regions
    @test expand_labels(
        [
            0 0 0 0 0 0
            0 2 2 0 0 0
            0 2 2 0 0 0
            0 2 2 0 1 0
            0 0 0 0 1 0
            0 0 0 0 0 0
        ],
        1,
    ) == [
        0 2 2 0 0 0
        2 2 2 2 0 0
        2 2 2 2 1 0
        2 2 2 2 1 1
        0 2 2 1 1 1
        0 0 0 0 1 0
    ]
    # One region
    @test expand_labels(
        [
            0 0 0 0 0
            0 0 0 0 0
            0 0 1 0 0
            0 0 0 0 0
            0 0 0 0 0
        ],
        1,
    ) == [
        0 0 0 0 0
        0 0 1 0 0
        0 1 1 1 0
        0 0 1 0 0
        0 0 0 0 0
    ]

    # Two adjacent regions
    @test expand_labels(
        [
            0 0 0 0 0
            0 1 1 2 2
            0 1 1 2 2
            0 0 0 0 0
            0 0 0 0 0
        ],
        1,
    ) == [
        0 1 1 2 2
        1 1 1 2 2
        1 1 1 2 2
        0 1 1 2 2
        0 0 0 0 0
    ]

    # Three regions with one pixel between
    @test expand_labels(
        [
            0 0 0 0 0 0 0
            0 1 0 2 0 3 0
            0 0 0 0 0 0 0
        ],
        1,
    ) == [
        0 1 0 2 0 3 0
        1 1 1 2 2 3 3
        0 1 0 2 0 3 0
    ]

    # Three regions with one pixel between
    @test expand_labels(
        [
            0 0 0 0 0
            0 1 0 2 0
            0 0 0 0 0
            0 0 3 0 0
            0 0 0 0 0
        ],
        1,
    ) == [
        0 1 0 2 0
        1 1 1 2 2
        0 1 3 2 0
        0 3 3 3 0
        0 0 3 0 0
    ]

    # Three regions with one pixel between
    @test expand_labels(
        [
            0 0 0 0 0
            0 1 0 2 0
            0 0 3 0 0
            0 0 0 0 0
            0 0 0 0 0
        ],
        1,
    ) == [
        0 1 0 2 0
        1 1 1 2 2
        0 1 3 3 0
        0 0 3 0 0
        0 0 0 0 0
    ]

    # expand_labels(..., 2)
    @test expand_labels(
        [
            0 0 0 0 0 0 0 0 0
            0 0 0 0 0 0 0 0 0
            0 0 1 1 0 0 0 0 0
            0 0 1 1 0 0 0 0 0
            0 0 0 0 0 0 0 0 0
            0 0 0 0 0 2 2 0 0
            0 0 0 0 0 2 2 0 0
            0 0 0 0 0 0 0 0 0
            0 0 0 0 0 0 0 0 0
        ],
        2,
    ) == [
        0 0 1 1 0 0 0 0 0
        0 1 1 1 1 0 0 0 0
        1 1 1 1 1 1 0 0 0
        1 1 1 1 1 1 2 0 0
        0 1 1 1 1 2 2 2 0
        0 0 1 1 2 2 2 2 2
        0 0 0 2 2 2 2 2 2
        0 0 0 0 2 2 2 2 0
        0 0 0 0 0 2 2 0 0
    ]
end

@testitem "segmentation_visualization" begin
    using IceFloeTracker: IceFloeTracker
    import IceFloeTracker: view_seg, view_seg_random
    import Images: SegmentedImage, Gray, N0f8, RGB
    import Random: rand, seed!

    test_im = zeros(Int64, (10, 10))
    test_im[2:5, 2:5] .= 1
    test_im[6:9, 2:5] .= 2
    test_im[2:5, 6:9] .= 3
    test_im[6:9, 6:9] .= 4

    segments = SegmentedImage(Gray.(ones(size(test_im))), test_im)
    cview = view_seg(segments)
    @test typeof(cview) == Matrix{Gray{Float64}}
    @test length(unique(cview)) == 2

    cview = view_seg_random(segments)
    @test typeof(cview) == Matrix{RGB{N0f8}}
    @test length(unique(cview)) == 5

    # test whether the minimum brightness workflows
    seed!(42)
    A = zeros(Int64, 100, 100)
    for ii in CartesianIndices(A)
        A[ii] = rand(Int8)
        (A[ii] == 0) && (A[ii] = 1) # no background
    end
    A = abs.(A)
    cview1 = view_seg_random(SegmentedImage(A, A); min_intensity=0.1)
    cview2 = view_seg_random(SegmentedImage(A, A); min_intensity=0.5)
    println(minimum(Float64.(Gray.(cview1))))
    println(minimum(Float64.(Gray.(cview2))))
    @test 0.2 > minimum(Float64.(Gray.(cview1))) > 0.1
    @test 0.6 > minimum(Float64.(Gray.(cview2))) > 0.5
end

@testitem "remove segments" begin
    using IceFloeTracker

    A = [
        0 0 0 0 0 0 0 0 0
        0 1 1 1 0 0 0 0 0
        0 1 1 1 0 0 0 0 0
        0 1 1 1 0 0 0 0 0
        0 0 0 0 0 0 0 0 0
        0 0 0 0 0 2 2 0 0
        0 0 0 0 0 2 2 0 0
        0 0 0 0 0 0 0 0 0
        0 0 0 0 0 0 0 0 0
    ]

    # Component 2 has 4 pixels, so it should be removed
    remove_small_segments!(A, 5)
    @test unique(A) == [0, 1]

    # Now, component 1 is the only one, and it has more than 5 pixels
    remove_large_segments!(A, 5)
    @test unique(A) == [0]

    # Next to test contrast, we use the original shapes
    A = [
        0 0 0 0 0 0 0 0 0
        0 1 1 1 0 0 0 0 0
        0 1 1 1 0 0 0 0 0
        0 1 1 1 0 0 0 0 0
        0 0 0 0 0 0 0 0 0
        0 0 0 0 0 2 2 0 0
        0 0 0 0 0 2 2 0 0
        0 0 0 0 0 0 0 0 0
        0 0 0 0 0 0 0 0 0
    ]

    # And add an "img" for which we'll compute contrast. Contrast here
    B =
        [
            0 0 0 0 0 0 0 0 0
            0 1 3 1 0 0 0 0 0
            0 1 1 3 0 0 0 0 0
            0 1 2 1 0 0 0 0 0
            0 0 0 0 0 0 0 0 0
            0 0 0 0 0 2 2 0 0
            0 0 0 0 0 2 2 0 0
            0 0 0 0 0 0 0 0 0
            0 0 0 0 0 0 0 0 0
        ] ./ 3

    remove_low_contrast_segments!(A, B, 0.1, 6)
    @test unique(A) == [0, 1]
end

@testitem "get relevant set" begin
    import IceFloeTracker.Segmentation: get_relevant_set
    import DataFrames: groupby

    G = [
        0 0 0 0 0 3 3
        0 1 1 1 0 0 0
        0 1 1 1 0 0 0
        0 1 1 1 0 0 0
        0 0 0 0 2 2 2
        0 0 0 0 2 2 2
        0 0 0 0 2 2 2
    ]

    S = [
        0 0 0 0 0 0 0
        0 1 1 1 0 0 0
        0 1 1 1 0 0 0
        3 3 1 1 0 0 0
        3 3 0 0 2 2 2
        3 3 0 0 2 2 0
        3 3 0 0 2 0 0
    ]

    relevant_set_df = get_relevant_set(G, S)
    R = Dict(
        key.label1 => df_[:, :label2] for
        (key, df_) in pairs(groupby(relevant_set_df, :label1))
    )

    # Tests that
    # 1) the relevant sets can have matched segments without being the same shape
    # 2) ground truth segments with no match don't get added to the set
    # 3) predicted segments with no match don't get added to the set
    @test R[2] == [2] && R[1] == [1] && [3] ∉ values(R) && 3 ∉ keys(R)
end

@testitem "compare_objects" begin
    import IceFloeTracker.Segmentation: objectwise_comparison
    import IceFloeTracker: strel_disk
    import Images: strel_diamond
    import DataFrames: nrow
    
    # simple shapes test: diamond and disk
    labels1 = collect(collect(Int64, strel_diamond((11,11))))
    labels2 = collect(collect(Int64, strel_disk(5)))
    props = [:label, :area, :centroid, :bbox]
    df1 = regionprops_table(labels1; properties=props)
    df2 = regionprops_table(labels2; properties=props)
    
    # Matching shape if datafarmes supplied or calculated in place?
    df_comp = objectwise_comparison(df1, df2, labels1, labels2)
    df_comp2 =  objectwise_comparison(labels1, labels2)
    @test all(names(df_comp) .== names(df_comp2))

    # Object in labels2 fully covers object 1?
    @test df_comp.area1 == df_comp.area_overlap
    @test df_comp.recall[1] == 1.
    @test df_comp.precision[1] ≈ sum(labels1) / sum(labels2)

    # Impossibly high overlap fraction -> no rows returned
    df_comp = objectwise_comparison(df1, df2, labels1, labels2;
        minimum_area_fraction = 2.)
    @test nrow(df_comp) == 0

    df_comp = objectwise_comparison(df1, df2, labels1, labels2,
        similarity_measures=[:includes_centroid, :symmetric_difference, :euclidean_distance])
    @test all(df_comp[1, [:centroid1_in_label2, :centroid2_in_label1]])
    @test df_comp[1, :euclidean_distance] ≈ 0
    @test df_comp[1, :symmetric_difference] ≈
        sum(labels1) + sum(labels2) - 2 * sum(labels1 .& labels2)

end

@testitem "fill-holes" begin
    import IceFloeTracker: strel_disk
    import IceFloeTracker.Segmentation: fill_internal_holes!

    # Make an object with an internal hole
    test_mask = Int64.(collect(strel_disk(25)))
    init_size = sum(test_mask)
    test_mask[20:25, 10:15] .= 0

    fill_internal_holes!(test_mask)
    @test sum(test_mask) .== init_size

end


@testitem "split-floes" begin
    import IceFloeTracker: Watkins2026Dataset, dist_morph_split
    import Images: erode, dilate, strel_box, label_components

    dataset = Watkins2026Dataset(; ref="v0.2")
    case = first(filter(c -> (c.case_number == 6 && c.satellite == "terra"), dataset))

    binary_floes = validated_binary_floes(case) .> 0
    se = strel_box((3, 3))
    dilated_floes = erode(dilate(binary_floes, se), se) # This joins floes in the validated image

    split_floes = IceFloeTracker.dist_morph_split(dilated_floes)
    labeled_floes = label_components(binary_floes)
    # Check that we recover at least most of the floes
    @test length(unique(split_floes)) / length(unique(labeled_floes)) > 0.8
end

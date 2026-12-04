@testitem "_dilate_by_row_runs" begin
    import Images: OffsetArray, centered, dilate, strel_box, strel_diamond
    import Random: Xoshiro

    dilate_by_row_runs(A, se) = IceFloeTracker.Morphology._dilate_by_row_runs(A, se)

    octagon = make_landmask_se()
    disk = strel_disk(25)
    box = strel_box((5, 7))
    # Not symmetric about its center, so offsets applied with the wrong sign are caught.
    asymmetric = centered(Bool[
        1 1 0
        0 1 1
        0 1 0
    ])
    # Row -1 has a gap, so the element cannot be dilated one row run at a time.
    gapped = centered(Bool[
        1 0 1
        1 1 1
        0 1 0
    ])
    # dilate includes the center of the element even when it is false.
    no_center = centered(Bool[
        0 1 0
        0 0 0
        0 0 0
    ])
    # dilate does not follow the mask of a diamond with unequal radii.
    diamond = strel_diamond((3, 7))
    # The run in row -2 lies two columns left of the center, so near the left edge of the
    # image it covers no column at all.
    far_run = centered(Bool[
        1 0 0 0 0
        0 0 1 0 0
        0 0 0 0 0
        0 0 0 0 0
        0 0 0 0 0
    ])

    # A few scattered pixels, so that even the octagon leaves part of the image false.
    scattered(sz) = rand(Xoshiro(1), sz...) .< 0.0002
    function touching_borders(sz)
        A = falses(sz...)
        A[1, 1] = A[end, 3] = A[7, end] = A[end, end] = true
        return A
    end

    # What `f(args...)` returns, or the type of the exception it throws.
    function outcome(f, args...)
        try
            return f(args...)
        catch e
            return typeof(e)
        end
    end

    @testset "matches dilate for $name" for (name, se) in (
        ("octagon", octagon),
        ("disk", disk),
        ("box", box),
        ("asymmetric element", asymmetric),
        ("gapped element", gapped),
        ("element with a run away from the center", far_run),
    )
        # 60 x 70 is smaller than the octagon and the disk but larger than half of them.
        images = (
            scattered((150, 211)), touching_borders((150, 211)), touching_borders((60, 70))
        )
        for A in images
            @test dilate_by_row_runs(A, se) == dilate(A, se)
        end
    end

    @testset "includes the center of the element, as dilate does" begin
        for A in (scattered((150, 211)), touching_borders((150, 211)))
            @test dilate_by_row_runs(A, no_center) == dilate(A, no_center)
        end
    end

    @testset "matches dilate for a diamond with unequal radii" begin
        for A in (scattered((150, 211)), touching_borders((150, 211)))
            @test dilate_by_row_runs(A, diamond) == dilate(A, diamond)
        end
    end

    @testset "square diamond uses row runs and matches dilate" begin
        left_to_dilate(A, se) = IceFloeTracker.Morphology._left_to_dilate(A, se)
        square_diamond = strel_diamond((51, 51))
        for A in (scattered((150, 211)), touching_borders((150, 211)))
            @test !left_to_dilate(A, square_diamond)
            @test dilate_by_row_runs(A, square_diamond) == dilate(A, square_diamond)
        end
    end

    @testset "throws as dilate does for elements it rejects" begin
        small = falses(10, 10)
        small[5, 5] = true
        larger_than_image = octagon
        even_sized = centered(trues(2, 2))
        for se in (larger_than_image, even_sized)
            @test outcome(dilate_by_row_runs, small, se) == outcome(dilate, small, se)
        end
    end

    # dilate throws when a side of the image is at most half of the element (49 for the
    # octagon) and works from one pixel more.
    @testset "image sizes around half of the octagon: $sz" for sz in (
        (49, 200), (50, 200), (200, 49), (200, 50)
    )
        A = touching_borders(sz)
        @test outcome(dilate_by_row_runs, A, octagon) == outcome(dilate, A, octagon)
    end

    @testset "box with a radius larger than its array" begin
        # A 3 x 3 array, but dilate uses the radius: a 5 x 5 box.
        wide_box = strel_box((3, 3); r=2)
        for A in (scattered((150, 211)), touching_borders((150, 211)))
            @test dilate_by_row_runs(A, wide_box) == dilate(A, wide_box)
        end
    end

    @testset "offset-indexed image" begin
        A = OffsetArray(touching_borders((60, 70)), -29:30, -34:35)
        # dilate keeps the offset axes; the values are compared position by position.
        @test dilate_by_row_runs(A, disk) == parent(dilate(A, disk))
    end

    @testset "empty and full images" begin
        for A in (falses(60, 70), trues(60, 70))
            @test dilate_by_row_runs(A, octagon) == dilate(A, octagon)
        end
    end

    @testset "rows with more true pixels than UInt16 can count" begin
        A = falses(3, 70_000)
        A[:, 1:66_000] .= true # each row has more true pixels than typemax(UInt16)
        small_box = strel_box((3, 3))
        @test dilate_by_row_runs(A, small_box) == dilate(A, small_box)
    end
end

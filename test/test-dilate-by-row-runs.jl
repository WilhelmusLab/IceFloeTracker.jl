@testitem "_dilate_by_row_runs" begin
    import Images: centered, dilate, strel_box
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

    # A few scattered pixels, so that even the octagon leaves part of the image false.
    scattered(sz) = rand(Xoshiro(1), sz...) .< 0.0002
    function touching_borders(sz)
        A = falses(sz...)
        A[1, 1] = A[end, 3] = A[7, end] = A[end, end] = true
        return A
    end

    # The type of the exception `f(args...)` throws, or `nothing` if it returns.
    function exception_type(f, args...)
        try
            f(args...)
            return nothing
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

    @testset "throws as dilate does for elements it rejects" begin
        small = falses(10, 10)
        small[5, 5] = true
        larger_than_image = octagon
        even_sized = centered(trues(2, 2))
        for se in (larger_than_image, even_sized)
            expected = exception_type(dilate, small, se)
            @test exception_type(dilate_by_row_runs, small, se) == expected
        end
    end

    @testset "empty and full images" begin
        for A in (falses(40, 60), trues(40, 60))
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

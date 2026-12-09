@testitem "Data" begin
    using Images: RGBA, N0f8, SegmentedImage, Gray
    using DataFrames: nrow, DataFrame, DataFrameRow, subset
    using Dates: DateTime

    @testset "Watkins2026Dataset" begin
        dataset = Watkins2026Dataset(; ref="v0.2")
        @testset "Dataset Properties" begin
            @test dataset isa Dataset
            @test length(dataset) == 378
            @test nrow(info(dataset)) == 378
            @test info(dataset) isa DataFrame
        end
        @testset "Case" begin
            dataset = Watkins2026Dataset(; ref="v0.2")
            @test dataset[1] isa Case
            @test info(dataset[1]) isa DataFrameRow
        end
        @testset "Filtering and Subsetting" begin
            dataset = Watkins2026Dataset(; ref="v0.2")
            filtered_dataset = filter(c -> c.case_number in (1, 2), dataset)
            @test filtered_dataset isa Dataset
            @test length(filtered_dataset) == 4
            subsetted_dataset = subset(dataset, :case_number => c -> c .<= 2)
            @test subsetted_dataset isa Dataset
            @test length(subsetted_dataset) == 4
        end
        @testset "Case Data" begin
            dataset = Watkins2026Dataset(; ref="v0.2")
            case = first(dataset)
            @test name(case) isa String
            @test pass_time(case) isa DateTime
            @test modis_truecolor(case) isa AbstractArray{RGBA{N0f8},2}
            @test modis_falsecolor(case) isa AbstractArray{RGBA{N0f8},2}
            @test modis_landmask(case) isa AbstractArray{<:Gray{Bool},2}
            @test modis_cloudfraction(case) isa AbstractArray{RGBA{N0f8},2}
            @test validated_binary_floes(case) isa AbstractArray{<:Gray{Bool},2}
            @test validated_binary_landfast(case) isa AbstractArray{<:Gray{Bool},2}
            @test validated_labeled_floes(case) isa SegmentedImage
            @test validated_floe_properties(case) isa DataFrame
            @test masie_seaice(case) isa AbstractArray{<:Gray,2}
            @test masie_landmask(case) isa AbstractArray{<:Gray,2}
            _wkt = wkt(case)
            @test _wkt isa String
            @test !isempty(_wkt)
            @test occursin(r"PROJCS|GEOGCS|AUTHORITY|EPSG", _wkt)
        end
    end
end

@testitem "GitHubLoader cache" begin
    import IceFloeTracker.Data: _get_file
    import Downloads: RequestError

    function thrown(f)
        try
            f()
            return nothing
        catch e
            return e
        end
    end

    source_dir = mktempdir()
    cache_dir = mktempdir()
    source = joinpath(source_dir, "present.txt")
    write(source, "floe data")
    source_url = "file://" * source
    missing_url = "file://" * joinpath(source_dir, "missing.txt")

    @testset "missing source" begin
        target = joinpath(cache_dir, "missing", "file.txt")
        error = thrown(() -> _get_file(missing_url, target))
        @test error isa RequestError
        @test !isfile(target)
        @test isempty(readdir(dirname(target)))
    end

    @testset "download into the cache" begin
        target = joinpath(cache_dir, "present", "file.txt")
        @test _get_file(source_url, target) == target
        @test read(target, String) == "floe data"
        @test readdir(dirname(target)) == ["file.txt"]
    end

    @testset "cached file is returned without downloading" begin
        target = joinpath(cache_dir, "cached", "file.txt")
        mkpath(dirname(target))
        write(target, "cached data")
        @test _get_file(missing_url, target) == target
        @test read(target, String) == "cached data"
    end
end

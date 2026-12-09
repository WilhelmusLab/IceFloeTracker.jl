import Images: dilate
import Images.ImageMorphology.StructuringElements: SEDiamondArray
import Images.ImageMorphology: strel_size

"""
    _dilate_by_row_runs(A, se)

Binary dilation of `A` by the centered structuring element `se`: the same values as
`dilate(A, se)`, as a `BitMatrix`. As with `dilate`, the center of `se` is always included.

When every row of `se` is a single contiguous run of `true` values, as for disks, octagons
and other convex elements, `se` is decomposed into these runs (the chords of [1]) and the
dilation is the union of the dilations by each run, computed from row-wise prefix counts
of `A`. The cost per pixel is then proportional to the number of rows of `se` rather than
to its number of elements. Otherwise, and for the cases listed in `_left_to_dilate`, falls
back to `dilate`.

# Arguments
- `A`: binary image. The result has 1-based indices; on the fallback to `dilate`, `A`
  must have 1-based indices too.
- `se`: structuring element whose axes are offsets from its center, e.g. from `centered`

# References
- [1] E. R. Urbach and M. H. F. Wilkinson, "Efficient 2-D grayscale morphological
  transformations with arbitrary flat structuring elements," IEEE Trans. Image Process.,
  vol. 17, no. 1, pp. 1–8, Jan. 2008, doi: 10.1109/TIP.2007.912582.
"""
function _dilate_by_row_runs(A::AbstractMatrix{Bool}, se::AbstractMatrix{Bool})::BitMatrix
    _left_to_dilate(A, se) && return dilate(A, se)
    runs = _row_runs(se)
    isnothing(runs) && return dilate(A, se)
    counts = _row_prefix_counts(A)
    out = zeros(Bool, size(A))
    for (dy, lo, hi) in runs
        _dilate_row_run!(out, counts, dy, lo, hi)
    end
    return out
end

"""
    _left_to_dilate(A, se)

Whether `dilate(A, se)` is used as it is, which is when:
- `se` has an even size
- `A` is no larger than half of `se` along some dimension
- `se` is a `strel_diamond` with unequal radii
- `se` extends beyond its array, as a `strel_box` with a radius larger than its size
"""
function _left_to_dilate(A::AbstractMatrix{Bool}, se::AbstractMatrix{Bool})
    # Deferring these cases to dilate keeps the result and the errors identical.
    is_even_sized = any(iseven, size(se)) # dilate throws
    is_too_small = any(size(A) .<= size(se) .÷ 2) # dilate can throw for some extents of se

    # dilate does not follow the mask of a diamond with unequal radii
    is_stretched_diamond = se isa SEDiamondArray && !allequal(size(se))
    is_oversized = any(strel_size(se) .> size(se)) # dilate uses the radius, not the array
    return any((is_even_sized, is_too_small, is_stretched_diamond, is_oversized))
end

"""
    _row_runs(se)

The rows of `se`, with its center counted as `true`, as `(dy, lo, hi)`: the row offset `dy`
and the column offsets `lo:hi` of its `true` values. Returns `nothing` if any row is not a
single contiguous run. Empty rows are omitted.
"""
function _row_runs(se::AbstractMatrix{Bool})
    is_set(dy, dx) = se[dy, dx] || (dy, dx) == (0, 0)
    columns(dy) = [dx for dx in axes(se, 2) if is_set(dy, dx)]
    rows = [(dy, columns(dy)) for dy in axes(se, 1)]
    nonempty = [(dy, cols) for (dy, cols) in rows if !isempty(cols)]
    is_run(cols) = length(cols) == last(cols) - first(cols) + 1
    all(is_run(cols) for (_, cols) in nonempty) || return nothing
    return [(dy, first(cols), last(cols)) for (dy, cols) in nonempty]
end

"""
    _row_prefix_counts(A)

Matrix `counts` of size `(M, N + 1)` such that `counts[i, j + 1]` is the number of `true`
values among the first `j` entries of the `i`-th row of `A`, for any indices of `A`.
"""
function _row_prefix_counts(A::AbstractMatrix{Bool})
    M, N = size(A)
    counts = zeros(_count_type(N), M, N + 1)
    for (j, aj) in enumerate(axes(A, 2)), (i, ai) in enumerate(axes(A, 1))
        counts[i, j + 1] = counts[i, j] + A[ai, aj]
    end
    return counts
end

"""
    _count_type(N)

The smallest of `UInt16` and `UInt32` that holds every count from 0 to `N`.
"""
function _count_type(N::Integer)
    return N <= typemax(UInt16) ? UInt16 : UInt32
end

"""
    _dilate_row_run!(out, counts, dy, lo, hi)

Set `out[i, j]` wherever the image row `i + dy` has a `true` value in columns
`j + lo : j + hi`, using the prefix `counts` from `_row_prefix_counts`. Rows and columns
outside the image are treated as `false`.
"""
function _dilate_row_run!(out, counts, dy, lo, hi)
    M, N = size(out)
    rows = max(1, 1 - dy):min(M, M - dy)
    shifted = rows .+ dy
    for j in 1:N
        first_column, last_column = max(j + lo, 1), min(j + hi, N)
        first_column > last_column && continue
        @views out[rows, j] .|=
            counts[shifted, last_column + 1] .> counts[shifted, first_column]
    end

    return out
end

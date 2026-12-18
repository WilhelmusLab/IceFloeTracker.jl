export AbstractLoader, GitHubLoader

abstract type AbstractLoader end

import Downloads: download
import Base.Filesystem: rename

@kwdef struct GitHubLoader <: AbstractLoader
    url::AbstractString
    ref::AbstractString
    cache_dir::AbstractString
end

function (p::GitHubLoader)(file::AbstractString)::AbstractString
    source = joinpath(p.url, "raw", p.ref, file)
    target = joinpath(p.cache_dir, p.ref, file)
    data = _get_file(source, target)
    return data
end

function _get_file(file_url::AbstractString, file_path::AbstractString)::AbstractString
    @debug "looking for file at $(file_path). File exists: $(isfile(file_path))"
    isfile(file_path) && return file_path
    mkpath(dirname(file_path))
    # Download under a temporary name in the same directory, then rename, so the cache
    # path only ever holds a complete file. rename replaces a file another process just
    # wrote, and refuses to replace a directory.
    partial_path = tempname(dirname(file_path))
    download(file_url, partial_path)
    rename(partial_path, file_path)
    return file_path
end

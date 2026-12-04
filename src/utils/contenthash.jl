using StableHashTraits

# By default StableHashTraits hashes neither the module nor the type parameters of a
# type, so that hashes are stable across package versions. The archive only lives for
# one session and must never mistake e.g. a degree-1 basis for a degree-2 one, so here
# the fully qualified type, including its parameters, is hashed.
StableHashTraits.@context ArchiveHashContext
StableHashTraits.transform_type(::Type{T}, ::ArchiveHashContext) where {T} = string(T)

"""
    ContentKey(key)

Key under which `key` is identified by its content rather than its object identity:
two `ContentKey`s are equal when the SHA-256 digests computed by
`StableHashTraits.stable_hash` of the wrapped objects are equal.

Returns `nothing` if `key` cannot be hashed by content.
"""
struct ContentKey
    digest::Vector{UInt8}
end

function ContentKey(key)
    ctx = ArchiveHashContext(HashVersion{4}())
    try
        return ContentKey(stable_hash(key, ctx))
    catch
        return nothing
    end
end

Base.hash(k::ContentKey, h::UInt) = hash(k.digest, hash(ContentKey, h))
Base.isequal(a::ContentKey, b::ContentKey) = a.digest == b.digest
Base.:(==)(a::ContentKey, b::ContentKey) = isequal(a, b)

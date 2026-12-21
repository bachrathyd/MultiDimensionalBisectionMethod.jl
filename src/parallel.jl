# Bookkeeping on several threads. The steps that only read the stored values (search for the missing points,
# fit, sign test on the faces) are cut into one block of n-cubes per thread; the results are joined in the order
# of the blocks, so that they do not depend on the number of threads. Writing to the tables stays on one thread.

# Below this number of n-cubes starting the tasks costs more than it saves (about 1 µs per n-cube and 10-50 µs per task).
const PARALLELCUBES = 1000

"Blocks of `1:n` that are worth a task each; one block if there are few n-cubes or one thread."
function blocks(n::Int)
    k = n < PARALLELCUBES ? 1 : min(Threads.nthreads(), n ÷ (PARALLELCUBES ÷ 4))
    return [(div((i - 1) * n, k)+1):div(i * n, k) for i in 1:k]
end

"`f(block)` for every block of `1:n`, in parallel; the results in the order of the blocks."
function overblocks(f::F, n::Int) where {F}
    bs = blocks(n)
    length(bs) == 1 && return [f(bs[1])]
    tasks = [Threads.@spawn f(b) for b in bs]
    try
        return map(fetch, tasks)
    catch e
        # the user's own error (e.g. in `errormetric`), not that of the task
        throw(e isa TaskFailedException ? first(Base.current_exceptions(e.task)).exception : e)
    end
end

"Union of sorted vectors without repeated entries, by merging pairs in parallel."
function mergesorted(parts::Vector{Vector{K}}) where {K}
    while length(parts) > 1
        tasks = [Threads.@spawn mergesorted($(parts[i]), $(parts[i+1])) for i in 1:2:length(parts)-1]
        next = Vector{K}[fetch(t) for t in tasks]
        isodd(length(parts)) && push!(next, parts[end])
        parts = next
    end
    return parts[1]
end
function mergesorted(a::Vector{K}, b::Vector{K}) where {K}
    out = Vector{K}(undef, length(a) + length(b))
    i, j, n = 1, 1, 0
    @inbounds while i <= length(a) || j <= length(b)
        n += 1
        if j > length(b) || (i <= length(a) && a[i] <= b[j])
            j <= length(b) && a[i] == b[j] && (j += 1)
            out[n] = a[i]
            i += 1
        else
            out[n] = b[j]
            j += 1
        end
    end
    return resize!(out, n)
end

"The corner points of the n-cubes for which `missing(key)` is true, sorted, each once."
function cornerswhere(missing::F, cubes::Vector{NCube{N}}) where {F,N}
    parts = overblocks(length(cubes)) do block
        miss = GridTable{PointKey{N},Nothing}()
        for i in block, b in 0:(1<<N)-1
            k = cornerkey(cubes[i], b)
            missing(k) && (miss[k] = nothing)
        end
        sort!(miss.keys)
    end
    return mergesorted(parts)
end

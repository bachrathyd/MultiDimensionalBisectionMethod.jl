# Bookkeeping on several threads. The steps that only read the stored values (search for the missing points,
# fit, sign test on the faces) are cut into one block of n-cubes per thread; the results are joined in the order
# of the blocks, so that they do not depend on the number of threads. New points are added to a table by `positions!`.

# Below this number of n-cubes starting the tasks costs more than it saves (0.1-0.5 µs per n-cube and 10-50 µs per task).
const PARALLELCUBES = 1000
# Number of blocks that every step is cut into, however small it is; 0: the number of threads, and no blocks for small steps.
# Only for the precompilation, which runs on one thread, and for tests.
const WORKERS = Ref(0)
workers() = WORKERS[] > 0 ? WORKERS[] : Threads.nthreads()

"Blocks of `1:n` that are worth a task each; one block if there are few n-cubes or one thread."
function blocks(n::Int)
    least = WORKERS[] > 0 ? 1 : PARALLELCUBES ÷ 4
    k = n < 4 * least ? 1 : min(workers(), n ÷ least)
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

"`body(i)` for `i in 1:n` on all threads, in one block of `1:n` if there is one thread or if `n < least`."
function threaded(body::F, n::Int, least::Int=2) where {F}
    if (n < least && WORKERS[] == 0) || workers() == 1
        foreach(body, 1:n)
    else
        Threads.@threads for i in 1:n
            body(i)
        end
    end
    return
end

# A step with less work than this (seconds) is done on one thread: starting the tasks costs 10-50 µs.
const PARALLELWORK = 5e-5

"""
    evaluateall(cost, j, f, store, point, n) -> failures

`store(i, f(point(i)...))` for `i in 1:n` on all threads. An error thrown by the user's function (e.g. `sin(Inf)`) does not stop
the solution: nothing is stored for this point, and `(i, exception)` is added to the returned list (`solve!` warns about it).
`cost[j]`: seconds per call in the last step, updated; a step with little work stays on one thread.
"""
function evaluateall(cost::Vector{Float64}, j::Int, @nospecialize(f), store::S, point::P, n::Int) where {S,P}
    failures = Tuple{Int,Any}[]
    n == 0 && return failures
    guard = ReentrantLock()
    k = n * cost[j] < PARALLELWORK ? 1 : min(n, workers())
    t0 = time_ns()
    g = Ref{Any}(f)                                      # the type of `f` does not enter the type of the closure
    threaded(q -> evaluateblock(g[], store, point, (div((q - 1) * n, k)+1):div(q * n, k), failures, guard), k)
    cost[j] = (time_ns() - t0) * 1e-9 * k / n
    return sort!(failures; by=first)
end
# One `try` for the whole block, entered again after an error. Only this part is compiled for the user's function.
function evaluateblock(f::F, store::S, point::P, block::UnitRange{Int}, failures, guard) where {F,S,P}
    next = first(block)
    while next <= last(block)
        next = evaluateuntilerror(f, store, point, next, last(block), failures, guard) + 1
    end
    return
end
function evaluateuntilerror(f::F, store::S, point::P, from::Int, to::Int, failures, guard) where {F,S,P}
    at = Ref(from)
    called = Ref(false)                                  # the error comes from `f`, not from storing its value
    try
        for i in from:to
            at[] = i
            called[] = true
            y = f(point(i)...)
            called[] = false
            store(i, y)
        end
    catch e
        (e isa InterruptException || !called[]) && rethrow()
        lock(() -> push!(failures, (at[], e)), guard)
        return at[]
    end
    return to
end

# ---- adding points to a table on several threads
@inline readslot(slots::Vector{Int32}, s::Int) = unsafe_load(pointer(slots), s, :monotonic)
"Write `new` into the slot if it holds `old`; returns whether it did."
@inline claimslot!(slots::Vector{Int32}, s::Int, old::Int32, new::Int32) =
    unsafe_replace!(pointer(slots, s), old, new, :monotonic).success

"""
    positions!(t, found, v) -> positions

Add the points of the lists `found` (none is in the table, none occurs twice in one list) with the value `v` and return their
positions, one list each. The points follow in the table as if they had been added one after the other.
"""
function positions!(t::GridTable{K}, found::Vector{Vector{K}}, v) where {K}
    n0, m = length(t), sum(length, found; init=0)
    if (m < PARALLELCUBES && WORKERS[] == 0) || workers() == 1
        return [Int32[position!(t, k, v) for k in points] for points in found]
    end
    n0 + m <= typemax(Int32) || error("too many points for the table (2^31)")
    first = n0 .+ cumsum([0; length.(found)])              # points before every list
    2 * (n0 + m) > length(t.slots) && reslotparallel!(t, nextpow(2, 2 * (n0 + m)))
    resize!(t.keys, n0 + m)
    resize!(t.vals, n0 + m)
    slots, tkeys, tvals = t.slots, t.keys, t.vals
    forlists(found) do b
        copyto!(tkeys, first[b] + 1, found[b])
        fill!(view(tvals, first[b]+1:first[b+1]), v)
    end
    slotof = [Vector{UInt32}(undef, length(points)) for points in found]      # from 0: up to 2^32 slots
    kept = zeros(Int, length(found))
    forlists(b -> claimslots!(slotof[b], slots, tkeys, found[b], first[b]), found)
    forlists(b -> kept[b] = count(j -> @inbounds(slots[slotof[b][j]+1] == first[b] + j), eachindex(slotof[b])), found)
    places = [Vector{Int32}(undef, length(points)) for points in found]
    if sum(kept) == m
        forlists(b -> places[b] .= first[b] .+ (1:length(places[b])), found)
        return places
    end
    # points of several lists leave gaps behind: the others move down
    from = n0 .+ cumsum([0; kept])
    again = [Int[] for _ in found]
    forlists(b -> keptplaces!(places[b], again[b], slots, slotof[b], first[b], from[b]), found)
    forlists(found) do b
        @inbounds for j in eachindex(places[b])
            places[b][j] == 0 || (slots[slotof[b][j]+1] = places[b][j])
        end
    end
    forlists(b -> foreach(j -> places[b][j] = slots[slotof[b][j]+1], again[b]), found)
    n = n0
    for b in eachindex(found)
        done = 0
        for j in Iterators.flatten((again[b], length(found[b]) + 1))
            copyto!(tkeys, n + 1, found[b], done + 1, j - done - 1)
            n += j - done - 1
            done = j
        end
    end
    resize!(tkeys, n)
    resize!(tvals, n)
    return places
end
forlists(f::F, lists) where {F} = (@sync for b in eachindex(lists); Threads.@spawn f(b); end; nothing)

# New positions of the points of one list that kept their slot; the others (0) go to `again`.
function keptplaces!(places, again, slots, slotof, n0::Int, n::Int)
    @inbounds for j in eachindex(places)
        if slots[slotof[j]+1] == n0 + j
            places[j] = (n += 1)
        else
            places[j] = 0
            push!(again, j)
        end
    end
    return
end
# A slot for every point of one list, `n0` points are before it. Of the same point in several lists the first one keeps the slot.
function claimslots!(slotof::Vector{UInt32}, slots::Vector{Int32}, tkeys::Vector{K}, points::Vector{K}, n0::Int) where {K}
    mask = length(slots) - 1
    GC.@preserve slots @inbounds for (j, k) in enumerate(points)
        i = (n0 + j) % Int32
        s = (gridhash(k) % Int) & mask
        while true
            q = readslot(slots, s + 1)
            if q == 0
                claimslot!(slots, s + 1, q, i) && break    # another thread was faster: look at the slot again
            elseif tkeys[q] == k
                (q < i || claimslot!(slots, s + 1, q, i)) && break
            else
                s = (s + 1) & mask
            end
        end
        slotof[j] = s % UInt32
    end
    return
end
"`reslot!` on several threads"
function reslotparallel!(t::GridTable, n::Int)
    slots, tkeys, mask = Vector{Int32}(undef, n), t.keys, n - 1
    overblocks(b -> fill!(view(slots, b), Int32(0)), n)
    overblocks(length(tkeys)) do block
        GC.@preserve slots @inbounds for i in block
            s = (gridhash(tkeys[i]) % Int) & mask
            while !(readslot(slots, s + 1) == 0 && claimslot!(slots, s + 1, Int32(0), i % Int32))
                readslot(slots, s + 1) == 0 || (s = (s + 1) & mask)
            end
        end
    end
    t.slots = slots
    return t
end

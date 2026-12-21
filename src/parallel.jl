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

"`body(i)` for `i in 1:n` on all threads, in one block of `1:n` if there is one thread or if `n < least`."
function threaded(body::F, n::Int, least::Int=2) where {F}
    if n < least || Threads.nthreads() == 1
        foreach(body, 1:n)
    else
        Threads.@threads for i in 1:n
            body(i)
        end
    end
    return
end

"""
    evaluateall(f, store, point, n) -> failures

`store(i, f(point(i)...))` for `i in 1:n` on all threads. An error thrown by the user's function (e.g. `sin(Inf)`) does not stop
the solution: nothing is stored for this point, and `(i, exception)` is added to the returned list (`solve!` warns about it).
"""
function evaluateall(f::F, store::S, point::P, n::Int) where {F,S,P}
    failures = Tuple{Int,Any}[]
    guard = ReentrantLock()
    k = min(n, Threads.nthreads())
    threaded(j -> evaluateblock(f, store, point, (div((j - 1) * n, k)+1):div(j * n, k), failures, guard), k)
    return sort!(failures; by=first)
end
# one `try` for the whole block, entered again after an error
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

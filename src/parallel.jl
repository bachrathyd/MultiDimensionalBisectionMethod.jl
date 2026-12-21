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

# MDBM against the dyadic grid of Min 2003 (Kuhn simplices, any number of equations): implemented here from Section 6 of the
# paper, because the code on the author's page has neither the dyadic grid nor several equations. Equal error of the curves.
# The other closest method, LEVEL of Breda, Maset and Vermiglio 2009, is in run_level.m and level_compare.jl.
# Run:  julia --project=. -t auto paper/benchmarks/related_methods.jl
import MultiDimensionalBisectionMethod as MDBM
using Printf
include("problems.jl")

segments(m) = (R = MDBM.reconstruct(m); [(R.points[a], R.points[b]) for (a, b) in R.simplices])
largesterror(S, d) = maximum(s -> maximum(t -> d(((1 - t) .* s[1] .+ t .* s[2])...), 0:0.25:1), S)

# -----------------------------------------------------------------------------------------------------------------
"Min's method in the box [lo, hi] with N = 2^k cells per axis; L: Lipschitz constant in the maximum norm, box scaled to [0,1]^n."
function dyadic(f, lo::NTuple{n}, hi::NTuple{n}, k, L) where {n}
    cache = Dict{NTuple{n,Int},Vector{Float64}}()
    N = 2^k
    x(i) = lo .+ (hi .- lo) .* (i ./ N)
    φ(i) = get!(() -> Float64[f(x(i)...)...], cache, i)
    corners = vec(collect(Iterators.product(ntuple(_ -> 0:1, n)...)))
    cells = [ntuple(_ -> 0, n)]
    for l in k:-1:0                                     # cells of the edge length 2^l that may contain the solution
        h = 2^l
        filter!(c -> all(v -> maximum(abs, φ(c .+ h .* v)) <= L * h / N, corners), cells)
        l > 0 && (cells = [c .+ (h ÷ 2) .* v for c in cells for v in corners])
    end
    neq = length(φ(ntuple(_ -> 0, n)))
    S = Tuple{NTuple{n,Float64},NTuple{n,Float64}}[]
    perms = permutations(n)
    for c in cells, p in perms                          # Kuhn simplices; the curve enters and leaves through faces
        V = accumulate((v, j) -> ntuple(i -> v[i] + (i == j), n), p; init=c)
        V = [c, V...]
        F = reduce(hcat, φ.(V))
        F[F .== 0] .= 1e-14
        Q = NTuple{n,Float64}[]
        for out in 1:n+1
            J = setdiff(1:n+1, out)
            A = [F[:, J]; ones(1, n)]
            λ = try A \ [zeros(neq); 1.0] catch; continue end
            all(>=(-1e-12), λ) && push!(Q, reduce((a, b) -> a .+ b, (λ[q] .* x(V[J[q]]) for q in 1:n)))
        end
        length(Q) >= 2 && push!(S, (Q[1], Q[2]))
    end
    return length(cache), S
end
permutations(n) = n == 1 ? [(1,)] : [ntuple(i -> i == k ? n : p[i < k ? i : i - 1], n) for p in permutations(n - 1) for k in 1:n]

"Largest 1-norm of a gradient in the scaled box on a fine grid: the smallest constant that is valid in Min's criterion."
function lipschitz(f, lo, hi; q=60)
    n, w, h, L = length(lo), hi .- lo, 1e-6, 0.0
    for u in Iterators.product(ntuple(_ -> range(h, 1 - h; length=q), n)...)
        g(s, j) = Float64[f((lo .+ w .* (u .+ s .* ntuple(==(j), n)))...)...]
        D = [(g(h, j) .- g(-h, j)) ./ 2h for j in 1:n]
        L = max(L, maximum(i -> sum(a -> abs(a[i]), D), eachindex(D[1])))
    end
    return L
end
helix(x, y, θ) = (x - cos(π * θ), y - sin(π * θ))
function dhelix(x, y, θ)
    J = [1.0 0.0 π*sin(π * θ); 0.0 1.0 -π*cos(π * θ)]
    return norm(J' * ((J * J') \ collect(helix(x, y, θ))))
end
equal(E, N, e) = (k = findfirst(i -> E[i+1] <= e <= E[i], 1:length(E)-1); k === nothing ? NaN : exp(log(N[k]) + (log(N[k+1]) - log(N[k])) * (log(e) - log(E[k])) / (log(E[k+1]) - log(E[k]))))

cases = (("helix (Min, Sec. 7.1)", helix, dhelix, ntuple(_ -> -1.0:0.5:1.0, 3)),
    ("ring", ring, dring, problem("ring").axes), ("circle", circle, (x, y) -> abs(circle(x, y)), problem("circle").axes),
    ("peak", bump, dbump, problem("peak").axes), ("D-curves", Dfun, dD, problem("dcurves").axes))
for (name, f, d, axes) in cases
    lo, hi = Float64.(first.(axes)), Float64.(last.(axes))
    L = lipschitz(f, lo, hi)
    run(mode, v) = map(v) do a
        m = mode === :uniform ? MDBM.solve!(MDBM.MDBMProblem(f, axes), a; verbosity=0, warnings=false, jumpcheck=0) :
            MDBM.solve!(MDBM.MDBMProblem(f, axes), 200; adaptive(a; directions=mode)...)
        (largesterror(segments(m), d), length(m.fcache))
    end
    A, U = run(:auto, 10.0 .^ (-0.5:-0.25:-6)), run(:uniform, 0:(length(lo) == 2 ? 11 : 8))
    mono(R) = (best = Inf; [r for r in R if (ok = r[1] < best; best = min(best, r[1]); ok)])
    A, U = mono(A), mono(U)
    for k in 5:8
        n, S = dyadic(f, lo, hi, k, L)
        e = largesterror(S, d)
        @printf("%s, L = %.3g, N = %d: dyadic grid %d evaluations, error %.2e; equal error: MDBM chosen axes %.0f (1/%.1f), uniform %.0f (1/%.1f)\n",
            name, L, 2^k, n, e, equal(first.(A), last.(A), e), n / equal(first.(A), last.(A), e), equal(first.(U), last.(U), e), n / equal(first.(U), last.(U), e))
    end
end

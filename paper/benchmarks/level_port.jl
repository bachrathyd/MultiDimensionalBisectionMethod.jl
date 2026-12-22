# The program LEVEL translated from MATLAB to Julia, to separate the effect of the language from that of the method.
# Same tests, same order, same evaluations as level.m (December 2008) with the default settings; the drawing commands are
# replaced by a list of segments, and the sparse matrix of the values of a square by a dense one that is reused.
# Notice of the original, which has to stay with every copy or modification:
#
#   All the software contained in this library is protected by copyright. Permission to use, copy, modify, and distribute
#   this software for any purpose without fee is hereby granted, provided that this entire notice is included in all copies
#   of any software which is or includes a copy or modification of this software and in all copies of the supporting
#   documentation for such software.
#   THIS SOFTWARE IS BEING PROVIDED "AS IS", WITHOUT ANY EXPRESS OR IMPLIED WARRANTY. IN NO EVENT, NEITHER THE AUTHORS, NOR
#   THE PUBLISHER, NOR ANY MEMBER OF THE EDITORIAL BOARD OF THE JOURNAL "NUMERICAL ALGORITHMS", NOR ITS EDITOR-IN-CHIEF, BE
#   LIABLE FOR ANY ERROR IN THE SOFTWARE, ANY MISUSE OF IT OR ANY DAMAGE ARISING OUT OF ITS USE. THE ENTIRE RISK OF USING
#   THE SOFTWARE LIES WITH THE PARTY DOING SO.
#   ANY USE OF THE SOFTWARE CONSTITUTES ACCEPTANCE OF THE TERMS OF THE ABOVE STATEMENT.
#   Authors: Dimitri Breda, Stefano Maset, Rossana Vermiglio. Reference: An adaptive algorithm for efficient computation
#   of level curves of surfaces, Numerical Algorithms 52 (2009), 605-628.
module LevelPort
const P2 = NTuple{2,Float64}
dist(a, b) = hypot(a[1] - b[1], a[2] - b[2])
edge(a, b) = sqrt(Float64((a[1] - b[1])^2 + (a[2] - b[2])^2))
lin(s, a, b) = (s * b[1] + (1 - s) * a[1], s * b[2] + (1 - s) * a[2])

function secant(f::F, p1, p2, f1, f2, St, Si, n) where {F}
    ta, tb, fa, fb = 0.0, 1.0, f1, f2                                    # t(i), t(i+1) and the values there
    p = p1; ta0, fa0 = ta, fa
    for i in 1:Si
        (fb * fa > 0 && i > 1) && ((ta, fa) = (ta0, fa0))                # regula falsi
        t = ta - fa * (tb - ta) / (fb - fa)
        p = lin(t, p1, p2)
        (abs(t - tb) < St || abs(t - tb) > 1) && break
        if i < Si
            ft = f(p[1], p[2]); n[] += 1
            ta0, fa0, ta, fa, tb, fb = ta, fa, tb, fb, t, ft
        end
    end
    return p
end

function curvature(f::F, seg, ps, pe1, pe2, pz1, pz2, fs, fe1, fe2, St, Si, Tc, n) where {F}
    w1, w2 = dist(ps, pz1) / dist(ps, pe1), dist(ps, pz2) / dist(ps, pe2)
    pem = ((w1 * pe1[1] + w2 * pe2[1]) / (w1 + w2), (w1 * pe1[2] + w2 * pe2[2]) / (w1 + w2))
    fem = f(pem[1], pem[2]); n[] += 1
    if sign(fem) == sign(fe1)
        pzm = secant(f, ps, pem, fs, fem, St, Si, n)
        c1, c2, b = dist(pzm, pz1), dist(pzm, pz2), dist(pz1, pz2)
        p = (b + c1 + c2) / 2
        q = p * (p - b) * (p - c1) * (p - c2)
        if 2 * sqrt(max(q, 0.0)) / b > Tc
            curvature(f, seg, ps, pe1, pem, pz1, pzm, fs, fe1, fem, St, Si, Tc, n)
            curvature(f, seg, ps, pe2, pem, pz2, pzm, fs, fe2, fem, St, Si, Tc, n)
        else
            push!(seg, (pz1, pzm), (pzm, pz2))
        end
    else
        pzm1 = secant(f, pe1, pem, fe1, fem, St, Si, n)
        pzm2 = secant(f, pe2, pem, fe2, fem, St, Si, n)
        curvature(f, seg, pe1, ps, pzm1, pz1, pzm1, fe1, fs, fem, St, Si, Tc, n)
        curvature(f, seg, pe2, ps, pzm2, pz2, pzm2, fe2, fs, fem, St, Si, Tc, n)
    end
    return nothing
end

function square!(f::F, seg, S, touched, T, tol, lt, Ts, Tt, d, lg, ls, xmin, ymax, St, Si, Tc, n) where {F}
    s11, s1d, sdd, sd1 = S[1, 1], S[1, d], S[d, d], S[d, 1]
    sign(s11) == sign(s1d) == sign(sdd) == sign(sd1) &&
        min(abs(s11 + s1d), abs(s1d + sdd), abs(sdd + sd1), abs(sd1 + s11)) > ls * Ts && return
    X(j) = xmin + (j - 1) * lg
    Y(i) = ymax - (i - 1) * lg
    c = (d + 1) ÷ 2
    S[c, c] = f(X(c), Y(c)); n[] += 1; push!(touched, (c, c))
    empty!(T)
    push!(T, ((1, 1), (1, d), (c, c)), ((1, d), (d, d), (c, c)), ((d, d), (d, 1), (c, c)), ((d, 1), (1, 1), (c, c)))
    while !isempty(T)
        TT = T[end]
        lT = (edge(TT[1], TT[2]) * lg, edge(TT[2], TT[3]) * lg, edge(TT[3], TT[1]) * lg)
        minl, (_, iM) = minimum(lT), findmax(lT)
        a, b, e = S[TT[1]...], S[TT[2]...], S[TT[3]...]
        same = sign(a) == sign(b) == sign(e)
        if same && min(abs(a + b) / lT[1], abs(b + e) / lT[2], abs(e + a) / lT[3]) > Tt
            pop!(T)
        elseif minl > lt
            jM = mod(iM, 3) + 1
            new = ((TT[jM][1] + TT[iM][1]) ÷ 2, (TT[jM][2] + TT[iM][2]) ÷ 2)
            if S[new...] == 0
                S[new...] = f(X(new[2]), Y(new[1])); n[] += 1; push!(touched, new)
            end
            T[end] = Base.setindex(TT, new, iM)
            push!(T, Base.setindex(TT, new, jM))
        else
            pop!(T)
            same && continue
            v, p = (a, b, e), map(t -> (X(t[2]), Y(t[1])), TT)
            one = count(>(0), v) == 1 ? findfirst(>(0), v) : findfirst(<(0), v)      # the vertex alone on its side
            i, j = one == 1 ? (2, 3) : one == 2 ? (1, 3) : (1, 2)
            z1 = secant(f, p[one], p[i], v[one], v[i], St, Si, n)
            z2 = secant(f, p[one], p[j], v[one], v[j], St, Si, n)
            curvature(f, seg, p[one], p[i], p[j], z1, z2, v[one], v[i], v[j], St, Si, Tc, n)
        end
    end
end

"Level curve `f = 0` in the box `r = (xmin, xmax, ymin, ymax)`: segments and number of evaluations."
function level(f::F, r, tol; St=0.01, Si=10, Tc=tol / 10, Ts=0.2, Tt=0.2, p=10) where {F}
    Xm, XM, Ym, YM = Float64.(r)
    ls = max(min(XM - Xm, YM - Ym) / p, tol)
    lt = min(tol / St, ls / sqrt(2))
    nx, ny = ceil(Int, (XM - Xm) / ls), ceil(Int, (YM - Ym) / ls)
    m = (ceil(Int, 2 * log2(ls / lt)) + 1) ÷ 2
    d = 2^m + 1
    lg = ls / (d - 1)
    x, y = [Xm + i * ls for i in 0:nx], [(Ym + ny * ls) - i * ls for i in 0:ny]
    n = Ref(0)
    g(i, j) = (n[] += 1; f(x[i], y[j]))
    seg, T, touched = Tuple{P2,P2}[], NTuple{3,NTuple{2,Int}}[], NTuple{2,Int}[]
    S, top = zeros(d, d), zeros(d, nx)
    top[1, 1] = g(1, 1)
    top[d, nx] = g(nx + 1, 1)
    for i in 1:nx-1
        top[d, i] = top[1, i+1] = g(i + 1, 1)
    end
    left = zeros(d)
    for j in 1:ny, i in 1:nx
        i == 1 && (left[d] = g(1, j + 1))
        left[1] = top[1, i]
        S[:, 1] .= left
        S[1, :] .= @view top[:, i]
        S[d, d] = g(i + 1, j + 1)
        square!(f, seg, S, touched, T, tol, lt, Ts, Tt, d, lg, ls, x[i], y[j], St, Si, Tc, n)
        left .= @view S[:, d]
        top[:, i] .= @view S[d, :]
        i == nx && fill!(left, 0.0)
        S[:, 1] .= 0; S[1, :] .= 0; S[:, d] .= 0; S[d, :] .= 0
        for t in touched; S[t...] = 0; end
        empty!(touched)
    end
    return seg, n[]
end
end

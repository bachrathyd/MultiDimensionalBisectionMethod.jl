# Non-smooth and fractal sets

The default settings assume a function that is smooth on the scale of the n-cubes: a
hyperplane is fitted to the corner values. For a function with kinks, jumps, noise or a
fractal zero set that model is wrong, and the simpler rule is the robust one.

```@setup ns
import MultiDimensionalBisectionMethod as MDBM
using CairoMakie
CairoMakie.activate!(type = "png")
```

## Order 0: sign changes only

`interpolationorder = 0` keeps every n-cube in which each equation takes both signs among the
corners, and uses the centre of the n-cube as its point. Nothing is fitted.

```@example ns
function mandelbrot(x, y)
    c = complex(x, y); z = zero(c)
    for _ in 1:200
        z = z * z + c
        abs2(z) > 16 && break
    end
    return abs(z) - 2
end

p = MDBM.MDBMProblem(mandelbrot, (:re => -2:0.5:1, :im => -1.5:0.5:1.5))
MDBM.solve!(p, 7; interpolationorder = 0, verbosity = 0)

fig, ax, _ = MDBM.mdbmplot(p; connection = false, markersize = 1.5, color = :black,
                           axis = (aspect = DataAspect(),))
fig
```

| | Order 0 | Order 1 (default) |
|---|---|---|
| keeps an n-cube if | every equation changes sign on its corners | the fitted solution passes within the acceptance region |
| point | centre of the n-cube (error up to half an n-cube) | on the fitted solution (second-order error) |
| needs | nothing | a function that is close to linear inside an n-cube |
| fails for | two crossings of one edge | a saddle whose corner values cancel in the fit |

## Know the cost before it happens

For a smooth curve the number of n-cubes doubles per step. For a fractal boundary it grows
faster, by `2^D` with the box-counting dimension `D`, and the next step can be far more
expensive than the last. [`predictstep`](@ref) estimates it from the last two steps:

```@example ns
MDBM.predictstep(p)
```

`dimension` is the running estimate of `D` (1 for a smooth curve, 2 when the n-cubes fill an
area). Use a budget so that a run cannot escape:

```@example ns
limited = MDBM.MDBMProblem(mandelbrot, (:re => -2:0.5:1, :im => -1.5:0.5:1.5))
MDBM.solve!(limited, 30; interpolationorder = 0, evaluationlimit = 30_000)
```

## Kinks

A function with a kink on the solution — a maximum of several quantities, such as a spectral
radius or the largest real part of the eigenvalues — is smooth except where two branches
exchange. Order 1 works there, with a first-order error at the kink itself, and an adaptive
run keeps refining at the kink down to the tolerance. This is usually what one wants: the
corners of a stability chart are resolved. Expect the n-cubes at the kinks to be the smallest
ones.

## Noise

With noise of amplitude `δ` in the function values the zero set is known only to a width of
about `δ / ‖∇f‖`. Refining below that width does not improve the result: the n-cubes start
to fill the uncertain band, their number grows by nearly `2^N` per step instead of `2^(N-m)`,
and an adaptive run does not reach its tolerance.

- Stop at a cube size above `δ / ‖∇f‖` (a number of steps, or `abstol` well above that width).
- Use `evaluationlimit` as a safeguard.
- Watch `predictstep(p).dimension`: when it rises above the dimension of the solution set,
  the noise level has been reached.

## Jumps and poles

A jump across zero and a pole both change the sign, and are returned like a root. Where this
can happen, filter the result by the magnitude of the function at the returned points:

```@example ns
q = MDBM.solve!(MDBM.MDBMProblem((x, y) -> tan(x) - y, (:x => 0:0.5:6, :y => -3:0.5:3)), 5; verbosity = 0)
x, y = MDBM.getinterpolatedsolution(q)
isroot = abs.(tan.(x) .- y) .< 0.5
(points = length(x), roots = count(isroot), poles = count(.!isroot))
```

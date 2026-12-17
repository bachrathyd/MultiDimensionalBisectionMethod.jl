# Choosing the settings

The defaults are the robust choice: order-1 interpolation with a generous acceptance region, every child of a refined n-cube evaluated, neighbour check at the end. (With as many equations as parameters, isolated points: order 0 and a neighbour check after every step, see [Curves, surfaces and points](tutorials/curves_surfaces.md).) The alternatives trade robustness for evaluations or accuracy.

| Situation | Setting | What it changes (measured) |
|---|---|---|
| `f` is not smooth (iteration count, noise, jumps), or the initial grid is coarse compared with the features | `interpolationorder = 0` | keeps every n-cube with a sign change; point error is first order in the cube size |
| the points themselves must be accurate (not only the lines between them) | `interpolationorder = 2` | third-order points for 27–57 % more evaluations (the halo of each n-cube is evaluated) |
| thin, long or fractal parts; parts may be missed at coarse levels | `neighbourcheck = :every` | lost parts are recovered at every level; needed for box-counting (1.27 instead of 1.17 on a Julia set) |
| very long thin parts and many threads | `neighbourcheck = :every` | the continuation fronts stay short and are evaluated in parallel |
| accuracy varies along the solution | `abstol`, `refinementratio = 0.5`, `selection = :count` | small n-cubes only where needed: about 2–3 times fewer evaluations when the curvature varies strongly; no gain, or a loss, when it is the same everywhere (circle, sphere) |
| every evaluation is expensive and the solution is smooth | `predictive = true` | only the children predicted to contain the solution are evaluated: −20…30 % (one equation), −40…70 % (several equations); relies on the neighbour check to repair wrong predictions, so it is not the default; use it up to four parameters (from five on it loses n-cubes) |
| the function has jumps or poles (`tan`, `angle`, `1/g`) and they cannot be removed from it | default (the jump test, `jumpcheck = 4`), then `dropcubes!(p, jumpcubes(p))` when `solve!` warns | the false branches stop being refined: 40–98 % fewer evaluations; `interpolationorder = 0` keeps and refines them; see *Non-smooth and fractal sets* |
| several constraints of different cost | `constraint = (cheap, expensive)` | the expensive one is skipped where the cheap one rules an n-cube out; pays with a fine initial grid (−25…38 %) |
| small closed curves may be missed | finer initial grid, or `neighbourmode = :all` | the method only finds what the initial grid or a neighbour of a found n-cube brackets |
| a region instead of a curve | `f = nothing` with adaptive refinement | the interior stays coarse, only the boundary is refined |
| a smooth picture, or more accurate points, from a coarse result | `MDBM.smooth(reconstruct(p), p)` | the points are corrected with the second differences of the stored values (third order instead of second, no evaluation) and joined by cubic Bézier pieces |
| parameters of different units or scales, with a tolerance | `abstol = (tol₁, tol₂, …)` | one tolerance per parameter, each in its own unit; the mesh no longer depends on the choice of units |
| single precision, extended precision | `Float32` / `BigFloat` ticks and function | parameters, stored values and points keep the type; other types are compiled at first use (a few seconds) |
| long runs | `verbosity = 1`, `timelimit`, `evaluationlimit` | a step predicted to take more than 5 s is announced; the run stops before a step that exceeds the budget. There is no time limit by default |
| the tolerance may be unreachable (noise, fractal set) | nothing: `memorylimit` is half of the memory of the computer, and a step that needs more than the free memory is not started (not on macOS) | the run stops with a warning before a step that would exceed it; the result up to there is complete, and another `solve!` continues |

Number of parameters, equations and constraints: all functions work for any of them; the tests cover points, curves, surfaces and volumes in 1 to 6 parameters with up to 5 equations. The cost per n-cube grows as 3ⁿ (new points of a refined n-cube), which is what limits the number of parameters in practice.


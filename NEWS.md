# MultiDimensionalBisectionMethod.jl v1.0.0

First release under the new name. It is a rewrite of MDBM.jl v0.2 (same method, same main
function names, new data structures); see "Coming from MDBM.jl v0.2" in the documentation
for the changes to make in existing scripts.

## New

- **Adaptive refinement to a tolerance** (`abstol`, `refinementratio`, `selection`): an error
  indicator from the comparison of the parent's and the child's fitted model, level grading,
  and a tolerance per parameter (`abstol = (tol₁, tol₂, …)`) for parameters of different units;
  a general error metric (`errormetric`: a weight matrix or a function `(Δx, x) -> distance`).
- **Several contour levels** on the same stored values (`solvelevels`).
- **Reconstruction** (`reconstruct`): segments, triangles, tetrahedra … built inside the
  n-cubes from the stored values, without gaps between n-cubes of different size, cut at the
  constraint boundaries, coincident points merged; `smooth` for third-order points and a curved form, `polylines` for
  the ordered branches of a curve, `boundaryfacets` for the free ends.
- **Constraints** as the closest feasible point of every n-cube; several constraint functions
  evaluated in the order of their cost; regions without an equation (`f = nothing`).
- **Side data** stored at the feasible points (`sidedata`, `getsidedata`,
  `interpolatesidedata`), optionally driving the refinement (`sidedatatol`).
- **Interpolation of order 0 and 2** next to the default order 1.
- **Budgets and prediction**: `timelimit`, `evaluationlimit`, `predictstep`.
- **Batched evaluation** (`vectorized`), periodic axes, extension of the range (`axesextend!`),
  predictive splitting (`predictive`).
- **Number types**: the parameters keep the type of the ticks (`Float32`, `BigFloat`, vectors,
  user types with `+`, `-` and a scalar product); the values are stored in the floating-point
  type the function returns (`valuetype`).
- Plotting with Makie (`mdbmplot`, package extension) and Plots.jl (recipes).
- `solve!` is `CommonSolve.solve!`.

## Changed

- The package is `MultiDimensionalBisectionMethod`; load it as
  `import MultiDimensionalBisectionMethod as MDBM`.
- `MDBM_Problem` is `MDBMProblem` (the old name is deprecated), `Axis` is `GridAxis`.
- An n-cube holds only its integer position; results are read with the `get…` functions.
- `checkneighbourNum` is replaced by `neighbourcheck = :end | :every | :never`.
- `interpsubcubesolution!` and `extract_paths` are replaced by `reconstruct` and `polylines`.
- Julia 1.10 or newer is required.

# MDBM.jl v0.2.2 Release Notes

This release introduces a major new feature: **error-based adaptive refinement**. This allows for more efficient and accurate discovery of solution manifolds by intelligently focusing computational effort on areas where the solution is changing most rapidly.

## ✨ New Features

### Error-Based Adaptive Refinement

The `solve!` function now supports error-based adaptive refinement, controlled by two new keyword arguments:

-   `refinementratio`: This parameter (between 0.0 and 1.0) controls the ratio of n-cubes to be refined based on their error. For example, a `refinementratio` of `0.3` will refine the 30% of n-cubes with the highest error.
-   `abstol`: This sets an absolute error tolerance for refinement. Only n-cubes with an error greater than this value will be refined.

These two parameters can be used together to achieve fine-grained control over the refinement process, leading to significant performance improvements and more accurate results, especially for complex problems.

#### Example

Here's how you can use the new error-based refinement feature:

```julia
using MDBM

# Define your problem...
# mymdbm = MDBM_Problem(...)

# Solve with error-based refinement:
# This will refine the 40% of n-cubes with the highest error in each iteration,
# but only if their error is above 1.0e-3.
solve!(mymdbm, 15, abstol=1.0e-3, refinementratio=0.4)
```

This adaptive approach avoids unnecessary refinement in smooth regions of the parameter space, concentrating the computational effort where it is most needed.

### High-Order Interpolation for Detailed Path Extraction

A new function `interpsubcubesolution!` has been introduced. It performs high-order interpolation within the solution n-cubes. This populates a tree structure (`posinterp`) in each n-cube, which can then be used with the `extract_paths` function to extract detailed geometric paths (e.g., curves in 3D problems).

### Dynamic Axis Extension

The `axesextend!` function has been improved to allow for more flexible extension of the parameter space. You can now provide a vector of new coordinates, and the function will automatically prepend or append them while maintaining the monotonicity of the axis.

## 🚀 Performance

The introduction of error-based adaptive refinement can lead to significant speedups, as fewer n-cubes are refined in each step, without sacrificing the accuracy of the solution.

We hope you enjoy these new features and improvements! As always, please feel free to open an issue on GitHub if you have any questions or feedback.

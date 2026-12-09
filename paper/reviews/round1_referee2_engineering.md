# Round 1, referee 2 (engineering and software) - internal agent review of commit 00a9d3c

# Referee report

**Manuscript:** "Adaptive multi-dimensional bisection method for implicitly defined manifolds of black-box functions" (D. Bachrathy), submitted to *Advances in Engineering Software*
**Material reviewed:** `main.pdf` (52 pages, all figures and tables), LaTeX sources and `references.bib`, and the Julia package at commit `00a9d3c` (branch `v1`).
Locations are given as section / equation / figure / PDF page and line number, or file and function for the software.

---

## 1. Summary of the submission

The paper describes the multi-dimensional bisection method (MDBM), which computes the solution set of m equations in n ≥ m parameters inside a box, using only function values at the corners of recursively halved n-cubes. It gives formulas that the 2012 paper [2] left in words: the least-squares linear fit on the corners, the solution point closest to the cube centre, an acceptance region, the neighbour check and a "closest feasible point" rule for inequality constraints. The part declared new is an adaptive refinement with n-cubes of mixed size, driven by a parent–child comparison of the linear models with two safeguards (inherited error, 2:1 grading). A reconstruction inside the n-cubes turns the result into segments, triangles or higher simplices, with optional point correction from stored second differences and cubic Bézier patches. Regions without an equation and "side data" stored on the feasible points are also treated. The implementation is a new Julia package; cost is compared with evaluation on a full grid, and thread scaling is reported. The engineering example is the stability chart of a delayed oscillator, computed once from a semi-discretized stability constraint and once as D-curves from two equations in three parameters.

The paper is clearly written and figure-led, the limitations are stated honestly, and the listings run. Most numbers I tried to reproduce came out exactly.

## 2. Recommendation: major revision

The three most important reasons:

1. **The accuracy claims for the adaptive refinement are not established beyond benign one-equation tests.** On the paper's own two-equation example (Appendix B) the error exceeds the tolerance by up to 2.6–6.7 times, and the tolerance depends on the physical units chosen for the axes (M5, M6). Cost is compared only with a full grid, with no hardware, version or scatter information (M3, M4).
2. **The engineering example does not carry the motivation, and its main conclusion is drawn incorrectly.** The first-order error attributed to "the zeroth-order semi-discretization" belongs to the particular variant coded in the example script. The mid-step variant is second order and 20–175 times more accurate at the same matrix size (M7–M9).
3. **The work is not reproducible from the manuscript, and the software is not in a citable state.** Many test problems are undefined; the repository URL in the paper differs from the one in the README; the package is unregistered at version `1.0.0-DEV` with no tag, DOI or working CI; one table row is stale; and I found several robustness defects when using the package (M10–M14).

---

## 3. Major comments

**M1. What is new relative to earlier publications and released software is not delimited** (Introduction ll. 21–32 and 62–67; Section 9 ll. 629–631 and 667).
The paper says [2] has no interpolation formula, constraints, connection or adaptivity, and that the method "has been developed further in MATLAB and Julia implementations". But `RELEASE_NOTES.md` in the repository states that MDBM.jl v0.2.2 already shipped "error-based adaptive refinement" with the same keywords `abstol` and `refinementratio`, plus `interpsubcubesolution!` / `extract_paths` for connection. Constraints and the order-1 fit also existed in the released codes. Roughly 60 % of the manuscript (Sections 2–5, parts of 7 and 9) documents the existing method.
*Requested:* a table "component | in [2] | in MATLAB / MDBM.jl v0.2.x | new here", and a statement of which error indicator v0.2.2 used and how the present one differs. Cite the earlier software with version and DOI, since l. 667 benchmarks against it. Consider whether the title ("Adaptive …") matches a paper that is largely a first complete description.

**M2. Related work is too thin, and the uniqueness claim is unsupported** (ll. 33–50; Conclusions ll. 752–755).
Fourteen references for a 52-page methods paper. The reconstruction (points on edges, faces and cube, simplices from nested faces, mixed sizes) is close to dual contouring and adaptive octree isosurfacing, and to isosurfacing in n dimensions. The neighbour check is the cube-continuation of classical implicit-surface polygonizers. The PL method [7] applied to all cells of a triangulation also finds all components. None of this is discussed. Missing for an engineering readership are the continuation packages actually in use (AUTO, MatCont, DDE-BIFTOOL, COCO, BifurcationKit), cell mapping, homotopy continuation, and the adaptive implicit plotters of MATLAB and Mathematica.
The supplied `references.bib` contains 27 entries of which only 14 are cited. The 13 uncited ones (Ju2002, Bhaniramka2004, Doedel1991, Dhooge2003, Engelborghs2002, Dankowicz2013, Veltz2020, Hsu1987, Sommese2005, Breiding2018, Chabert2009, Moore2009, Dellnitz2001) are exactly those a reader misses. The "tabulated comparison of the related methods" is relegated to a document "in the repository" (ll. 70–72).
*Requested:* bring the comparison into the paper, and either substantiate or delete "no other tool … exists" (ll. 47–50, 752–755).

**M3. Performance evidence is against a full grid only** (Section 9 ll. 655–680; Tables C.1, C.2).
A full grid at the finest h of an adaptive mesh (1025² and 4097² points for the peak curve) is not what a practitioner would run. The realistic baselines are:
- a coarse grid with contour extraction, followed by local 1-D bisection or secant refinement along the contour;
- an adaptive implicit plotter;
- a predictor–corrector continuation started from one point per branch, for the curve cases;
- an interval method on a function where it applies.

*Requested:* at least one comparison with each class, in function evaluations and wall time at equal measured accuracy, on a problem where the function is genuinely expensive. Without this the statement "0.07–6 % of the evaluations" (l. 745) only says that a curve is thinner than a plane.

**M4. Hardware, software versions and statistics are missing** (ll. 655–680, 692–703, 577; Tables C.1, C.2).
- No CPU model, memory, OS, Julia version, package commit or BLAS thread setting is given, only "a processor with six cores". The fractal run uses "8 threads" (l. 695) on what is elsewhere a 6-core / 12-thread machine.
- Timings are "best of repeated runs". In `paper/benchmarks/bruteforce.jl` this is the minimum of 3–5 `time_ns` measurements of millisecond-scale runs. No scatter is reported, and the break-even costs (0.7–78 ns) are derived from these minima.
- The reconstruction time of the sphere after five steps is 0.18 s on l. 577 and "less than 0.1 s" on l. 669. I measured 0.14 s on a loaded machine.

*Requested:* a short "computational setup" paragraph, median and spread, the commit hash, and the formula used for the break-even column.

**M5. The claim that the tolerance is met within a factor of 1.3, and that "nothing is lost by switching it on", does not hold in general** (Section 6.1 Eq. (10); Section 6.3 ll. 413–425; Table 2; Conclusions ll. 736–739).
(a) All four test problems of Table 2 are either signed-distance-type functions (the circle, sphere and needle are written with a square root) or an explicit graph y − g(x) that is linear in y. These are the most favourable cases for a linear fit, and none has m ≥ 2.
(b) Eq. (10) sums per-equation distances Δ_i / (4‖∇f_i‖). For m ≥ 2 this is a distance to the solution set only if the gradients are orthogonal.
(c) Verified on the paper's own Appendix B listing, where all finite indicators are ≤ the tolerance. The distance is the first-order estimate ‖J⁺f‖ with the exact Jacobian:

| `abstol` | n-cubes | max distance, n-cube points | max distance, reconstruction points | n-cube points above tolerance |
|---|---|---|---|---|
| 1e-2 | 311 | 3.75e-2 (3.75×) | 2.19e-2 (2.2×) | not counted |
| 1e-3 | 1 130 | 2.56e-3 (2.6×) | 1.32e-3 (1.3×) | 144 |
| 1e-4 | 3 940 | 6.67e-4 (6.7×) | 3.42e-4 (3.4×) | 434 (184 above twice the tolerance) |

The worst n-cubes have an angle of 16–23° (or about 160°) between the two fitted gradients, consistent with (b).
(d) Table 2, sphere, η_abs = 1e-3: the adaptive run needs 70 623 evaluations for an error of 9.8e-4, while four uniform steps give 1.0e-3 with 16 581. The tabulated "ratio 1.0" compares with r = 5 and hides a 4.3-fold cost for a 2 % gain.
(e) Fig. 11c reaches 1.3e-4 with grading alone in 2 883 evaluations. The default (both safeguards, Fig. 10c) needs 3 390 for the same error. The inherited error thus costs 18 % with no demonstrated benefit.
*Requested:* an indicator that accounts for the gradient angle (the analogue of G(GᵀG)⁻¹ in Eq. (5)); m = 2 problems and non-distance functions in Table 2; and a statement that η is an indicator, not a bound.

**M6. The tolerance is a Euclidean distance in mixed physical units, so the result depends on the units of the axes** (ll. 317–320, Eq. (10), l. 366; contrast ll. 160–161, which stress unit independence of the point).
In Appendix B, `abstol = 1e-3` mixes 1/s² and rad/s. I verified the effect on a regenerative turning chart of my own (spindle speed N, depth of cut a in mm, chatter frequency in Hz) with `abstol = 0.1`:

| Unit of N | n-cubes | levels | evaluations |
|---|---|---|---|
| rpm | 632 | 1–5 | 4 528 |
| 1000 rpm | 121 | 1–2 | 1 333 |

Engineering parameters routinely differ by many orders of magnitude (rpm against mm).
*Requested:* a tolerance scaled per axis (for example in units of the initial cell or of the range) or explicit scale factors, described in the paper and the documentation. The keyword name `abstol` also suggests a residual tolerance to users of the Julia ecosystem.

**M7. The engineering example does not match the motivation** (Introduction ll. 4–15; Section 8.2 ll. 596–624; Appendix B).
The introduction motivates the method with time-periodic delay systems, milling stability lobes and functions costing "milliseconds to seconds". The only application is an autonomous delayed oscillator whose stability boundaries are known in closed form.
- The "expensive" constraint is a 26×26 eigenvalue problem. I measured about 0.14 ms per call; the whole chart costs 0.2 s.
- The side data "often produced by the same expensive computation" (l. 597) is the closed-form 1/|D(iΩ)| in `examples/sidedata_delayed_oscillator.jl`. The text does not say so.
- "Monodromy matrix" is used for an autonomous system, and the reader is not told that the forcing has no influence on stability.

*Requested:* one genuinely time-periodic example (delayed Mathieu equation or a milling model) with physical parameters and units in a table, the chatter frequency as side data, and wall time against the conventional grid at equal accuracy.

**M8. The conclusion about the semi-discretization error is incorrectly drawn** (Appendix B ll. 852–861; Section 8.2 ll. 614–615).
The paper states that "the error of the zeroth-order semi-discretization is halved when the number of steps is doubled", and concludes that the model, not the method, limits the accuracy of a chart.
The script (`spectral_radius`) uses Δt = τ/r with the delayed term frozen at x(t_{i−r}). That is the delayed state at the beginning of each step, with a mean delay error of Δt/2. With the delayed state sampled at mid-step (same matrix, Δt = τ/(r+½)), the scheme is second order. This mid-step form is, to my recollection, the zeroth-order semi-discretization as formulated in [1].
I checked the boundary in δ at b = 0.5 against the exact D-curve points (δ = 1.92767 at ω = 1.5502; δ = 1.42941 at ω = 0.9690):

| Steps per delay r | 24 | 48 | 96 | 192 |
|---|---|---|---|---|
| As coded, right boundary | −9.7e-2 | −5.0e-2 | −2.6e-2 | −1.3e-2 |
| Mid-step, right boundary | +4.6e-3 | +1.2e-3 | +3.0e-4 | +7.4e-5 |
| As coded, left boundary | −3.8e-2 | −1.9e-2 | −9.4e-3 | −4.7e-3 |
| Mid-step, left boundary | −1.5e-3 | −3.7e-4 | −9.4e-5 | −2.4e-5 |

So the reported 0.112 / 0.070 / 0.029 / 0.015 is a property of this variant. With the mid-step variant the model error at 24 steps is already of the order of the bisection tolerance (2e-3), and the general conclusion of ll. 859–861 does not follow from this example.
In addition, the distance is taken to the *nearest* D-curve, including D-curves that are not stability boundaries, which can only underestimate. The location of the maximum is not reported, and the distances carry no unit.

**M9. Physical quantities and units of Eq. (16) are inconsistent, and the parameter choices are unexplained** (l. 604; Figs. 15 and B.1; the example script).
- With δ and b in 1/s² (figure axes), 2ζ has the unit 1/s, so ζ = 0.05 is not a damping ratio. The script nevertheless comments "damping ratio [-]" and "gain limit [-]".
- The delay 2π has no unit, the forcing amplitude has none, and the colour bar reads "log10 amplitude [-]".
- The frequency ticks `0.0625:0.125:2.5625` are not explained. The upper limit is needed because ω² ≤ δ + |b| ≤ 6.5; the offset avoids grid nodes at ω = 0.
- The text (ll. 846–847) implies the line δ = b must be added by hand. With the natural choice `0:0.125:2.5` the package also returns the ω = 0 line (65 reconstruction points with ω = 0), so the stated reason is incomplete.

*Requested:* either non-dimensionalize consistently or give all units, and explain the ω range.

**M10. The reconstruction is not robust when the solution passes through grid nodes or edges, and Table 3 does not detect this** (Section 7.1 ll. 470–473; Section 7.5 ll. 565–572; Table 3; Appendix B ll. 843–846).
The Appendix B result (1 221 points, 1 218 segments) is described as "six separate curves". Six simple open curves require V − E = 6; the result has V − E = 3.
- It contains three spurious loops and six vertices of degree 3, in pairs one cell apart, near (δ, b, ω) = (0.5625, 0.075, 0.75), (1.5625, −0.125, 1.25) and (3.0625, 0.175, 1.75).
- There are zero-length segments of about 3e-11.
- These are the places where cos 2πω = 0, so the first equation is ±1e-17 round-off, not an exact zero, at grid nodes. The "tiny positive value" convention covers exact zeros only.
- The same occurs with 3 and 4 uniform steps, and with 12 such vertices at tolerance 1e-4.

The "open ends" column of Table 3 cannot see loops or branchings.
Separately, the Table 3 row "curve sphere ∩ plane: 540 n-cubes, 638 points, 660 simplices, 0 open ends" is impossible for a simple closed curve, which needs V = E. The committed code gives 540 n-cubes, 572 points and 572 segments, so the row appears to be stale.
*Requested:* treat near-zero values relative to the magnitude of the function, report V − E + (number of components) or the number of vertices with degree ≠ 2 in Table 3, and regenerate the table.

**M11. Side data is only zeroth-order accurate at the boundary of a region, and the returned object contains unused points** (Section 8.2 ll. 599–603; Fig. 15; Appendix A ll. 818–819; `interpolatesidedata` in `src/reconstruct.jl`).
Corners without a stored value (the infeasible ones) are left out and the weights renormalized, so a linear function is not reproduced. For s = x + y on the unit disc I get errors of 0.117 at boundary points with cube sizes 0.125–0.25, and 0.038 with cube sizes down to 0.031. 252 of 641 points are affected. In Fig. 15 the amplitude peak lies on the boundary.
Furthermore `Reconstruction.points` keeps points that no simplex uses:
- 204 of 845 in my region example, all infeasible;
- 365 stored against 249 used for Fig. 13c, whose title reports 249.

For these `interpolatesidedata` returns NaN, so `extrema(v)` on the Appendix A listing gives (NaN, NaN).
*Requested:* describe the boundary treatment and its order in the paper, offer evaluation of the side data at all corners of boundary n-cubes or a linear extrapolation, and remove unused points.

**M12. The numerical experiments cannot be reproduced from the manuscript** (contrary to l. 723, "reproduced from the formulas").
The following are undefined:
- the "skew closed curve" and the "curve, 2 eq. (3D)" of Fig. 5 (ll. 207–213);
- the "disc with a thin arm" of Fig. 7;
- all problems of Table 1 (three rows have no description at all; no domains, constraints or step counts per row);
- the "cheap disc and expensive lobed curve" (ll. 304–308);
- the "six tests with one equation" and the three-equation problem of the predictive refinement (ll. 395–398);
- the torus (l. 550);
- the Mandelbrot run (l. 700).

*Requested:* an appendix table with f, c, domain, initial mesh and settings for every experiment, or the "supplementary document" as formal supplementary material rather than a file in a repository.

**M13. Software availability and release state** (ll. 626–631, 770–773; `README.md`; `Project.toml`; `.travis.yml`).
- The paper gives `github.com/bachrathyd/MultiDimensionalBisectionMethod.jl`. The README installs from `github.com/bachrathyd/MDBM.jl`, `rev = "v1"`, which is also the git remote.
- The version is `1.0.0-DEV`; the package is unregistered ("It is not registered yet"); there is no tag for the submitted state and no archived snapshot with a DOI.
- The paper contains no installation instruction and no Julia version (≥ 1.10 is required).
- The only CI file targets Julia 1.0–1.5 on Travis, so there is effectively no CI and no coverage.
- The committed documentation has three pages and no hosted link.
- The README cites internal notes (`paper/results.md`) as evidence.

*Requested for a software paper:* tagged release, registered package, archived DOI in the Data availability statement, working CI.

**M14. Input validation and defaults do not match what the paper promises** (Section 9 ll. 711–719: "a value that cannot be used stops the run with a message that says what is expected"; "the defaults are chosen to be robust; Table 4 collects them").
Verified:
- Non-monotone ticks `[0, 2, 1, 3]` are accepted silently. The result has 162 n-cubes with a point error of 2.3e-2. Line 102 requires monotone ticks.
- m > n (three equations, two parameters) returns "0 n-cubes" and a `Reconstruction{0}` without an error.
- `interpolationorder = 3` or `7` is silently treated as 1.
- `getinterpolatedsolution` and `reconstruct` on an unsolved problem return the centres of all 100 initial cells without a warning.
- A misspelled keyword (`abstoll`) gives a `MethodError` about the internal type `FitOptions`.
- A function of one vector argument, or the wrong number of axes, gives a raw `MethodError` with no hint that f is called as `f(x1, …, xn)`.
- `mdbmplot` without a Makie backend gives a `MethodError` with no hint.
- A closed component inside one initial cell gives 0 n-cubes and no warning.
- Table 4 lists "adaptive with a tolerance" as the robust choice, but `solve!(p, k)` is uniform by default. The default selection rule is `:minmax` while the paper's tests use `:count`.
- With the default `neighbourcheck = :end`, the n-cubes added by the final check keep the indicator `Inf` and are never compared with the tolerance: 8 of 1 130 in the Appendix B listing, 28 of 3 940 at 1e-4. Line 351 says such n-cubes "count as not converged", yet nothing refines them.

**M15. Length and balance.**
At 52 pages the paper is long for what is new, while the evidence an engineer needs (M3, M7) is missing. Candidates for supplementary material:
- the hash map / sorted vector / tree comparison (ll. 646–654);
- the Julia-set dimension study (ll. 692–703), which is outside the scope;
- the predictive refinement (ll. 390–405), off by default and "not provoked in the tests";
- the maximum-norm aside (ll. 161–164);
- most of Section 7.4 (2.5 pages on a curved form for plots);
- Table 4, which duplicates the README.

---

## 4. Minor comments

**Front matter and wording**
- **m1.** Abstract (pp. 1–2): about 245 words over two pages. It uses "n-cube" undefined, names no engineering application and does not say that the tolerance is a distance in parameter space. "With a description in words only" reads oddly.
- **m2.** Title page: the affiliation carries the label "a" but the author has no superscript, and there is no corresponding-author e-mail.
- **m3.** Terms used before or without definition: "n-cube" and "bracketing" (abstract, l. 26; defined ll. 103, 111); "level" (used from l. 119 / 377, never defined); "isolas" (l. 42); "D-curves" (l. 848); "half size" (l. 158); "seam" (l. 242); index l in "c_l = 0" (l. 95, introduced in Section 5).
- **m4.** "The brute force" (ll. 16, 55, 655, 747) should be "brute force" or "brute-force evaluation".
- **m5.** Lines 99–101: "such places can be filtered afterwards by the magnitude of the corner values". No procedure or function is given, although poles are common in engineering characteristic functions (FRF-based ones).

**Method description**
- **m6.** Eq. (2), ll. 102–109: for non-equidistant ticks and anisotropic cells (Fig. 8: 0.156 × 0.125), say what "h" means in Tables C.1 and 2.
- **m7.** Lines 124–126, 756–757: the missed-component limitation needs practical guidance on choosing the initial mesh (for instance from the expected lobe width). The software gives no diagnostic when nothing is found.
- **m8.** Lines 165–170: recovery of a crossing "by the neighbour check at a finer level", but the default check runs only once, after the last step. State what the code does when GᵀG is near-singular (threshold).
- **m9.** Section 3.3, ll. 183–185: the sharp limit ½(√n − 1) is 0.62 and 0.72 for n = 5 and 6, above the default ε = 0.5 that Table 4 calls robust, while l. 52 targets n up to 5–6. No limit is given for m ≥ 2. Discuss, or make the default depend on n.
- **m10.** Eq. (7) uses "≤"; the `FitOptions` docstring says "<".
- **m11.** Lines 186–188: "it is as accurate as the points inside" is asserted without evidence. Tell users that `getinterpolatedsolution` returns near-duplicate points (20 of 48 in Fig. 2a lie outside their own n-cube).
- **m12.** Lines 208–213: give the fit range of the measured orders. README says order 2 costs "27–57 %" more; the manuscript says "29–57 %".
- **m13.** Section 5.2, ll. 304–308: a saving of 1–8 % at mesh size 0.5 means the ordered evaluation only matters for fine initial meshes. Say so in Table 4.
- **m14.** Lines 260 and 729, "No point with a negative constraint": Table 1 lists min c = −6e-17. Add "to round-off".
- **m15.** Lines 373–375: "the rule changes the path and not the result" is shown for one case. I confirm it for the peak at 1e-4, where `:count` and `:minmax` both give 936 n-cubes and 3 390 evaluations. State the software default.
- **m16.** Lines 390–405 and Table 4: predictive refinement is recommended for "expensive functions", the target use, yet it is not validated on one.
- **m17.** Line 644: the user function must be thread-safe by default. This is a trap for typical engineering codes with preallocated work arrays and deserves more than half a sentence, or a serial default.
- **m18.** Lines 692–693: the dimension 1.2683 of the Julia set of z² − 1 is cited to the author's own paper [2]. Cite the primary source.
- **m19.** Conclusions ll. 745–749: "competitive … even for functions that cost a fraction of a microsecond" overstates. Table C.2 gives grid/method = 0.04 for the sphere at 0.02 µs and a break-even of 0.5 µs on 12 threads (l. 678). Lines 759–761 ("open points …") are too vague to be useful.

**Figures**
- **m20.** Figs. 1–4, 6, 9, 12: in-figure text is about 4–5 pt at print size. The explanatory lines under Figs. 2 and 9 and the norm values under Fig. 4 are barely legible.
- **m21.** Fig. 2a: the "red points lying inside" are not visible, and the red polyline is not explained in the caption. Axis labels are "x [-]" in Figs. 2 and 10 but "x" in Figs. 1, 7, 8, 11 and 13.
- **m22.** Fig. 4: the legend overlaps the drawing in panel (c).
- **m23.** Fig. 5: tick labels with non-integer exponents (10^−2.5); overlapping tick labels in the two right-hand top panels; no reference slopes; legend only in the first panel.
- **m24.** Fig. 7: mostly empty panels; the evaluated points (the message of the figure) are invisible at print size.
- **m25.** Fig. 15: rainbow colour map (not greyscale or colour-blind safe). The thin white mesh lines are hardly visible, so the difference between (a) and (b), which is the point of the figure, cannot be seen. The title of panel (b) has lost its opening parenthesis and touches the left edge.
- **m26.** Fig. B.1a: the 3-D panel is too small and the grey projection is hardly visible.

**Tables**
- **m27.** Table 1: "+0.00 %" and "−0.00 %"; "Error" of which quantity per row; tolerance and steps per row missing.
- **m28.** Table C.1: name the contour routine (Makie's `Contours`, per the benchmark script). State that the contour time is not part of the break-even, and that the break-even is T_MDBM / (N_grid − N_MDBM).
- **m29.** Table C.2: say in the caption that the "cost of a call" is artificial (a loop of sine evaluations).
- **m30.** Table 4 floats into the Conclusions (p. 43).

**Listings, API and repository**
- **m31.** Appendix A, ll. 814–819: `c1`, `c2` and `s` are undefined, so the fragment fails as printed (`UndefVarError: c1`).
- **m32.** Appendix A, ll. 802–803: `using GLMakie` requires a separate installation; say so.
- **m33.** Appendix A, l. 785: "the problem of Fig. 8" is solved with five refinements; the caption of Fig. 8 says four and does not give the mesh.
- **m34.** Appendix A, ll. 821–825: the last call re-solves the already adaptively solved `problem` and silently continues to level 12 (19 484 n-cubes in my run). This is confusing under the heading "options (defaults first)".
- **m35.** README / l. 39 of the quick start: "626 evaluations instead of 20 769" counts f only; the constraint is evaluated 638 times in addition.
- **m36.** API consistency:
  - keyword `constraint=` (problem) against `constraints=` (`reconstruct`);
  - `getinterpolatedsolution` returns a tuple of coordinate vectors, while `Reconstruction.points` is a vector of tuples;
  - `MDBM_Problem` mixes naming styles;
  - `solve!` prints to stdout by default;
  - `solve!` is exported without extending `CommonSolve.solve!`, which I expect to clash with SciML packages under `using` (not run).
- **m37.** There is no function that returns ordered polylines per branch (v0.2 had `extract_paths`). Engineers need (δ, b, ω) along each lobe, and with the branch vertices of M10 this is not trivial.
- **m38.** `mdbmplot` uses no equal aspect by default, so the circle of the quick start is drawn as an ellipse.
- **m39.** Repository hygiene: stray `constraint_only__foo_nothing.png` at the root; `examples/depdin_FRFs.mat`; `examples/escooter_steering_hierarchical 2`; `examples/legacy_v0.2/temp_*.jl` for the old API. `RELEASE_NOTES.md` ("Unreleased") refers to an "Example 4 in the README" that does not exist and to `using MDBM`.

**References and declarations**
- **m40.** References: only [2] for fifteen years of MDBM. Add the earlier software, a source for the delayed-oscillator chart, marching squares and box counting.
- **m41.** AI declaration (ll. 777–783): parts of the software were written with an AI tool. State how the code was verified beyond its own test suite (independent reference solutions, review), since all evidence in the paper rests on it.
- **m42.** Lines 854–856: distances are given without unit. "24 steps per delay" should define Δt and the sampling of the delayed term (see M8).

---

## 5. Software trial log

**Environment.** Windows 11, Julia 1.12.6, one thread unless stated, on a machine that was under other load. Scratch scripts are in `C:\Users\BACHAR~1\AppData\Local\Temp\claude\s\980450622855\scratchpad\referee2\`. Nothing was written to the repository by me.

**Note on the state of the repository.** During the review the working tree was being modified by another process (docs, `src/*.jl`, examples, tests, `Project.toml`; `.travis.yml` deleted; `RELEASE_NOTES.md` renamed). From about 15:04 the working tree no longer loaded (`Package MultiDimensionalBisectionMethod does not have CommonSolve in its dependencies`). Runs 1–7 below were made against the working tree before `src/` was touched. Runs 8–13 were made against an export of commit `00a9d3c` (`git archive`) in `C:\Users\BACHAR~1\AppData\Local\Temp\claude\s\980450622855\scratchpad\referee2\snap`. All statements in this report refer to that commit. One side effect outside the repository: my first `using CairoMakie` triggered a precompilation in the user's Julia depot.

1. **README quick start, literal** (`julia --project=. t1_readme.jl`). Runs. 152 n-cubes, 626 f and 638 c evaluations, as stated in the README. Reconstruction: 235 points, 229 segments, one component, two ends; five points are unused. Min c at the n-cube points is −2.2e-16.

2. **Appendix A listings, literal** (`t2_appA.jl`).
   - First block runs. Arc length 6.2822 against 2π (−0.015 %).
   - Adaptive run: 607 n-cubes, all at level 7, max distance error 3.9e-5.
   - Two-equation curve: 248 n-cubes, 284 points, 284 segments, closed.
   - Periodic example: 333 points, 332 segments, closed through `twin`.
   - Region block fails as printed (`c1` undefined). With my own `c1`, `c2`, `s` it runs: area 3.126; `interpolatesidedata` returns NaN at 204 unused points.
   - Options block runs and continues the refinement to 19 484 n-cubes.

3. **Appendix B listing, literal** (`t3_appB.jl`). Reproduces the paper exactly: 1 130 n-cubes, 13 927 evaluations, 1 218 segments, six components (the sixth with seven points at the corner), 12 open ends. Run time 0.16 s after compilation.

4. **`examples/sidedata_delayed_oscillator.jl`.** 709 n-cubes and 666 side-data points, as in the paper. Largest amplitude 67.2.

5. **Beginner mistakes** (`t4_mistakes.jl`, `t5_more.jl`). Results as listed in M14. In addition:
   - Good, specific messages for a Bool return (warning), a complex return (`give the real and the imaginary part as two equations`), NaN (note printed after the solve), a single tick, a wrong `neighbourcheck` / `selection` symbol, and `nothing` returned.
   - A pole 1/(x − 0.3) is kept as a "solution" (32 n-cubes), as documented.
   - f = x on a grid line gives 64 n-cubes and a clean line.

6. **Own problems** (`t6_own.jl`, `t7.jl`).
   - Distance errors of Appendix B at three tolerances: see M5.
   - Side data of a linear function: see M11.
   - Regenerative turning lobes in physical units, exact a_min = 0.16107 mm. Four uniform steps: 9 277 evaluations, four lobes with eight ends on the box, a_min in error by 0.05 %. This worked at the first attempt. Unit dependence of the adaptive run: see M6.
   - Semi-discretization variants: see M8. One stability evaluation costs about 139 µs.

7. **ω range starting at 0 in Appendix B.** Runs (1 392 n-cubes, 16 577 evaluations) and also returns the ω = 0 line.

8. **Reconstruction topology** (`t9_recon.jl`, `t10.jl`, snapshot): see M10. Circle, six steps: 700 n-cubes, 1 016 points, 1 016 segments, matching Table 3. Sphere, five steps: 23 048 n-cubes, 76 922 points, 153 840 triangles, matching Table 3; solve 0.137 s, reconstruct 0.138 s.

9. **Reproduction of Table 2 and Fig. 13** (`t11.jl`, snapshot).
   - Peak, tolerance 1e-3: 1 212 evaluations, error 9.2e-4.
   - Peak, 1e-4: 3 390 evaluations, error 1.25e-4.
   - Peak, 1e-5: 12 757 evaluations, error 9.8e-6.
   - Disc, tolerance 2e-2: 56 n-cubes; areas 4.250, 3.092, 3.080.
   - Disc, 1e-3: 596 n-cubes; area 3.1399.
   - All as in the paper. The same numbers were obtained with `-t 4`.

10. **Plotting** (`t8_plot.jl`, snapshot, CairoMakie from the global environment). `mdbmplot(problem)`, `mdbmplot!(ax, curve)` and the 3-D curve work. Axis names are taken from the ticks. The aspect is not equal.

11. **Examples 01–08** (snapshot). All run in 1–5 s each and print plausible results.

12. **Test suite** (`Pkg.test()`, snapshot, cut off at my 175 s limit). 21 of 25 test sets ran, with 276 assertions and no failure. The slowest is "constraints in n dimensions", 51 s. The last four sets were not reached.

13. **Not executed:** the README installation command (`Pkg.add(url=…, rev="v1")`), the documentation build, the long benchmarks, GLMakie, and Plots.jl recipes outside the test suite.

---

## 6. Verified versus suspected

**Verified by my own runs on commit `00a9d3c`:**
- The listings of Appendix A (except the undefined `c1`, `c2`, `s`) and Appendix B run as printed.
- Reproduced numbers: README quick start; Appendix B; Fig. 15a; the peak rows of Table 2; Fig. 10c; Fig. 13; the circle, sphere and curve (12) rows of Table 3.
- Not reproduced: the Table 3 row "sphere ∩ plane" (M10).
- Tolerance exceeded on the two-equation problem, with the counts and gradient angles given in M5(c).
- Unit dependence of the adaptive mesh (M6).
- First-order against second-order behaviour of the two semi-discretization variants at b = 0.5 (M8).
- Loops, degree-3 vertices and zero-length segments in the Appendix B reconstruction (M10).
- Boundary error of the interpolated side data, and unused points with NaN (M11).
- All validation gaps and the `Inf` indicators listed in M14.
- Timing of the sphere (M4).
- Contents of `RELEASE_NOTES.md`, `Project.toml`, `.travis.yml` and the committed docs; URL mismatch between manuscript and README; 13 uncited bibliography entries.

**Derived from the paper's own numbers (not run):**
- M5(d), the sphere row of Table 2.
- M5(e), the cost of the inherited-error safeguard (Figs. 10c and 11c).
- m9, the default ε against the paper's sharp limit for n ≥ 5.
- m19, the over-statement relative to Table C.2.

**Suspected or from memory, not verified:**
- That the mid-step sampling is the form of the zeroth-order semi-discretization given in [1]. This is from memory of the book; the numerical difference between the two variants is verified.
- That the indicator of Eq. (10) under-estimates *because* of the gradient angle. The correlation is observed; I did not test a corrected indicator.
- That the stale Table 3 row comes from an earlier reconstruction version.
- That exporting `solve!` clashes with SciML packages (not run).
- Whether the repository URL printed in the manuscript exists (not opened).
- The reported maximum and mean distances of Appendix B (0.112 / 0.032 and so on) were not recomputed. My point checks at b = 0.5 are of the same magnitude.
- The four test sets not reached within my time limit, the documentation build and the installation command.
- The thread-scaling and full-grid timings of Tables C.1 and C.2, which were not re-measured.

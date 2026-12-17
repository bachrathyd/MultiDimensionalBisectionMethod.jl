# Referee report: "Adaptive Multi-Dimensional Bisection Method for implicitly defined manifolds of black-box functions"

Basis: main.pdf, LaTeX sources, supplement, results CSVs, package v1.3.0 run locally (Julia 1.12). [V] = verified by me; [S] = suspected.

## Summary
1. The paper describes a grid-based method that finds curves, surfaces or regions f(x)=0, c(x)≥0 from corner values only. New parts are an adaptive refinement (error indicator, then per-axis halving) and a reconstruction.
2. The uniform algorithm is sound and reproducible. I rebuilt it from the text and matched the package exactly [V].
3. The headline gain ("3 to more than 200 times") and the overhead ("1–3 µs") do not survive a check against the author's own CSV and my timings.
4. Results come from two versions and two algorithms. The recommended algorithm is absent from every engineering result.
5. The engineering content is one dimensionless oscillator. Better examples already sit unused in the repository.

**Verdict: MAJOR REVISION. Confidence: high on evidence and software, medium on novelty against the isosurface/subdivision literature.**

## 1. Fit and significance
I would send it to review, with hesitation. It is a legitimate software/method paper, but it reads as numerical geometry: circle, sphere, needle, peak. No reference is from this journal, and engineering is confined to Section 8.2 and Appendix B.

**What the front matter must show**
- **Title:** name the use, e.g. "Adaptive multi-dimensional bisection for stability charts and other implicit solution sets of black-box engineering models: method and open-source software".
- **Abstract:** start from the engineering problem. Give one engineering number (eigenvalue problems solved, against the grid). Drop "The core idea dates from 2006…".
- **Introduction:** put a stability chart in Fig. 1, not a cubic polynomial.

**Case studies** (all six run and reproduce their checks [V])

| Case | Recommendation |
|---|---|
| Delayed Mathieu | Into the main text. 1334 eigenvalue problems against a 4 723 201-point grid, checked by Hill's method. It answers an "open point" of the Conclusions. |
| Turning lobes | Replace Appendix B. Closed-form reference, chatter frequency, and stable side from the stored gradients. |
| Tyre shimmy | Add, short. Surface in 4 parameters, 4 equations for double Hopf points, published reference. |
| Four-bar linkage | Optional, half a column. Disconnected branches without a starting point. |
| Cusp, two delays | Supplement. |

**Missing**
- A function that is really expensive (FE buckling, flutter or limit-state model, ≥ 1 s per call), reported in wall time.
- One example in physical units with per-parameter tolerances (rpm, mm).

## MAJOR points

**M1. The headline factor is a selected best case** (Abstract; Table 4; §6.4; Conclusions) [V].
I recomputed uniform/chosen-axes from `directional.csv` for all tolerances:

| Problem | Ratio at each tolerance |
|---|---|
| sin(1/x) | 4.9 at 10⁻³, 8.7 at 10⁻⁴ (error 59× the tolerance), 127 at 3·10⁻⁵, 217 at 10⁻⁵ |
| cusps | 4.5 at 10⁻³, 36 at 10⁻⁴ |
| D-curves | 1.5 at 10⁻², 2.8 at 10⁻³, 3.5 at 10⁻⁴ |
| needle | 1.2–3.3 |

Table 4 prints one tolerance per problem. The "200" comes from one function at one tolerance.
*Required:* ratios over the whole tolerance range; an abstract number for typical engineering tolerances; "up to 200" only with its condition.

**M2. Two versions, two algorithms** (§9, §6.3–6.4, Data availability) [V].
- Table 3, Fig. 9, Fig. 12, Table 5 and Appendix B use v1.0.0 with all axes halved. The recommended default since v1.3.0 is per-axis halving.
- Appendix B listing in v1.3.0: 1279 n-cubes and 11 337 evaluations; the paper prints 2436 and 28 465.
- All-axes mode in v1.3.0 does not reproduce the printed counts either: 2435/28 382, and Fig. 12 gives 724/1500 instead of 728/1505.
- On Fig. 12, the paper's engineering example, per-axis halving needs **more** constraint evaluations (1757 against 1500). This is not mentioned.

*Required:* one archived version with a DOI, everything recomputed, the final algorithm used throughout, and all-axes halving reduced to an ablation.

**M3. Overhead claims are wrong for the recommended algorithm** (Abstract; §6.4 "at most about one microsecond per evaluation") [V].
One thread, v1.3.0, minimum of 8–25 runs, µs per evaluation:

| Problem | All axes | Chosen axes |
|---|---|---|
| peak, 10⁻⁵ | 1.4 | **11.8** |
| D-curves, 10⁻⁴ | 1.4 | **6.8** |
| sphere, 10⁻³ | 1.7 | 2.4 |
| sin(1/x), 10⁻⁵ | **39** (2.5 s in total) | 3.4 |

- With the cheap peak function the run with 4× fewer evaluations is 2× slower (40 ms against 19 ms).
- `directional.csv` has no timing column, so the claim has no stored evidence.
- The 39 µs suggests superlinear bookkeeping, possibly the level grading [S].

*Required:* timing table, scaling with the number of n-cubes, corrected abstract.

**M4. The interval-code comparison is undocumented and contradicted** (§1; Conclusions) [V].
- "One to two orders of magnitude smaller point errors at equal run time" has no table, settings, script or CSV.
- The supplement (§15) says that interval codes "were not run on problems where they apply". §9 says that every table and figure has a script.

*Required:* document it fully or delete it from both places.

**M5. The baseline is too weak.**
- The full grid at the finest cube size is the worst competitor. The supplement itself admits that one such grid is up to 4× larger than needed. The "0.02 %" compares 13 406 evaluations with a 67-million-point grid.
- Required comparisons:
  - (a) full grid plus contour at **equal error**;
  - (b) an adaptive contour tool, e.g. MATLAB `fimplicit`/`fimplicit3` or Mathematica `ContourPlot`;
  - (c) sign-change quadtree refinement plus marching squares, the obvious 50-line alternative;
  - (d) continuation on one connected curve and on one problem with isolas;
  - (e) documented interval codes.
- A crude finite-difference predictor–corrector that I wrote needed 425/1016/3070 evaluations on the peak at 10⁻³/10⁻⁴/10⁻⁵, against 457/1025/3415 for MDBM [V; my error control was only approximate]. It failed on sin(1/x). Parity on one curve plus no starting point is a good message. The paper should show it.
- "No other tool" (l. 78) needs a literature check that includes GAIO-type subdivision.

**M6. Tolerance statements do not generalise** (§6.1, §6.3, Conclusions) [V].
- "At most 1.02 times the tolerance for one equation": the author's CSV gives 1.10, 1.22 and 1.21 for the peak below 10⁻⁵ (all axes), and 1.17–1.25 for the resolved ellipse.
- "The problem with two equations … stayed below the tolerance" (chosen axes) rests on one problem. The author's case studies give 1.71·10⁻³ (turning) and 1.34·10⁻³ (two-delay kernel) at tolerance 10⁻³.

*Required:* test on the case studies; call it a target; state the observed range.

**M7. The adaptive method cannot be re-implemented from the text** (§6.2–6.4). There is no pseudocode. Undefined:
- how κ is initialised and inherited by an n-cube found by the neighbour check ("or larger ones where the stored values around it show them");
- how rule (13) combines with per-axis errors and per-parameter tolerances;
- the neighbour search in the split tree;
- the jump test, which is on by default in the software and appears only as "jump test off".

*Required:* two algorithm boxes, uniform and adaptive.

**M8. Level grading appears to have no effect.**
With the inherited error on, `review1_ablation.csv` gives identical results with and without grading in 6 of 7 cases; the seventh differs by 4 evaluations [V]. Per-axis halving drops it anyway. Remove it from the claims or show a case where it matters.

## MINOR points
1. Table 2: circle, sphere, needle and ring use square-root forms, so ‖∇f‖ is constant for three of them. With x²+y²−1 the error at 6 steps doubles (6.3·10⁻⁵ against 3.1·10⁻⁵), and the "worst case" sphere at 10⁻³ gives 3.7·10⁻⁴ instead of 9.8·10⁻⁴ [V]. State this.
2. The root signs of Table 2 vanish in text extraction with pdftotext, which then shows other equations.
3. Tables 2 and 3 run into the right margin.
4. "Ring" in the text is "circle, 2 eq. in 3 par." in Figs. 9 and 10.
5. The paper uses θ = ½ by count; the package default is θ = 1, min–max. Align them.
6. `threads.csv`: the column `cost_us` says 250 µs, while the run times imply 89 µs, the value in the paper.
7. §6.4 "0.76–1.01 at equal error": the circle at 3.2·10⁻⁷ costs 2.0× for an equal error (1.192 against 1.193·10⁻⁷).
8. Appendix A: "one polyline per branch" returns point indices, not coordinates.
9. Table 1 is unreadable before Section 6. Move it or shorten it.
10. About 18 pointers to the supplement contradict "the paper does not rely on them".
11. §2.4 "noise": give the rule as a formula linking a, ‖∇f‖ and the tolerance.
12. Remove the remark on the AI-declaration sentence from the source only once it is confirmed true.

**Where I got lost:**
- §1 l. 70–90, related work mixed with results;
- §3.3, the acceptance region before the reader knows why;
- §6.1, three indicators of which two are rejected;
- §6.4, the second algorithm after the first one has been fully evaluated;
- §7.1, "lowest face" without a worked example.

## Checked statements

| Statement | Result |
|---|---|
| 48 n-cubes, 20 points outside (Fig. 2) | ok, own code |
| Circle 700/2581, sphere 23 048/70 823 | ok, own code |
| Error ÷4 per step | ok |
| Table 3: circle, sphere and ring rows; peak counts and errors | ok |
| 9.2× and 2.7× without safeguards | ok |
| 3–38 % more evaluations for the inherited error | ok |
| Effectivity ranges, §6.3 | ok |
| 1–8 % and 25–38 % (ordered constraints) | ok |
| Constraint errors 0.00 to −2.1 % | ok |
| 0.9–2.9 µs overhead | ok for v1.0.0 only |
| 0.02–6 % of the full grid | arithmetic ok, baseline unfair |
| Speed-up 4.5–5.2 on six threads | ok |
| Axis choice adds ≤ 1 µs | **not ok** |
| At most 1.02× the tolerance | **not ok** outside the printed range |
| "3 to more than 200" | **misleading** (1.0–217 over the tolerances) |
| Interval comparison | **no evidence** |
| Appendix B and Fig. 12 counts in the current version | **not reproduced** |

## Re-implementation notes
My 46-line code from Sections 2–4 reproduced the n-cube counts, evaluation counts and errors of the package in all 20 configurations (circle, sphere and ring, two forms each, 3–4 levels). This is a real strength. Ambiguities that I had to guess:
- §2.3 ends with halving; it does not say that a final evaluation and selection follow.
- Whether "steps" counts halvings or passes.
- §3.2: the threshold for a "zero" gradient in floating point.
- §4: whether rejected n-cubes of the last level count as "examined before" (I assumed yes).
- Zeros satisfy both signs in (3) but count as positive in §7.1.
- Whether evaluation counts include the initial grid (yes).

## Software friction
The README listing gives exactly the stated 626/638 evaluations.

**My problems**
- *Snap-through truss* (N and m, constraint on tangent stiffness): two stable branches from 381 evaluations, limit load 5915 N against 5921 N.
- *Bending–torsion flutter* (two equations): 3590 evaluations, |Re λ| ≤ 0.024 1/s at the computed points.

**Friction**
1. **Serious:** `solve!(p, 4; abstol=1e-6)` stops with all 152 n-cubes above the tolerance (worst 2700×) and prints no warning.
2. **Serious:** y = tan x at `abstol=1e-2` returns 118 false points of 392 on the poles, with no warning and none flagged by `jumpcubes`. At 10⁻³ they are flagged. The documentation says that the jump test catches them.
3. `solve!` without a step count gives a raw MethodError. With a tolerance the count should be optional.
4. `MDBMProblem(f, (10, 10))` gives an internal `toaxis` MethodError.
5. A single scalar tolerance is accepted silently for parameters in N and m.
6. "No cube needs refinement; stopped before step 8" reads like a failure. Say "tolerance reached".
7. The README and settings page still promise "about 2–3 times fewer" evaluations.
8. `selection=:count, refinementratio=0.5` is needed in every example, so it should be the default.
9. Missing: export of branches with coordinates, a stable/unstable label, a MATLAB or Python interface.

Good: messages for a wrong argument count, an unknown keyword, a Boolean constraint and an empty result.

## Proposed cuts (manuscript pages; 3.7 ≈ 1 journal page)

| Cut | Saved |
|---|---|
| Indicators (a), (b), Fig. 7, Fig. 8a to the supplement | 3 |
| Merge §6.3 and §6.4, Tables 3 and 4, Figs. 9 and 10 around the final algorithm | 5 |
| Order 2 (§3.4) and curved form (§7.4) to the supplement | 2 |
| Merge Figs. 3 and 4; drop Fig. 5 or reduce it to one panel | 1.5 |
| §7.5 repair details, Table 5 to the supplement | 2 |
| §9: number types, storage, step prediction | 2 |
| Introduction: feature lists, Table 1 | 2.5 |
| Appendix B replaced by turning lobes | 2 |
| Conclusions halved | 1.5 |
| **Total** | **≈ 21 (≈ 5.5 journal pages)** |

Spend about 8 pages on Mathieu, turning, shimmy and one expensive model. Target: 50–54 manuscript pages.

## Not verified
Peak memory, behaviour for n ≥ 5, the 2012 paper, the legacy timings, the Table 5 topology checks, and the novelty claim against the wider literature.

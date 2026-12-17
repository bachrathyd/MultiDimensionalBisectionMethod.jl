REFEREE REPORT: "Adaptive Multi-Dimensional Bisection Method for implicitly defined manifolds of black-box functions"

## Summary
1. The paper documents MDBM: corner-value linear fit, closest point, acceptance test, constraints. It adds an h–h/2 type indicator, per-cell choice of halving axes, and an in-cell reconstruction.
2. The software is real and works. Evaluation counts are honest: calls = cache size + 1 constructor probe, and `reconstruct` evaluates nothing.
3. Most formulas are right. One stated factor is wrong, and one "leading order" claim is false.
4. The headline savings come from axis-aligned examples and largely vanish under rotation. The accuracy claim for one equation and the "no gaps" claim both fail on generic problems.
5. Much of the paper documents a mode that is no longer the package default. It is far too long.

**Verdict: MAJOR REVISION. Confidence 4/5.**

All tests below used v1.3.0 with the paper's settings (count rule, ρ=½, `jumpcheck=0`). Reference errors are first-order distances |f|/‖∇f‖ with central-difference gradients. "auto" = chosen axes, "all" = halving along all axes.

## MAJOR (all numbers measured by me)

**M1. The savings factors depend on axis alignment, and this is not stated (abstract, §6.4, Table 4, Conclusions).**
The three examples with gains of 21–217 bend along a coordinate axis. I rotated the paper's own problems:

| Problem (tolerance) | auto evals | all evals | gain of auto over uniform, equal error |
|---|---|---|---|
| ellipse 1:0.04, 0° (1e-5) | 2 990 | 28 216 | 21 |
| same, 10° | 9 349 | 28 842 | 3.7 |
| same, 30° | 25 982 | 36 587 | 1.8 |
| same, 45° | 21 063 | 35 254 | 1.7 |
| peak, 0° (1e-5) | 3 402 | 13 348 | 10.3 |
| peak, 30° | 17 027 | 13 606 | 2.3 |
| peak, 45° | 18 096 | 14 582 | 2.5 |
| needle along (1,1,1) (1e-3) | 68 195 | 47 749 | 0.9 (first uniform level meeting the tolerance: 62 213) |
| tilted torus (1e-3) | 216 933 | 114 920 | 0.6 |
| Cassini oval with neck (1e-5) | 17 705 | 16 655 | 1.1 |

- On rotated peak, needle and torus, "auto" costs 24–89 % more than "all". The text admits only "about 20 %" for a diagonal curve.
- Recommendation (iv), "everywhere else the axes should be chosen", is therefore wrong as stated.
- Table 4 hides that the needle at equal *tolerance* costs the same in both modes (31 143 against 30 853).
- Required: rotated variants in Table 4, an equal-tolerance column, and an abstract that says "when the curvature is aligned with a parameter axis".

**M2. "At most 1.02 times the tolerance for one equation" does not generalise (§6.1, §6.3, Conclusions).**
- 60 random smooth level sets (n=2, 8 Fourier modes, tolerance 1e-4, mesh 0.1), mode "all": error/tolerance median 2.1, max 3.5; all 60 runs exceed the tolerance. The v1.0.0 grading (`balancecheck=:every`) gives identical values.
- n=3, 20 surfaces: median 3.9, max 29.8.
- Reproducible case: sin(3x+0.2)cos2y+0.3xy−0.2 on [−2,2]², mesh 0.25, tolerance 1e-5. Largest indicator 1.00 tolerance, largest error 2.10, 100 points above.
- "auto" is better but also exceeds: median 1.04, max 1.49 (n=2); max 1.75 (n=3).
- Cause: the points accepted *outside* their n-cube. For n=2 at 1e-5, 1 250 of 25 590 outside points exceed the tolerance, against 26 of 51 921 inside points.
- This contradicts §3.3 ("as accurate as the points inside"). It is probably also the unexplained D-curve excess (suspected, not tested).
- The reconstruction points are much better: n=2 "all" median 1.0, max 1.5; "auto" max 0.84.
- Required: state this, and define the error on the reconstruction or evaluate the indicator at ξ*. Test on randomised problems, not six chosen ones.

**M3. The gap-free claim is false (§6.4 "so the reconstruction has no gaps"; §7.2, Table 5, Conclusions).**
- Two equations in three parameters, random Fourier pairs (mesh 0.2, 100 systems). Runs with open ends strictly inside the box: 17 (uniform, 3 steps), 20 ("all"), 9 ("auto").
- Gaps become rarer with refinement but persist: 41, 23, 12, 6, 3 of 60 after 1–5 uniform steps.
- Three equations in four parameters: 2 of 12 ("auto"), 7 of 12 ("all").
- The paper's own ring, shifted and tilted at random, "all" at 1e-3: 13 of 300 closed curves are open. Example: centre (−0.155, −0.026, −0.083), plane slopes 0.154 and −0.082. "auto" and uniform: 0 of 300.
- One equation, rotated needle surface, "all": 2 of 100 have open edges; "auto" 0 of 100.
- Two mechanisms. (i) A clipped n-cube is not kept: 3 of 12 cases vanish with a larger acceptance tolerance or order 0. (ii) The face root: 9 of 12 remain. In the ends I examined, some faces have no or two roots of the bilinear pair inside them, while the algorithm allows one point per face.
- Fig. 5d ("leaves a cube through two of its six faces") is not general.
- Required: correct the claims, list this defect in §2.4 and §7.5, run a randomised test, and ideally find all roots per face.

**M4. The factor ¼ does not hold "for a smooth function to leading order" (§6.1).**
It holds for pure ξ_j² terms only. For a mixed term tξ₁ξ₂ the gap is ¾t and the child error ¼t, so the true error is 4/3 of η. For ξ₁ξ₂+ξ₂ξ₃+ξ₁ξ₃ one child has error 4η. In random quadratics single children reach 1.6η (n=2) and about 11η (n=3, 4); the largest error over all children stays ≤ 4/3 of the largest η. State the assumption (no mixed second derivative) or change the factor.

**M5. The comparison omits the authors' own better baseline (§6.3, §7.4).**
The evaluation-free correction of §7.4 applied to *uniform* refinement:
- peak: 6.9e-6 with 4 865 evaluations, where Table 3 needs 13 406 for 9.8e-6;
- needle: 7.0e-4 with 4 299, where Tables 3 and 4 need about 31 000 at tolerance 1e-3;
- sphere: 9.3e-4 with 881, where Table 3 needs 70 965.

Adaptive plus correction is better still (peak, tolerance 1e-4: 1.5e-6 with 1 025 evaluations). So adaptivity has value, but the tolerance controls points that the package can improve 10–100 times for free on smooth problems. The correction is poor where the mesh does not resolve the curve (sin(1/x), 147 871 evaluations: 3.3e-4 corrected, 8.7e-5 uncorrected). Required: add corrected results to Fig. 9 and Table 4.

**M6. An unsupported comparison (end of "Related methods", repeated in Conclusions).**
"One to two orders of magnitude smaller point errors" than interval codes comes with no table, set-up or data, and I found no such script in `paper/benchmarks`. The supplement states the opposite: "continuation and interval codes were not run". Document it or delete it.

**M7. Two versions, two methods.**
- Tables 3 and 5 and Figs. 8, 9 and 12 use v1.0.0 with all axes. The recommended default is v1.3.0 with chosen axes, without grading and with a jump test that the paper never explains ("jump test off", §6.4, is undefined).
- Listing A with `abstol` runs a different algorithm in the current release.
- Required: one version. Make chosen axes the main algorithm and "all axes" the ablation.

**M8. Isolated points are claimed (§2.2, d=0) but never quantified.**
40 random 2×2 systems, 501 roots, 8 uniform steps:

| Setting | lost, mesh 0.2 | lost, 0.1 | lost, 0.05 |
|---|---|---|---|
| order 1 (default) | 51 (10 %) | 6 | 1 |
| order 1, `:all` neighbours, every step | 17 | 1 | 0 |
| order 0 | 4 | 2 | 1 |

- The default is the worst choice here. "A lost solution point cannot be recovered" is too absolute.
- Order 1 returns about 2.1–2.2 n-cubes per root; duplicates are not discussed for d=0.
- Report this with recommended settings, or remove d=0 from the claims.

**M9. Novelty is too broad.**
h–h/2 estimation, marking, 2:1 grading, direction selection and cell-wise simplicial reconstruction are all known. What is new is their combination for m≥2 black-box equations with stored values. "No other tool" must be narrowed.

Missing references I am confident exist:
- Suffern 1990 (quadtree contouring); Snyder 1992 (interval analysis for graphics); Plantinga & Vegter 2004 (isotopic approximation).
- Dobkin et al. 1990 (piecewise-linear contour tracing); Allgower & Gnutzmann 1987.
- Csendes & Ratz 1997 (subdivision direction selection); Apel 1999 (anisotropic finite elements).
- Breda, Maset & Vermiglio 2009 (adaptive level curves; TRACE-DDE), directly relevant to stability charts.

To verify: Min 2003, simplicial isosurfacing in arbitrary dimension and *codimension* (J. Comput. Phys.), which bears on §7; Boissonnat, Kachanovich & Wintraecken, tracing isomanifolds; Kornhuber & Roitzsch 1990, directional refinement.

## MINOR
1. After Eq. (12): "up to 1/sinθ" is wrong. The supremum is √(1+|cosθ|)/sinθ. At θ=30° it is 2.73, not 2.0; at 10° 8.11, not 5.76.
2. Eq. (9) is sufficient, not sharp. The largest ‖ξ*‖₂₀ is about (1+√n)/2, so n^{1/p} is superfluous. The old 0.5 is in effect enough up to n=4. For a curve with n=5, m=4 Eq. (9) costs 121 685 evaluations against 93 162 with the sharp 0.618, with no open ends in either.
3. §5.1 ("if the point satisfies the constraints, nothing changes") contradicts §8.1 ("mixed ones are pinned") and "one rule" in the Conclusions. For m=0 the code pins by a different rule: on a disc, 44 of 208 n-cubes with a feasible centre were pinned.
4. §6.1 says "equations and active constraints"; the code includes every constraint that changes sign in the n-cube.
5. §2.4: "a closed component … whose corners show no sign change is not detected" is wrong for order 1. Circles of radius 0.2h were found in 74.5 % of cases (order 0: 13 %).
6. §3.4: third order holds only away from the box boundary. For a curve that reaches it, the order of the largest error fell to 0.9–2.5 (interior 3.0). The four tests are closed curves or surfaces; say so.
7. "Uniform refinement divides the error by four per step in every problem" is untrue on coarse meshes (peak: 1.05e-1 → 1.19e-1) and for the cusps.
8. Eq. (15): "bound" holds only inside [−1,1]ⁿ, not at accepted outside points.
9. §9: the run-time model over-predicts speed-up (90 µs: 5.4–5.7 predicted, 4.5–5.2 measured). Do not call it "close".
10. Table 5 ring: 544 points; `reconstruction.txt` has 572. Regenerate.
11. §2.1: "guaranteed convergence" needs continuity; "straightforward" extension contradicts the next sentences.
12. "They need human interaction … not automatic" is unfair to modern continuation codes. Delete.
13. §1: expensive means "1 ms or more"; §9 gives break-even near 0.1 µs. Reconcile.
14. Figs. 1, 7, 8, 9 and 11 have very small text. Fig. 8 left panels do not show the mesh. Fig. 10a is a grey smear.
15. The only engineering function costs 0.11 ms. A paper about expensive functions needs one expensive, time-periodic example.
16. English: one-sentence lists, "in any case", "in advance"; the abstract reads as a feature list.

## Equations checked
- **Right:** (1), (2), (3), (4), (5; independent gradients), (6), (7), (8; attained), (10), (11), (13), (14; second order), (16), (17), (B.1).
- **Right, with a caveat:** (9), sufficient but not minimal. (12), formula right, following sentence wrong (minor 1) and the ¼ limited (M4). (15), cautious inside the n-cube only.
- **Also confirmed:** order-2 coefficients (5, 16, 25) and coefficient count; crossing at −ζ/π; δ=1.42941 and 1.92767 at b=0.5; semi-discretization errors −1.46e-3 and +4.59e-3 (r=24), divided by about 4 at r=48.

## Proposed cuts (estimates, double-spaced pages)
| Cut | Pages |
|---|---|
| Roadmap of supplement and documentation; cell-mapping paragraph; shorten Table 1 | 2 |
| §2.1 and Fig. 1: condense, merge with Fig. 2 | 1.5 |
| §3.4 order 2 to supplement, keep two sentences | 1 |
| §4: drop Fig. 5 | 1 |
| §5.2 to supplement | 0.5 |
| §6.1–6.3: indicators (a), (b), Fig. 7, Fig. 8 to supplement; merge Tables 3 and 4 and Figs. 9 and 10c,d | 5 |
| §7.3–7.5: "moving", merging details, timings | 1.5 |
| §8.2: shorten; drop Fig. 12b | 1.5 |
| §9: number types, interface, prediction, legacy timings | 2 |
| Conclusions: halve | 1 |
| Appendix B: shorten the semi-discretization error study | 1.5 |
| **Total** | **about 18** |

## Verified and suspected
- **Verified by computation:** M1–M5, M8, minors 1–3, 5, 6. Verified by reading code, data or text: M6, M7, minors 4, 7, 9, 10.
- **Suspected only:** the outside-point cause of the D-curve excess; the split between the two gap mechanisms beyond the cases examined.
- **Not checked:** run times, thread scaling, memory, the noise example, the constraint tests in up to six parameters.

Scripts e1–e14.jl are in C:\Users\Bacharthy\AppData\Local\Temp\claude\s\980450622855\scratchpad\refA. No repository file was changed.

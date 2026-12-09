# Manuscript structure after shortening — what is where and why

State: 2026-12-09. Layout unchanged (`elsarticle`, `preprint,review,12pt`: 1.5 line spacing, line numbers, 13.5 cm text width, about 25 lines per page).

| Document | Source | Pages |
|---|---|---|
| Journal paper | `manuscript/main.tex` + `manuscript/sections/*.tex` | **30** (was 60): front matter and body 26.9, Appendix A 1.1, references 1.7; the last page is 80 % full |
| Appendix-Extra (repository only) | `manuscript/extra/main_extra.tex` + `manuscript/extra/appendix_extra.tex` | 19 (A4, 11 pt, single spacing) |
| Open items, old comments, figure list, slots | `notes/manuscript_todo.md` | – |

Build: `latexmk -pdf -interaction=nonstopmode main.tex` in `manuscript/`, `latexmk -pdf -interaction=nonstopmode main_extra.tex` in `manuscript/extra/`. Both compile without LaTeX errors and without undefined references or citations. `main_extra.tex` reuses `../macros.tex` and `../references.bib` and does not need `main.aux`.

Section numbers changed: the old §6 (classic connection) is now §7.1, so old §7, §8, §9, §10 are new §6, §7, §8, §9. Tables: old Table 3 (adaptive) is Table 1, old Table 4 (reconstruction) is Table 2. `paper/results.md` and `paper/progress_article.md` still use the old numbers. File names in `sections/` are unchanged (`07_adaptive_refinement.tex` holds §6, etc.); `06_connection.tex` was deleted.

---

## 1. Page budget per section

"Before" is the 60-page build of commit 2db6f40; there LaTeX pushed nine pages of floats behind the references, so the section figures are mostly text.

| Part | Before (pages) | After (pages) | Floats now in the part |
|---|---|---|---|
| Title, abstract, keywords | 1.0 | 1.1 | – |
| 1 Introduction | 6.0 | 2.2 | – |
| 2 Problem statement and baseline algorithm | 3.0 | 1.9 | Fig. 1 |
| 3 Bracketing and interpolation | 9.3 | 3.8 | – |
| 4 Neighbour continuation | 3.7 | 1.4 | – |
| 5 Constraints | 5.3 | 3.2 | Fig. 2 |
| old 6 Classic connection and Bézier rendering | 4.7 | 0 (0.5 inside §7.1) | – |
| 6 Adaptive refinement (old 7) | 7.0 | 6.2 | Fig. 3, Table 1 |
| 7 Reconstruction (old 8) | 4.0 | 3.9 | Table 2 |
| 8 Implementation (old 9) | 1.5 | 2.4 | Table 3 |
| 9 Conclusions (old 10) | 0.1 (plan only) | 0.7 | – |
| Acknowledgement | 0.1 | 0.1 | – |
| Appendix A | 0.6 (headings only) | 1.1 | Fig. A.1 |
| References | 3.6 (26 entries) | 1.7 (13 entries) | – |
| Floats placed behind the references | 9 | 0 | – |
| **Total** | **60** | **29.7 → 30** | 4 figures, 3 tables |

---

## 2. What is where and why

B = stays in the body, A = in-paper appendix, X = Appendix-Extra (section number of `main_extra.pdf`), D = deleted as redundant, N = `notes/manuscript_todo.md`.

### Front matter and §1 Introduction

| Block | Now | Why |
|---|---|---|
| Abstract | B, 198 words (was about 225) | limit 200; no number in it; the sentence on sign changes is in §1/§2 only |
| Motivation (delay stability chart, semi-discretization, chatter) | B, equation set inline | reference to the missing Fig. 1 removed |
| Fig. 1 placeholder (motivation) | N | figure does not exist |
| What the 2012 paper contains | B | positioning |
| State of the art by family (6 paragraphs) | B as one paragraph; full text X §2 | compact positioning |
| Comparison table of the method families | X §2 | detailed table, 0.8 page |
| Scope (6 bullets) | B as one paragraph | "sign-change detector" stated once (§1 pointer, §2 text); "lost piece recovered through neighbours" stated once (§4) |
| Clause "although MDBM usually still needs less time" | D (noted X §14) | its own TODO said "support by a benchmark or remove" |
| Contributions (4 items) | B as running text | no list |
| Reference to the supplementary document | B, last sentence of §1 (once) | – |

### §2 Problem statement and baseline algorithm

| Block | Now | Why |
|---|---|---|
| Solution set, dimension, included cases | B | definition |
| Sign change versus root; filter by the corner values | B in two sentences; Lipschitz argument X §3 | detail |
| Grid, integer description, local coordinate | B; formulas for h_j, centre, 2^{rn} X §3 | the map x = x_c + ½Hξ is kept inline |
| Baseline algorithm (6 numbered steps) | B as one paragraph; numbered list X §3 | space |
| Fig. (unit circle: n-cubes, points, reconstruction) | B, Fig. 1 | the only figure that shows the method |
| Notation table | X §1 | 0.7 page; every symbol is defined at first use |

### §3 Bracketing and interpolation

| Block | Now | Why |
|---|---|---|
| Order 0: sign condition, properties | B | method |
| Order 1: linear model, design matrix, T^T T = 2^n I, T^+ = T^T/2^n | B (design matrix described inline) | centrepiece |
| Orthogonality sums (four equations), matrix display, face-mean form of the gradient, cost count | X §4 | intermediate algebra |
| Mean and gradient formulas, residual formula | B | used by §5 and §6 |
| Closest point: Lagrangian derivation | X §4; result and one sentence in B | derivation |
| Special cases (m = 1, m = n Newton step), normal direction | X §4 | remarks |
| Sign convention of the Julia code (column −1) | X §4 | implementation detail |
| Physical point and gradient matrix A | B (same display as ξ*) | defines the output |
| Rank-deficient case | B, shortened; full text X §4 | – |
| Fig. placeholder (hyperplane fit) | N | – |
| Acceptance rule, defaults p = 20, ε = 0.5, why ε > 0 | B | method |
| Closed-form tolerance limits for one equation | result inline in B; bounds and the proof that they are attained X §5 | derivation |
| Shape of the region for finite p; "two ways to set the limit" | X §5 | remarks |
| Cost of a generous limit (overlap, duplicate points) | B, one sentence | needed by §7.1 |
| Fig. placeholder (acceptance region) | N | – |
| Order 2: why the corners are not enough, halo stencil | B, 5 lines + `% SLOT` | results are being produced |
| Order 2: number of halo points, Newton solve, chord error κh²/8, iterated order 1 | X §6 | written before the implementation |
| §3.5 Comparison of the orders (plan only), Fig. placeholder | N; X §14 | no text existed |

### §4 Neighbour continuation

| Block | Now | Why |
|---|---|---|
| Why pieces are lost; one sweep; front | B | method |
| Periodic parameters | B, one sentence ("followed across the seam") | see inconsistency 3 |
| Three neighbourhoods and their trade-off | B, one paragraph | method |
| Evaluations per candidate (derivation) | X §7 | detail |
| When to run the check | B, 5 lines; full text X §7 | – |
| Duplicate detection | B, half a sentence; X §7 | – |
| Relation to box continuation, marching cubes, PL continuation | X §7 | not in the list of what the body keeps; 0.3 page |
| Fig. placeholder (neighbour strategies) | N | – |

### §5 Constraints

| Block | Now | Why |
|---|---|---|
| Three classes of n-cubes | B, inline | method |
| Closest feasible point, pinning, augmented formula | B | method; wording follows results.md R6 (inconsistency 1) |
| "Without pinning" explanation | B, one sentence; X §8 | – |
| Vector of constraints versus scalar minimum | B, one sentence; X §8 | – |
| Limit k_a ≤ n − m | B | – |
| Candidate rule for over-constrained n-cubes (δ_l) | X §8 | untested candidate, superseded by slot S2 |
| General handling in n dimensions | `% SLOT` | being produced |
| Fig. constraints (4 panels) | B, Fig. 2 | shows pinning and the cut |
| Ordered evaluation with the measured savings | B, one paragraph | requested |
| "Cutting the evaluation short is not equivalent" | X §8 | warning for users, not method |
| Side data | B, one paragraph | requested |
| Fig. side data (delayed oscillator) | A, Fig. A.1 | example |
| Constraint-only problems | B, one paragraph (no own subsection) | requested |

### old §6 Classic connection and Bézier rendering

| Block | Now | Why |
|---|---|---|
| Edges, triangles from 4-cycles, the three weaknesses, mention of Bézier rendering | B, §7.1, 5 sentences | requested |
| Enumeration rule of the 4-cycles, cost, higher simplices, limitations | X §9 | – |
| Bézier simplices: projector, edge tangents, control points, patch, properties | X §10 | not implemented in the Julia package |
| Fig. placeholder (classic connection, Bézier) | N | – |

### §6 Adaptive refinement (old §7)

| Block | Now | Why |
|---|---|---|
| Parent point and parent model in the child's coordinate | B, one display | needed by (b), (c) |
| (a) Corner residual: formula, blindness, two failure cases | B; expansion on the corners X §11.1 | – |
| (b) Parent–child point: formula inline, failure mode | B; projector form X §11.2 | – |
| (c) Parent–child model: Δ, η_c, meaning of the factor ¼ | B; 1D derivation X §11.3 | – |
| Safeguards with the measured errors | B | – |
| (d), (e) (plans) | N; X §14 | no text existed |
| Fig. indicators | B, Fig. 3, caption shortened | the panel titles carry (a)–(c) |
| Selection rules (three thresholds in one display) | B | – |
| Step counts 9 / 15 / 21, mesh size | X §11.4 | secondary result |
| Fig. placeholder (histograms) | N | – |
| Level balancing rule | B | – |
| Global rule L_glob, look-up through ancestors, statistics (377 vs 350 evaluations) | X §11.5 | secondary |
| Neighbour check with mixed sizes | B, 4 lines | – |
| Predictive refinement | B, new paragraph from results.md R14 | requested |
| Table of the predictive runs (8 rows) | X §11.7 | the paragraph quotes the ranges |
| Test problems, settings, error definition, sensitivity | B | – |
| Table adaptive against uniform | B, Table 1 | – |
| Discussion of the table | B | – |
| Ratio true error / indicator (1.3, median 0.44) | X §11.6 | secondary |
| Fig. adaptive mesh + cost–error curves | X §11.6 | Table 1 has the numbers; Fig. 3(c) shows the same mesh |

### §7 Reconstruction (old §8)

| Block | Now | Why |
|---|---|---|
| Points on the lowest faces (sign rule, multilinear root, exact zeros) | B | method |
| Higher faces, chains, cone | B | method |
| Fig. placeholder (face hierarchy) | N | – |
| Shared faces, mixed sizes | B | method |
| Cut at the constraint boundaries | B | method |
| Table of reconstructions | B, Table 2, without the disc row | inconsistency 2 |
| Discussion of the table, cost 0.18 s / 0.036 s, what is not represented | B | – |
| Neighbour graph on the adaptive mesh (715 / 221 / 385) | X §9 with table and `fig_neighbourgraph` | secondary |
| Fig. needle surface | X §12.1 | page budget; Table 2 carries the result (no boundary, Euler number 2) |
| Fig. branching and two equations in 3D, with text | X §12.2 | page budget; Table 2 has the cross and the sphere–plane curve |
| Old disc row, area 3.32 | X §12.3 | measured before the interior n-cubes were left unrefined |
| Periodic seam | `% SLOT` | being produced |

### §8 Implementation (old §9)

| Block | Now | Why |
|---|---|---|
| Package name, repository URL | B (new, from the README) | – |
| Storage and batched evaluation | B, one paragraph (new, from the plan comments and the README) + `% SLOT` | requested |
| Running dimension, prediction, budget, measured accuracy | B + `% SLOT` | requested |
| Fig. prediction | X §13 | the numbers are in the text |
| User interface | B, 4 lines; listing X §13 | page budget |
| Recommended settings | B, Table 3 (new) | requested |

### §9 Conclusions, Appendix

| Block | Now | Why |
|---|---|---|
| Conclusions | B, 11 lines (new; only statements and numbers that are in the paper) | the old section was a plan |
| Appendix A: side-data example (delayed oscillator) | A, text new from results.md R7 | one engineering example with ordered constraints, side data, constraint-only region, cut reconstruction |
| Old appendix A.1–A.7 (plans, six placeholders) | N; X §14 | no text existed |

---

## 3. Inconsistencies found

1. **Pinning rule.** Old §5.1 said every constraint that changes sign in an n-cube is appended to the equations; results.md R6, the README, the old caption of the constraint figure and `fitcube` say a constraint is pinned only where the unconstrained point violates it (constraint-only problems: all boundary n-cubes are pinned). The paper now follows results.md.
2. **Disc row of the reconstruction table.** Old Table 4 listed the constraint-only disc with 2 372 n-cubes and the text gave the uncut area 3.32; old §5.4 and results.md R6 give 596 n-cubes after the interior n-cubes were left unrefined. The row and the number 3.32 are out of the paper (Appendix-Extra §12.3); the area with the cut, 3.1399, is kept. The row should be re-measured.
3. **Periodic parameters.** Old §4 said a closed solution set is "followed and connected across the seam", old §8 and results.md R11 say the reconstruction does not join the two sides. §4 now says "followed"; §7.4 keeps "not joined" until slot S3 is filled.
4. **Section and table numbers** in results.md and progress_article.md refer to the old numbering (see top of this file).
5. results.md R1 calls the outside points "orange", the old caption "crosses"; the caption now names neither.

---

## 4. Recommendations and points I was unsure about

1. **There is no room left.** The five open slots will need about 1.5–2 pages together. Candidates to cut when they are filled, in the order I would take them:
   - the paragraph on predictive refinement down to 5 lines once the table in Appendix-Extra is referred to (−0.4 page);
   - indicator (b), which is not the default (−0.2);
   - the closed-form tolerance limits in §3.3 (−0.3); the progress log marks them "to be checked by the author";
   - the three-neighbourhood paragraph and the schedule paragraph of §4 merged (−0.3);
   - Appendix A as a whole to Appendix-Extra (−1.2), or Fig. 2 reduced to panels (c), (d) (−0.25, needs a new figure file).
2. **References.** Only 13 of the 26 entries are cited in the paper; the other 13 are cited in Appendix-Extra §2 only (Moore 2009, Chabert 2009, Ju 2002, Bhaniramka 2004, Doedel 1991, Dhooge 2003, Engelborghs 2002, Dankowicz 2013, Veltz 2020, Dellnitz 2001, Hsu 1987, Sommese 2005, Breiding 2018). Each costs about 3 lines; all 13 cost 1.5 pages. A reviewer may miss AUTO / MatCont / DDE-BIFTOOL and homotopy continuation. If the journal does not count references in the length, put them back.
3. **Figures.** At the widths now used (0.66–0.75 of the text width) the labels inside the PNG files are about 4–5 pt. They are too small for submission whatever the width; the figures have to be regenerated as vector graphics with larger fonts (the scripts are outside the directories I was allowed to change). Fig. 3 depends on the panel titles inside the image for (a), (b), (c).
4. **Figures taken out.** The needle surface (the only picture of a surface and of a mixed-size reconstruction) and the cost–error curves are the first to bring back if space is found. The motivating figure of §1 does not exist yet; the introduction now refers to no figure.
5. **New text that the author should check**, because it had no written predecessor in the manuscript: the storage paragraph and the interface paragraph of §8 (from the plan comments and the README), the conclusions, Appendix A (from results.md R7), Table 3, the paragraph on predictive refinement (symbol ε_p introduced for `predictivetolerance`), the lead sentence of §6.
6. **Constraints.** §5.1 now states the closest-feasible-point rule for the case that is documented (unconstrained point, then pinning). The active-set iteration of the current code is slot S2; when it is written, the sentence on k_a ≤ n − m and the one on the scalar minimum can merge into it.
7. **Repository URL.** §8 gives `https://github.com/bachrathyd/MDBM.jl` (from the README). The plan renames the repository at release; version, licence and the e-mail address of the author are still missing; the postal address ("Műegyetem rkp. 3") is marked "to confirm" in the progress log.
8. **Notation table** is in Appendix-Extra only. If a reviewer asks for it, it costs 0.7 page.
9. **User-interface listing** (8 lines, from the README) is in Appendix-Extra §13; in the paper it would cost 0.3 page.
10. The supplementary document is mentioned once (end of §1). The paper gives the repository URL but no path; the file is `paper/manuscript/extra/main_extra.pdf`. `.gitignore` of `manuscript/` ignores `main.pdf` but not `main_extra.pdf`, so the Extra PDF can be committed as it is.
11. Appendix-Extra §14 lists the open points as prose; the complete old comments are in `manuscript_todo.md` §4.

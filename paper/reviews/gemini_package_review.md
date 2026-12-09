# Gemini review of the package from the user's point of view

- Date: 2026-12-09. Reviewer: Google Gemini (web app, mode "Auto"; the mode "Deeper analysis" failed twice with an internal error).
- Input: commit `a286aaf` of branch `v1`; two text bundles (README, all documentation pages and example scripts; source, extension, tests, CI) and the repository URL.
- Conversation: https://gemini.google.com/app/162b37d48f7de3dd
- Overall mark given for ease of use: **7.5 / 10**.

The findings are listed in the reviewer's order, shortened; the last column is what was done.

## A. First impression (README)

| Finding | Assessment | Action |
|---|---|---|
| Purpose, "when to use / when not" and the sign-change warning are clear | – | – |
| `rev = "v1"` tracks a moving branch; `docs/make.jl` and CI refer to `master` / `main` | correct until the branch is merged and a tag exists | CI now also runs on `v1`; the rest follows from the merge and the release tag (author) |
| What `reconstruct` returns is explained only later | partly | `Reconstruction` docstring rewritten with a field list and an example |
| Image links `paper/figures/out/…` | the files exist in the repository (they were not in the bundle), but the links would break if `paper/` is moved out | the three figures are copied to `assets/` and linked there |
| `predictstep`, `sidedata`, `polylines` appear in lists without context | partly | docstrings have examples; tutorial section on ordered branches |

## B. Getting started and names

| Finding | Assessment | Action |
|---|---|---|
| Chain `MDBMProblem → solve! → getinterpolatedsolution / reconstruct → mdbmplot` is clean and idiomatic | – | – |
| `constraint` (problem) against `constraints` (keyword of `reconstruct`) | valid | `MDBMProblem` accepts `constraints = …` as well |
| `contour_level_f`, `contour_level_c` with underscores, all other keywords without | valid; the two names are those of v0.2 | **not changed — author's decision** |
| getter names long and uneven (`getevaluatedfunctionvalues`, …) | names of v0.2, kept on purpose | not changed |
| `smooth` also moves the points (`correct = true`), not only subdivides | documented | docstring example shows both effects |
| `axesextend!` → `extend_axes!`, `predictstep` → `estimate_next_step` | taste; names kept from v0.2 / earlier decision | not changed |
| Fields of the internal core readable through the problem (`problem.fcache`) | documented as readable in the `MDBMProblem` docstring | not changed |
| 32 exported names, some generic (`connect`, `triangulation`, `smooth`, `reconstruct`) | valid concern for `using`; the documentation uses `import … as MDBM` throughout | **not changed — author's decision** |

## C. Documentation

| Finding | Assessment | Action |
|---|---|---|
| Page order is logical; the delayed oscillator example is well placed | – | – |
| Jargon in "How it works", accuracy and adaptive pages (n-cube, simplex, facet, box-counting dimension, …) | valid | glossary added to the FAQ page |
| No concrete mesh-export snippet | valid | OBJ writer and CSV hint added to the FAQ |
| Budget can be exceeded in the first steps | valid | note added to "Expensive functions" |
| Sample of the `verbosity` output missing | minor | comment added; the page prints the output of `verbosity = 1` |
| Docstrings of `linecoordinates`, `triangulation`, `EvaluatedPoints`, `CubeOutlines`, `Reconstruction` thinner than the rest | valid | expanded (examples, see-also) |
| `Measurement` / `Double64` mentioned without example | minor | not changed |

## D. Examples read line by line

No example was found that would not run. Remarks: unused `gradients` in example 02 (now printed), wording of the `twin` remark in example 06 (corrected), example 04 is heavier than a quick demo (unchanged; it runs in a few seconds), `lines!` in the constraint tutorial relies on `using CairoMakie` (it is loaded at the top of the page).

## E. Typical mistakes

Handled according to the reviewer: function of one vector (clear error with the fix), Bool-valued function (warning), `NaN` / `Inf` (n-cubes dropped, note printed), wrong ticks (errors), empty result (note with suggestions), units (per-parameter `abstol`).
Not handled: a function that is not periodic on an axis declared periodic (cannot be detected without extra evaluations); a function that is not thread-safe (documented only).
The reviewer suspected repeated evaluations when a staged constraint returns `NaN`. Checked: 1 051 calls for 1 050 distinct points (the extra call is the type probe of the constructor) — no repetition; the misleading sentence was removed from the docstring.

## F. Source

No defect reported. Remarks: sorted key lists are rebuilt in the getters (cost only if called in a loop); `balance!` visits 3ⁿ − 1 neighbours and order 2 uses 4ⁿ points (documented limits for many parameters); `recreate` shares the caches by reference (documented).

## G. Registration

Compat bounds, tests, CI, Aqua and naming judged sufficient. To verify: licence (MIT, present), branch names in `docs/make.jl` (`master`) against the working branch (`v1`) — settled by the merge.

## H. Reviewer's priorities

Must: README image links (done), branch consistency (after merge), licence (present), naming clarifications (alias and docstrings done; `contour_level_*` open).
Should: fewer exports (open), one keyword style (open), export snippet (done), docstring completeness (done).
Nice to have: an engineering example with `f`, `c` and side data side by side (the delayed-oscillator page), lighter example 04, cached sorted keys.

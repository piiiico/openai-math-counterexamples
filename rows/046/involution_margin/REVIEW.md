# Review record: family 046 involution algebra and margin

This is a separate AI review, not a human review. Reviewer: OpenAI Codex
(`codex exec -s read-only`), run on 2026-11-29 against commit `81d10f4` of
branch `research/family046-involution-20261129`. The prompt is
`codex-review-prompt.md`, and the raw output is `logs/codex-review-raw.md`.
Each finding was checked against the code before it was acted on. The
dispositions below are by Claude (Claude Code) for Alexander Richard Towell.

## Verdict of the first pass

The reviewer found **no manuscript blocker and no first failing step**. Its
own checks:
- It re-derived the Frattini action, `d`, the coordinate form, the leading
  terms, the generation argument and the normal-subgroup equality.
- It replayed `sigma` independently in the group basis, and all 192 columns
  agreed.
- It recomputed every exact value in `PROOF.md` section 4, the least
  `J = 579`, and the signs at both grid points of every root bracket.
- It confirmed byte-identical summaries (12,284 bytes, hash `de0a3aa0...`),
  all 24 control runs, and no `assert` or floating point in verification
  logic.

It asked for packet changes before submission: 3 major and 9 minor.

## Major findings

| # | Finding | Verified | Disposition |
| --- | --- | --- | --- |
| M1 | `quotient_rank` was computed from `rank(sigma + id)` on whole blocks, not from the relators selected. So under `drop-block` it still reported 24, while the true rank is 32 (`check.py` assembly; independent likewise). | Yes. `check.py` used `3 * min_quot`, independent of the active blocks. | **Fixed** in both scripts (TASK.md revision 2). Each complement now records `rank_relators`. `quotient_rank` is the sum of `16 - r_j` over blocks, with `r_j = 0` for an inactive block. A separate `involution_quotient_rank` is the full quotient, and the check requires both to equal 24. `drop-block` now gives 32, `even-shift` 45 and `odd-complement` 42, and the two scripts agree. A test pins the `drop-block` value. |
| M2 | Brackets were reported where no root exists. `check.py` used the closed form of `G` even when the weights had changed, and the independent script returned `249999999999` when `G(1/4) < c`. | Yes, in both scripts. | **Fixed.** Both scripts now use the computed `G`. A bracket exists only when `f(0) < c <= f(1/4)`, and otherwise it is `null`. Both re-verify `f(k/s) < c <= f((k+1)/s)` after the search. A new check requires every bracket to exist. `drop-block` and `odd-complement` now report the missing roots. The pinned run is unchanged apart from the new keys. |
| M3 | The proposed `rows.tsv` sentence printed lower endpoints rounded **down** as if exact (for example `0.24496450`), and "with any positive reserves" reversed the quantifier. | Yes. For example, `t = 0.244964501` satisfies the printed bound, but `3t(1+t)(53/50)^2 < 257/250` there. | **Fixed.** `PR-BODY.md`, `README.md` and `PROOF.md` now name each endpoint as the exact root, with its `10^-12` bracket. The decimal is marked "about". The quantifier now reads "reserves chosen small enough, exactly when `G(t) > 1`". `PROOF.md` section 5 states the endpoint conventions. |

## Minor findings

| # | Finding | Verified | Disposition |
| --- | --- | --- | --- |
| m1 | Qualify "every class that `b_j = -2v` produces" with "across the three `e_j` and choices of lift". | Yes. A fixed `e_j` fixes `b_j mod 2`. | **Fixed** in `README.md`, `PR-BODY.md` and `PROOF.md` section 1. |
| m2 | The claim table merged written and computed steps. The coordinate form at `04-involution.tex:217-224` is not computed. `nu_L(g) >= w_g` is a written product argument. "Row 2" was the wrong pointer for the Frattini shadow, and the leading-term claim needs the qualifier "in the graded Frattini quotient". | Yes. | **Fixed.** The table rows are split into 6a (written) and 6b (exact), and 8a (written) and 8b (exact). Row 12 now points to row 5. `PROOF.md` section 2 gains the derivation of the coordinate form and the `nu_L(g)` argument. The qualifier is added in `README.md`, `PR-BODY.md` and `PROOF.md`. |
| m3 | Calling `G` the polynomial of "relator weights" hides the shift by one: relator bounds are `w_g + 1`. | Yes. | **Fixed.** The text now says "the weights `w_g`", and that the relator cost is `tG`. |
| m4 | `rank_Pi_pair` is taken from a Frattini rank. The freeness of the pinched sphere group is the source's van Kampen argument, which should be cited. | Yes. | **Fixed.** `03-family.tex:365-371` is cited in the `README.md` claim table, its findings and `PROOF.md`. |
| m5 | `1 - G + 1/50` was called "the full expression", but it is a strict upper bound. (I3) generalizes the paper's method, and the literal equality is specific to `49/200`. | Yes. | **Fixed** in `README.md`, `PR-BODY.md` and `PROOF.md` section 5. |
| m6 | The per-class pass rule did not require the exact set of `v` values. Dropping a form from the list would still pass. | Yes. In `check.py` the rule checked only `all(...)` over the entries present. | **Fixed** in both scripts (TASK.md revision 2). The `v` list must equal the forms other than `u`, exactly 2 of them. |
| m7 | `reproduce.sh` discarded stderr, so "cannot pass by an unrelated failure" was too absolute. | Yes. | **Fixed.** `reproduce.sh` now captures the stderr of every control run and requires it to be empty. The PR text states exactly what is required. |
| m8 | The drafts described receipts that did not yet exist (`REVIEW.md`, `verification.json`), kept the placeholders `SUMMARY_SHA256` and `OUTPUT_SHA256`, and said `build.py` passes. Also, `sha256sum -c` checks only the local copies. | Yes. The receipts were absent at the reviewed commit by design. | **Fixed.** Both receipts now exist, and the hashes are filled in. `build.py` is now listed as a step at submission. `CLAIM-ISSUE` stays as a marked placeholder until the claim issue is opened. `HANDOFF.md` says how to compare with upstream bytes. |
| m9 | "Nothing under it has been computed yet" and "the paper states every value checked here" overreach. | Yes. | **Fixed.** The text now says the destination has no supplement or checker (as of 2026-11-29), and that the exact values, `J = 579` and the endpoints are computed in the packet. |

## Points the reviewer confirmed without change

- **Controls.** Each control fails for the stated reason. Under
  `drop-block`, the Golod-Shafarevich sum itself improves. The failure is
  that `sigma = id` is no longer imposed, and the `README.md` controls table
  now says so.
- **Independence.** The two implementations differ in method (bit masks
  against sets of exponent pairs, pivot insertion against list reduction,
  binary against decimal search). They share the specification, so the
  matching hash shows agreement on that specification. M1 illustrates that
  limit. The reviewer's group-basis replay checks the translation from the
  manuscript separately. `PR-BODY.md` now states this limit.

## Second pass

Run on 2026-11-29 against commit `c49d4b4`, with the prompt
`codex-review-prompt-2.md`. The raw output is `logs/codex-review-2-raw.md`.
The reviewer again found **no manuscript blocker**. It recomputed the three
control quotient ranks (32, 45, 42) and every bracket in the baseline and
the controls from the serialized data. It confirmed byte-identical
summaries (12,746 bytes, `226d8bc9...`) and all 24 control runs.

Status of the first-pass findings:
- **Fixed:** M1, M2, M3, m2, m4, m6 and m7.
- **Fixed only in part:**
  - m1, in the wording of `PROOF.md`;
  - m3, in the proposed `rows.tsv` sentence;
  - m5, where "literal displayed form" was used for (I3);
  - m8, because `verification.json` and this section did not yet exist;
  - m9, in `LOG.md`.

  Each was verified and completed. A note on each is in the table below.

| # | Finding | Verified | Disposition |
| --- | --- | --- | --- |
| N1 (major) | `quotient_rank` took the worst selected rank over all choices, while `involution_quotient_rank` took the best full rank. Under `even-shift`, the printed pair (45, 24) is realized by no single assembly. | Yes. `check.py` used `min` of `quotient_dim` against `min` of `rank_relators`. | **Fixed** in both scripts (TASK.md revision 3). Both are now worst cases, and a new check requires `rank_relators = rank(sigma + id)` for every `(b, v)`, so the selected and full quotients agree choice by choice. The default summary bytes are unchanged. |
| N2 (major) | The independent verdict did not check that all 12 classes were processed. A one-class run printed `RESULT: holds`, and only the pinned hash in `reproduce.sh` caught it. | Yes, and `check.py` had the same gap; it was caught only by its pinned-hash check. | **Fixed** in both scripts. A new check requires that the processed `b` list equals the 12 odd classes in order, generated separately, and equals the lattice `shift_classes` as a set. Both test suites now include a one-class run that must be rejected. |
| N3 | The control diagnostics called the computed quotient dimension "the rank of `Pi_pair`". | Yes. | **Fixed.** The check text now names the Frattini rank of `L` modulo the selected relators and compares it with the geometric rank 24. The summary key `rank_Pi_pair` is kept for hash stability. |
| N4 | `visit.json` kept the reversed quantifier and decimal endpoints. | Yes. | **Fixed.** `visit.json` is the in-progress record of this visit and has not been submitted. |
| N5 | "579 is the least J for the monodromy cost" should say "for the geometric-series majorant". | Yes. | **Fixed** in `README.md`, `PROOF.md` and `PR-BODY.md`. |
| N6 | The description of the `odd-complement` control did not say which margin fails. | Yes. The identity fails, but the directly computed sum is still `< -1/125`. | **Fixed** in the `README.md` controls table. |
| m1 | `PROOF.md` said only "as `v` varies". | Yes. | **Fixed:** for each `e_j` the lifts give four classes of one parity, and the three `e_j` give 12. |
| m3 | The `rows.tsv` sentence still said "the 24 relators ... and their weights `w_g`". | Yes. | **Fixed:** the elements `g` have weights `w_g`, and their relators contribute `tG`. |
| m5 | The PR called (I3) the chain "in its literal displayed form". At `t = 24497/100000`, `B(t) > 257/250` holds but `G(t) < 102817827/10^8`, so the displayed number is specific to `49/200`. | Yes. | **Fixed:** (I3) is now "the paper's bounding method" in all three documents. The displayed number is `B(49/200)`. |
| m8 | `verification.json` was missing, and this section was a placeholder. | Yes. | **Fixed:** both now exist. |
| m9 | `LOG.md` said "Nobody has checked these steps", which the recorded search cannot establish. | Yes. | **Corrected by an appended note** in `LOG.md`. The original entry is kept. |

No third pass was run. The remaining changes are the fixes listed above,
and `reproduce.sh` checks each of them.

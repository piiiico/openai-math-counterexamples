# Scoped AI review

**Reviewer.** OpenAI Codex (`codex exec -s read-only`) ran on 2026-11-29,
from about 23:01 to 23:12 UTC, against the working tree. That tree moved
during the review: it started at commit `5c1de3c`, then took on the fixes
committed as `5694739` (source pin paths and two control records), then edits
to LOG.md and PROOF.md section 5. Codex had read-only access and could run
code. It worked from the
brief in `logs/codex-review-prompt.md`, which asked about:

- statement fidelity;
- the field code;
- both group-law models;
- the membership criterion;
- the local algebra;
- the controls;
- `reproduce.sh`;
- errors in the paper.

This is an AI review, not human peer review. The raw transcript is kept in
`logs/codex-review-raw.txt`. Its final report starts at the last line that
reads `codex`.

## Verdict

The reviewer found that the explicit Q and P satisfy Lemma `lem:orbit`, and it
found no error in the cited lines of the paper. It reproduced the following:

- `reproduce.sh` (exit 0), with byte-for-byte agreement of the two summaries
  and all ten control runs;
- the Rabin tests and the embeddings;
- the counts 4, 32, 640 and 391680;
- the membership criterion, and order 40 for Q under all four branch-point
  origins;
- rho and t modulo 5^6, and the lift norms 1068 and 2812;
- the twist isomorphism `(alpha^39)^4 = 2`.

It reported one blocker, which applied only to an earlier commit, one major
finding and eight minor ones. Each finding below was checked against the code
or text before it was acted on.

## Findings and dispositions

| Severity | Finding | Verified | Disposition |
| --- | --- | --- | --- |
| blocker (commit `5c1de3c` only) | `source/SHA256SUMS` listed bare file names while `reproduce.sh` checks from the packet directory; two control records lacked a line. | Yes, and the first `reproduce.sh` run had already failed the same way (LOG.md 23:01). | Already fixed in `5694739` before the review finished; the reviewer confirmed the working tree passes. |
| major | PROOF.md section 6 said the quadratic twist over k "is not defined over k_0". It is: `E': y^2 = X^3 + alpha X` is defined over k_0, and over k it is the quadratic twist of E (translated to `y^2 = X^3 + X`) by `d = sqrt(alpha)`, a non-square of k. Its counts are 674 over k_0 and 389572 over k, with no 5-torsion. | Yes. The counts were recomputed with galois 0.4.6 in scratch, giving 674 and 389572. `alpha` is a square in k and its square root is not. | Fixed. Section 6 now states the twist, its counts, and the narrower true statement: twisting parameters from `k_0^x` become squares in k. It is not added as a control, because h and Q are not defined for it. |
| minor | At a 2-torsion Q, `Q = -Q`. The sign logic picked +1 first, so the `branch-point` control falsely reported that `h(g_2 P) = -Q` fails. | Yes. | Fixed. The check now compares the image with the expected point. A new test asserts that these two checks pass in the `branch-point` control, while divisibility and Z(P) fail. |
| minor | After a failed prerequisite, later checks ran on stand-ins. In `twist-2s4`, an off-curve Q became `None`, which is also O. In `p-over-k0`, a dummy P with Z = 0 was used. The lift used denominator 1 when Z = 0. Some later failures, or passes, were incidental. | Yes. | Fixed. A failed prerequisite (Q on E, P exists, Z(P) != 0) now raises `NotEvaluated`. That records one failing `not evaluated: ...` line and skips the dependent checks. The Q-independent local algebra moved ahead of the Q section. The new tests cover both stopping points. |
| minor | `TASK.md` swapped c1 and c3 in the cubic. Also, the independent cubic is the main Weierstrass model rescaled by `(x, y) = (A t, A Y)`, so the two models share one change of variables. | Yes. The independent agent had already caught the index error (LOG.md 23:00). | `TASK.md` is kept as the spec the agent received. The error and the rescaling are now stated in README.md, PR-BODY.md and this file. The two programs do differ in field presentation, formulas, counting method and code. The models are closely related, not independent derivations. |
| minor | The independent parabola cross-check only tests that the proposed fourth point lies on the parabola. That point lies on it by construction. | Yes, from the reviewer's reading of `independent_check.py:750-757`. | Recorded, not changed. The independent program is left as its author wrote it. Its model and group law are verified separately: bijection, negation, `[640]R = O`, associativity, and hash agreement. |
| minor | "All pairs" in the iota multiplicativity check meant 272 exponent pairs. The four-origin check tested only nondivisibility. A test comment said only F_5 differs for the twist, but F_25 differs too (20 and 32). | Yes. | Fixed. The label now says 272 sample pairs (iota is evaluation at a root of m4, so a ring map by construction). A check that Q has order 40 under each branch-point origin was added. The test comment and the test now include F_25. |
| minor | The README called `u^4/(-5) = 1 + 2u + 2u^2 + u^3` a Z[u] identity. `check.py` typed in the binomial coefficients, and its `T^4 + 5 is Eisenstein` check was a constant Boolean. | Yes. | Fixed. The README separates the Z[u] identity from its consequence in Z[zeta]. `check.py` derives the coefficients with `math.comb` and applies one `eisenstein_at_5` function to both polynomials. Both have tests. |
| minor | `rabin_irreducible([1])` returned True; it had no positive-degree guard. | Yes. | Fixed. Only monic polynomials of positive degree pass. Tests cover degree 0 and a non-monic input. |
| minor | The README's "no finite computation decides it" goes beyond the evidence. The formula for h needs `Y != 0`. REVIEW.md and verification.json were not yet present. | Yes. | Fixed. The README now says the packet checks only the finite lemma, and it states the domain of h. REVIEW.md (this file) and verification.json were added. |

None of these changes alters the canonical summary. Its SHA-256 is still
`9d83cda81d41eaba850b08a75793e4260db33d9ffc20506b6e80cef63d968732`. The
control records in `logs/controls/` were regenerated.

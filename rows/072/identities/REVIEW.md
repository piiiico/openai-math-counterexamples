# AI review record (not human review)

One read-only OpenAI Codex review (`codex exec -s read-only`, Codex CLI
0.172.0) was started on 2026-11-30 at about 03:27 UTC, on the uncommitted
first draft of the packet (44 items, before any commit on the branch), with
the prompt in `logs/codex-review-prompt.md`. The raw log is
`logs/codex-review-raw.txt`, with local paths made packet-relative and the
account name replaced by `<user>`. README.md, REVIEW.md, verification.json and
the handoff texts did not exist yet when it ran, and the independent
implementation was excluded from its scope. Claude checked each finding
against the code and the TeX before acting on it. This is AI review, not
human peer review.

Codex compared all 44 checked items and all 16 exclusions with the pinned TeX,
replayed the tests and the six controls, and found **no mathematical error in
the paper's displayed identities**. Its findings concern the packet.

| # | Codex finding | Verified? | Disposition |
| --- | --- | --- | --- |
| 1 [high] | Fourteen ledger locations in sections 03 and 06 lie beyond the ends of the files (03 has 149 lines, 06 has 54). | Yes. The line numbers were read from a concatenated listing of 02+03 and 05+06, so they were offset by 126 and 118. No statement was affected. | Fixed in `tools/make_ledger.py`, `check.py`, `independent/TASK.md` (UPDATE 1, item 1) and README. The generator now refuses any location outside the pinned file, and a unit test checks every location. |
| 2 [high] | B03 accepted b_eps + 100 (it inspected a separately returned factor) and the frequency -3 pi/2 (it tested om <= pi/2, not abs(om) <= pi/2). | Yes, both reproduced. | Fixed. B03 now evaluates b_eps itself on the sides, the top and the bottom, derives the bottom factor and the coefficient at i/2 from b_eps, and requires abs(om) <= pi/2. Both mutations are unit tests and are rejected. The independent B03 was tightened the same way (UPDATE 1, item 3). |
| 3 [medium] | The ledger said the minimum of dx/dtheta on the arc is about 0.49, but P04 itself records 4/9 at r = 1/2, theta = pi. | Yes. The estimate was wrong. | Removed. The ledger now records only the exact value 4/9 and says no minimum is certified. |
| 4 [medium] | The global convention beta in [1/4, 1] is applied to F01, which uses beta < b < 1/4 after the contradiction; F01 did not form epsilon = 1/4 - b. M03, P05 and E02 dropped local hypotheses. | Yes. | Fixed. The convention is scoped to the contradiction argument, and F01 states its own hypotheses. F01 now computes the image of (0, 1/4) under b -> 1/4 - b. M03 (abs F >= 1/4 on abs m >= 1/2), P05 (abs(x - u_j) <= v) and E02 (z != i) now carry their qualifications. |
| 5 [medium] | Several checks reduce to definitions or unsigned rearrangements: v in D01, rho = 2^beta in L03, the quarter radius in E06, and the rectangle and containment slacks in E06 and T04, whose signs were not tested. T04's limit should come from the integrals. | Yes. | D01 now propagates the operator weights: it composes L = (A_a + A_b)/2 with itself n times and compares the weighted result with weight v on the grid. E06 and T04 encode the ordered hypotheses as nonnegative slack parameters and check that each slack is a ratio of polynomials with nonnegative coefficients (`posy_nonneg`). T04's limit uses the computed integrals. The L03 and E06 definitional steps are kept but labelled as definitional in the code and the ledger. |
| 6 [medium] | B01 read only selected coefficients (it accepted J + b); A01 used a blacklist of free symbols. | Yes, the B01 mutation reproduced. J02 also catches it. | Fixed. B01 compares the whole polynomial with the completed square, and the mutation is a unit test. A01 requires the free symbols of the J02 polynomial to lie in {a, b, k}. |
| 7 [medium] | The runner accepted any truthy result (a bare Symbol gave `holds`), and a control test could pass on a crash. | Yes, reproduced in memory. No current item was affected. | Fixed. A verdict must be a Python or sympy boolean; anything else fails with a `non-boolean` note, and exceptions are reported by name. The control test rejects any output with `raised` or `non-boolean`. Unit tests cover both. |
| 8 [medium] | The ledger generator stamped every result `holds` after comparing ids only. | Yes. | Fixed. `tools/make_ledger.py` takes each result from a checker run and validates every location against the pinned files. A unit test checks the ids, the results and the locations. |
| 9 [low] | Overstated descriptions: J02 omits the k^2 factor; C02's pole remark is not computed; C03 enters abs(F - xi) = y abs(F')/k by hand and its last two checks are one cube identity; PROOF.md promised extensions it does not give (L01, L03, E05). | Yes. | Fixed in the ledger and PROOF.md: J02 says "k^2 times", C02 and C03 separate the computed parts from the written remarks, and the opening of PROOF.md names the items it extends and those it does not. The README limitations list L01, L03 and E05. |
| 10 [low] | All six controls have genuine mathematical meaning. `barrier-cos-pi` breaks harmonicity and the printed side vanishing, but it is not a counterexample to b_eps <= u. | Yes. | The README table and `independent/TASK.md` now say so. |
| 11 [low] | Cheap algebra remains inside broad exclusions: the squeeze n/log(1/(1-r)) -> 1/log 2, the polar integral 2 pi/c, the closedness of the angle form, and c_F (V(z)/k)^3 = (V(R_F(z))/k)^3. N10 called the index count "not an identity". | Yes. | Added D02 (squeeze), E07 (2 pi/c) and C04 (closed angle form) to both implementations (UPDATE 1, item 2). The c_F cancellation is the definition of c_F cubed, so it is not added. N10's reason now says the proof is topological and unchecked, and that C04 covers only the closedness. |

After these changes both implementations print the same canonical summary
(47 verdicts, SHA-256 `9941cead9e9d022fbac542abbf99a227b29cd160336c85df5d324e609dcbba15`), the unit tests
pass in both modes, and every control fails on the same items in both
implementations. The fixes were not re-reviewed by Codex.

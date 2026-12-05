# AI review record (OpenAI Codex), row 195

This is an **AI review**, not a human review.

One complete read-only OpenAI Codex session (OpenAI Codex CLI 0.173.0,
configured model `gpt-6.2-sol`, reasoning effort xhigh, sandbox
`read-only`, run from the worktree root) reviewed the packet on 2026-12-05,
after `reproduce.sh` had passed:

    codex exec -s read-only -o <answer file> "<logs/codex-review-prompt.md>" < /dev/null

The prompt is `logs/codex-review-prompt.md`. The `-o` answer file held one
line linking to a review file that the same session wrote under `/tmp`;
`logs/codex-review-answer.txt` records both, the review verbatim (two
header lines, marked with `#`, are ours). The session log is not included
and was not read. Codex found that the Chern arithmetic and the obstruction
algebra agree with the source under the stated geometric inputs, reran the
controls of both implementations in both modes, and confirmed that the two
canonical blocks are byte-identical with SHA-256
`cf3fb197b7e5f67275ae190210fbcd850710a4c662a87acd07b968fce3fc87bb`. It
found no incorrect printed number. It made 18 findings (0 blocking, 16
minor, 2 nits), on dependencies, premises and scope, one weakness in how
`check.py` used the polarization, prior work that we had not credited, and
wording. Each was checked against the source, the code or the cited pages
before acting. None changed a verdict, a value line or the summary hash.

| # | severity | finding | verified? | disposition |
| --- | --- | --- | --- | --- |
| 1 | minor | in `check.py`, H04, P01, P02 and A03 used a separately supplied -K_B/n for H, not the divisor 3J - E built in H01, so breaking T_6 failed H01 alone | yes. We reproduced it: dropping e_4 from T_6 failed only B02 and H01 | fixed. New `h_formal()` and `h_class()` build H = 3J - E once; H01 checks it, H^2 is d times its square, P02 tests K_X against it by proportionality, A03 pairs it with the C01 class. The same mutation now fails H01, H04, P01, P02, A03 and A05; a unit test (`test_polarization_items_use_the_H01_divisor`) enforces this |
| 2 | minor | K01, C01, C04 and H01 print geometric claims beyond what is executed (the extension degree and local maps; the first equivalence of C01; c_2 = e_c and the stratum covers; div(y_a) = J_a - J needs y_a^n = l_a/l_6 and pullback of principal divisors); "the checks are complete" in PROOF.md is too broad | yes | fixed. Ledger rows have a new `scope` field (K01, C01, C04, H01, H02, H03, B05, O09) saying which part is executed. PROOF.md section 1 limits completeness to the formal computations |
| 3 | minor | H02's printed claim includes T_a.e_i = 0 for p_i off line a, which `check.py` did not compare item by item; cite B05 for the no-common-point claim | yes. The independent checker made these comparisons; `check.py` counted lines only | fixed. H02 now checks every component of T_a against e_i; its verified form and premises cite B05 |
| 4 | minor | base and cover rows need explicit premises and dependencies (adjunction for rationality, parity additivity, row dependencies, n prime and mu_n for K01, the SNC node list for K02); B05's frame is a verification route | yes | fixed. Ledger rows have a new `depends_on` field. B01, B02, K01, K02 and B05 premises now name these inputs |
| 5 | minor | surface rows need dependencies (C01 on B01/B06, C03 on adjunction, e_c(point) = 1 and distinct nodes, H04 on H01 and C05, P02 on H01); P02 should say K_X ~_Q (n - 2)H, which implies the printed K_X == 5H | yes | fixed through `depends_on`, the C03 and P02 premises, and P02's verified form. README's finding uses the same wording |
| 6 | minor | O01 to O05 also use additivity of ch, the plane class with square one, positive rank; O03's lower bound needs rk G >= 1, r > 0, h > 0, and its equalities do not show termination; distinguish the plane class from the scalar h = H^2 | yes | fixed in the premises of O01 to O04 (the plane class is now written eta) and O03 |
| 7 | minor | O06 declared every Gram entry positive, which is narrower than needed; add the full first difference (c_1^2 - 2u ch_2)/(u^2 h); O08 compared only the weighted c_1; state rk f_*G_i = u_i h, r > 0 and the O10 assumptions | yes | fixed. O06 now uses unrestricted real symbols except u, h > 0 and checks that the middle term minus the last two terms of eq:RR-variance equals (c_1^2 - 2u ch_2)/(u^2 h). O08 also checks the weighted ch_2. The O08 and O10 premises state the ranks, weights and shared bound |
| 8 | minor | O09's use as a bound needs w_i >= 0; say which parts are executed and which written; limit sharpness to the uniform bound | yes | fixed in O09's premises and scope, and in PROOF.md section 4 |
| 9 | minor | A01 to A05 should name Chern-Gauss-Bonnet on B, e(P^1) = 2 and additivity of e_c, their dependencies, and that A04's factorization proves the sign without Miyaoka-Yau | yes | fixed in the A-item premises and `depends_on` |
| 10 | minor | A03 printed 4802 and 4459 in `check.py` without comparing them directly; the divisibility argument extends to even n | yes | fixed. A03 compares with 4802 and 4459. PROOF.md section 5 now covers every positive integer n; the executed range stays odd n < 200 |
| 11 | minor | the threshold n >= 7 (A05) is already in Anghel's Table 4 and Corollary 9.3, the AI Proved What? episode and mathvis.net, which also has the n = 5 equality; credit them and phrase A05 as the least prime detected by this strict inequality | yes. We read Anghel arXiv:2610.30027v1 Table 4 and the proof of Corollary 9.3 ("n^2 - 10 > 30 if and only if n >= 7"), the episode ("7 is the smallest exponent in this family that works") and the mathvis.net article (holds at n = 3, 5, fails first at 7; n = 5 gives K^2 = 3c_2) | fixed. README, PR-BODY.md, HANDOFF.md, A04 and A05 credit these sources and describe A05 as a re-derivation, not a new observation. A05's statement now says "this strict inequality" |
| 12 | minor | "no valid-but-loose bound" is too blanket: O02's expression is at least b(N - b) for sum n_j = aN + b, and O09's variance is at most (B - mbar)(mbar - A); neither improves the constant 6 | yes. The O02 minimum follows by filling the lowest layers first (written out in PROOF.md section 4); the O09 bound is Bhatia-Davis | fixed. README's finding now says no checked printed number is wrong, the uniform constants are sharp, and names both parameter-dependent refinements |
| 13 | minor | keep the independence claim at the implementation level; only `check.py` checks the source fragments at run time; separate authorship is reported provenance | yes | fixed in README's method section |
| 14 | minor | the `check.py` exponent-five control failed P01 at 625 != 1715 before the strict inequality | yes | fixed. P01 now tests K^2 - 2c_2 > 6H^2 first; the log shows `1875 <= 3750 = 6H^2 at n = 5`. The control logs of `check.py` were regenerated (diagnostic lines only changed) |
| 15 | nit | `full-ramification` changes the coefficient in the canonical formula, not the cover | yes | fixed in the README, PR-BODY.md and HANDOFF.md descriptions. The control name is kept, since `independent/TASK.md` and both programs use it |
| 16 | nit | link the Comparator configuration and both scope-note pins; `exponent_seven` is a closed integer computation; say the packet supplies the geometric inputs of the paper steps | yes. `SurfaceConeCandidateSupport.json` (blob `760584b`) names `OAI.AlgebraicGeometry.SurfaceCones.CandidateRing` | fixed in README's prior work and PR-BODY.md |
| 17 | minor | the expositions contain more than we said (mathvis.net reports exact arithmetic and a checked figure; Anghel Section 10 gives a written proof of the obstruction); qualify "none publishes an executable check" and describe the packet as prepared, not published | yes, from the pages read on 2026-12-05. The Open Mathematics Courses unit did not show a worked derivation of H^2 or of the gap on the page we read; we describe only its stated authorship | fixed. README now describes Anghel's survey (written proof, AI use disclosed), mathvis.net's reported checks, and says "we found no published executable ledger of these calculations in these sources". "What this adds" is qualified "once published" |
| 18 | minor | `verification.json` was cited but absent | yes; it was written after the review run | fixed. `verification.json` is in the packet |

## What the review did not change

- No verdict, value line or the summary hash changed. `output.txt`,
  `independent/output.txt` and `independent/independent_check.py` are
  byte-identical to their state at review time.
- `check.py`, `test_check.py`, `identities.json` (through
  `tools/make_identities.py`), README.md, PROOF.md, PR-BODY.md and
  HANDOFF.md changed, as listed above. The `check.py` control logs were
  regenerated; the independent ones are unchanged.
- After these changes, `reproduce.sh` passed again (37 s with `JOBS=4`),
  with 16 unit tests in both modes and 28 control runs.

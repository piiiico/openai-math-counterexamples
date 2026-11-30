# AI review record (not human review)

One read-only OpenAI Codex review (`codex exec -s read-only`, Codex CLI
0.172.0) was run on 2026-11-30 at about 02:10-02:40 UTC, on the uncommitted
packet at workspace base `53c0a6c`, with the prompt in
`logs/codex-review-prompt.md`. The raw log is `logs/codex-review-raw.txt`,
with local paths made packet-relative (`<worktree>`, `<home>`). When it ran,
`REVIEW.md`, `verification.json`, the handoff files and the independent
implementation did not exist yet. Claude checked each finding against the
code and the TeX before acting on it. This is AI review, not human peer
review.

Codex found **no error in the paper**. In its words, "Proposition 3.1's
filtration factors, twisted bidegrees, and range are correct as printed",
and the A07 certificate "is valid for every printed parameter". It
reproduced the pinned summary hash and ran the 17 unit tests under
`python -O`.

| # | Codex finding | Verified? | Disposition |
| --- | --- | --- | --- |
| 1 [high] | Under `s-conjugate`, A^{-1}B is hyperbolic. Its eigenvalues are not 24th roots of unity, so `nodes()` silently dropped that pair. B02 and B03 then reported `holds` on four nodes, and `min_common_b` printed 6. | Yes. | Fixed. `nodes_complete()` requires two computed nodes for every pair. B02 checks (M^{-1}N)^b = I for every pair, which covers both eigenvalues. `min_common_b` uses the matrix powers and prints `none` here. `node_lambda_orders` prints `incomplete`. Under `s-conjugate`, B02 and B03 now fail. A unit test pins this. The independent implementation had the same gap and was asked to fix it (TASK.md UPDATE 1, NOTES.md). |
| 2 [medium] | A07 tested only the first coordinate of the last factor. In memory, setting the other coordinate to -1 still passed. A07 and X03 used the printed rows, and `range_thresholds` ignored the parameters, so X03 missed `twist-P-n`. The certificate did not use the active range hypothesis. | Yes. | Fixed. A07, X03 and `range_thresholds` use the factors of W derived from the active b, graphs and twist (A06 shows that these equal the printed rows). A07 tests every coordinate. The slack in the certificate is the active hypothesis. A unit test pins the last-row reproducer. X03 now also fails under `twist-P-n` and `drop-gamma-B`. |
| 3 [medium] | F05's ledger put |g|^{2/m} on the limit H'; the paper puts it on H'_m, and the limit satisfies H' = T^*HT a.e. The code had neither g nor m. | Yes. | Fixed. The ledger now has H'_m and cites the frame law 04:102-105. F05 now derives the scalar |gamma|^2 from a local root gamma^m = g, with (|gamma|^2)^m = |g|^2, for m = 1..8. The limit statement is left to N05. |
| 4 [medium] | O02's isometry check never used the source weight u_e. | Yes. | Fixed. O02 now sets source squared norm = target squared norm and solves the w wbar coefficient for u_e. The ledger says that the log identity uses positive weights. |
| 5 [medium] | A09 claimed every m dividing 24 but omitted 24. The test `len(roots)**2 == m*m` added nothing, and the sampled bidegrees were not listed. | Yes. | Fixed. m = 24 is included. The test now counts distinct ordered pairs of roots, and the ledger lists the bidegrees. |
| 6 [low] | A04 counted the printed list, not the recursion. A08 sets the Veronese exponent by hand. L02 mostly reads back its inputs, and its statement lacked "on D". L06 never applied the quotient map. | Yes. | A04 now counts `filtration()`. L06 now applies Sym^r(rho2) (e -> h, f -> d): every monomial containing k maps to 0, and e^r maps to h^r. The ledger marks A08's Veronese exponent as an input and L02 as close to bookkeeping, and adds "on D". |
| 7 [low] | PROOF.md's sign rule ("the larger of p^2 and 2q^2") was worded wrongly. The code is right. | Yes. | PROOF.md now says "the term with the larger absolute value". |
| 8 [low] | Scope notes: M05's citation should reach 02:50. F03 omitted the pure cubic jets. F04 is rank two. O01's u_delta is smooth and positive. O03 is a specialization at b = 24, and its second mass computation repeated the first. O04's support claim is conditional. | Yes. | M05 cites 02:47-50. F03 now includes z^3 and zbar^3. O03 is symbolic in b, derives i dz^dzbar = 2 dx dy from dz = dx + i dy, and then specializes exactly to 48 pi (the repeated integral is gone). `mass_over_pi` is now computed, not printed from 2b. The ledger records the scopes of F04, O01 and O04. |
| 9 [low] | All five controls are meaningful, but the "something failed" unit test would accept finding 1. | Yes. | Added unit tests for the witnesses: (A^{-1}B)^12 = -I under `b-12`; incomplete nodes and `none` under `s-conjugate`; 2 nodes under `drop-gamma-B`; the coordinate -1 at (m, n, j) = (2, 6, 0) under `range-n-ge-3m`; and exponent n + 1 under `twist-P-n`. |

The normal-run summary hash did not change through these fixes. It stays
`4f395268c4716c0ed2200832a6a272f896e02c211ca60ed4201deb833a58aaff`. Only
the control outputs changed.

## Notes from the independent implementation (Claude, not Codex)

The separate Claude agent that wrote `independent/independent_check.py`
raised two reading points. Neither is an error in the paper:

- The signs of the determinants in L04 to L06 depend on the basis order,
  which the paper does not state. With the columns swapped, the L05
  determinant is -1/h instead of 1/h. Only "a unit" matters to the
  argument. The ledger states the order used: rows (kf, ke) in the basis
  (ke, k^2).
- In F04, the dual curvature quadratic at xi equals minus the original
  quadratic at conj(xi), not at xi. The ledger now says so.

Transcript note (coordinator, 2026-11-30): the local account name in the `ls` output of `logs/codex-review-raw.txt` was replaced by `<user>`, as the paths were already replaced by `<worktree>` and `<home>`. Nothing else in the transcript was changed.

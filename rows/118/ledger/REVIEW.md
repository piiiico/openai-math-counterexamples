# AI review record (OpenAI Codex), family 118 ledger

This is an **AI review**, not human review. One OpenAI Codex run
(`codex exec -s read-only`, Codex CLI 0.172.0, reasoning effort high) read
the packet on 2026-11-30 with the prompt in `logs/codex-review-prompt.md`.
Its transcript, with local paths made packet-relative, is
`logs/codex-review-raw.txt`. Each finding below was checked against the code
before acting on it.

Codex's overall verdict: the 960K threshold is correct, and it found no
false arithmetic in the cited TeX. It replayed both programs, all 16 unit
tests in both modes and all 20 control runs, all matching the committed
logs.

| # | Finding (Codex label) | Verified? | Disposition |
|---|---|---|---|
| 1 | [major] `reproduce.sh` ran `sha256sum -c source/SHA256SUMS` from the packet root, but the manifest names files relative to `source/`, so the script exited 1 | Yes, reproduced | Fixed: `(cd source && sha256sum -c SHA256SUMS)`. |
| 2 | [major] E03/E04 prove only the lemma's second sentence (zero primary score iff table pattern), not the first (sizes in (1/6, 1)); PROOF.md, PR-BODY.md and HANDOFF.md overstated this | Yes | Fixed the wording: PROOF.md section 2 now says E03/E04 prove the zero-score clause and that the size sentence follows from E06 and the coordinate bounds; README, PR-BODY and HANDOFF say "zero-score clause". |
| 3 | [minor] G04 hard-coded g <= 1/32 | Yes | Fixed: G04 now certifies 1/10 - 1/(25*16Y) > 0 for Y = (R+1)^m >= 2. |
| 4 | [minor] G07 bounded only H_max, not each H_{e,j} | Yes | Fixed: G07 now certifies 0 <= H_{e,j} <= H_max with j = R - a and (R+1)^(m-1) = X Z. |
| 5 | [note] C01's J_v = dR deg(v) check repeats the definition | Yes | Kept, and the ledger's verified_form now says it is transcribed, not derived. The other inventory comparisons use separately assembled counts. |
| 6 | [minor] T02's statement needs i < N | Yes | Fixed in identities.json (the code already had the restriction). |
| 7 | [minor] S06 did not check dn - n(d - 6K) = 6Kn (eq. sound-residual-plus) | Yes | Added to S06. |
| 8 | [minor] K04 in check.py computed alpha as n - tau, so its two comparisons were equivalent | Yes | Fixed: check.py now finds alpha by its own independent-set search. |
| 9 | [minor] `positive_rational` expanded before checking the denominator, so it certified (x^2+x)/x > 0 at x >= 0 although it is undefined at 0 | Yes, reproduced | Fixed: every denominator occurring in the expression as written must now have a certified strict sign, and `nonneg_poly` returns False for coefficients containing symbols outside the box. A unit test records the reproducer. No verdict changed (all original denominators are nonzero under their hypotheses, as Codex also found). The independent implementation shares the limitation; we did not edit it, and the same reasoning shows none of its verdicts is affected. |
| 10 | [note] X01, G03, S07, K02 arithmetic is right; the factor of 2 applies to the rho-dependent term, not to the two maxima for every rho | Yes | README and PR-BODY now say 120K/rho is twice the 60K/rho the last step needs, and that the maxima need not differ by 2 for other rho. |
| 11 | [minor] Describe X01 neutrally as a clarification: the row quotes one of the two prescribed bounds and never claims it is tight; both programs hard-code the row's 72 | Yes | Reworded README, PR-BODY, HANDOFF and the X01 ledger entry. The hard-coded 72 is the row value pinned at destination `e1686e6`, as the ledger now says. The verdict label stays `corrected` (the brief's fixed vocabulary), scoped to the row text. |
| 12 | [note] Under `K-without-c-plus-one`, check.py's K02 accepted 0 = 960 * 0 | Yes | K02 now also requires d_min to be a natural number, matching the independent checker; the control log was regenerated. |
| 13 | [note] Under `mu-scale-ten`, E06 rejects the printed formula although the 1/30 bound still holds; N02 rejects nu D_size = D_geom | Yes | Recorded; the decisive failure is E07's ratio 1 + 3/(1000 Q_n) > 1. No change. |
| 14 | [minor] Spacing children at 5j instead of 4j passed check.py with the pinned hash, because G09 tested only gap >= 3 lambda | Yes, reproduced | Fixed: G09 now requires sibling gaps exactly 3 lambda_ell and the last child to end exactly (4D_*+1) lambda_ell past its parent's left endpoint. A unit test runs the 5j mutation and expects G09 to fail. |
| 15 | [note] The independent checker is genuinely independent on several items, but shares the certificate principle and a similar tree builder, and its T04 rechecks its own selection predicate | Yes | Recorded as a limitation; no change. Hash agreement establishes agreement on the recorded outputs only. |
| 16 | [minor] PR-BODY line 1 should say LP/OPT are infeasible at this scale (the instances are finite); the Lean wording went beyond the comparator, which accepts `main_results` (the final conclusions) | Yes | Reworded PR-BODY, README and the NC01 ledger entry. |
| 17 | [minor] REVIEW.md and verification.json were absent at review time | Yes (they were written after the review) | Both are now present. |

All fixes keep the canonical summary unchanged (no verdict or value line
changed), so the pinned hash and both outputs are as before.

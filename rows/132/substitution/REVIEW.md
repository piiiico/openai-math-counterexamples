# Review record

This is a separate AI review, not a human review.

- **Reviewer:** OpenAI Codex (codex-cli 0.172.0, model `gpt-6.2-astra`,
  session `01a228d2-194b-7cd1-96cf-d606cd88b853`). It ran read-only on
  2026-11-29 with the following command:

  `codex exec -s read-only --skip-git-repo-check -C <packet> "Read the file codex-review-prompt.md ..." < /dev/null`
- **Prompt:** `codex-review-prompt.md`.
- **Output:** `logs/codex-review-1.md`, kept verbatim.
- **Reviewed state:** commit `b27e679`, which contained `PROOF.md`,
  `check.py`, `independent/` and `source/`. `README.md`, `REVIEW.md` and
  `reproduce.sh` were written while the review ran. The reviewer reported
  them as absent, which was correct at that time.

**Verdict:** no blocker. The reviewer confirmed the following:

- Lemma A satisfies the step `02:60-80` and its joint reuse.
- The dyadic arguments hold.
- The exception ranges hold: the largest failure of `t^2 <= 4M` is 56, and
  the label-range failures are exactly `81..289`.
- The smallest-instance numbers are correct.
- The recurrence propagates upper bounds.
- The two digests match.
- All controls reject.
- There is no floating point, and no verification depends on `assert`.

Claude checked every finding against the source and the code before acting
on it.

| # | Severity | Finding | Verified? | Disposition |
| --- | --- | --- | --- | --- |
| 1 | major | `PROOF.md` §5 said the smallest instance "does not separate the measures". Only the certified lower bound, `13123/84681`, is below 1. | Yes: `86100003/23571^2 = 13123/84681`. | Reworded in `PROOF.md` §5 and `README.md` finding 6: the estimates do not show a separation, and the true ratio is unknown. |
| 2 | minor | Lemma A stops supplying the strict statement of `01:28-32` first. The recurrence needs only `#T <= t`. So `t = h + 1`, and `t = 16` for `M <= 127`, still give the coefficient `t S'_0`. The controls reject the literal lemma, not the recurrence. | Yes: the contribution is `#T S'_0` (`02:77-80`), and `h = 15` exactly for `91 <= M <= 127`. | `PROOF.md` §1 (S3) and §3 now separate the literal lemma from what the step needs. They record that `t = h + 1` works with `02:76-77` reworded, and that `t = 16` fails first at `02:77-80` only for `M >= 128`. Added a `check.py` line for both ranges. The verdict on `t = h + 2` is unchanged. |
| 3 | minor | For `M-9-pow-d` at `d = 1`, `03:55-56` fails first (`t^2 = 100 > 36`). The epsilon argument should use `r >= 3^d` under either rule. | Yes. | `PROOF.md` §3 corrected. |
| 4 | minor | Evaluator: `f(0)` was vacuous because empty copies were skipped. A block in a nonexistent copy was accepted. The toy disjointness test did not check individual sizes or bounds. The gate test took its position from the evaluator's own `label`, so a constant label passed. A comment said "single extra one". | Yes: we reproduced the constant-label pass before the fix. | `Construction.f` now evaluates every copy, using the computed `P_{d,1}(0)` for empty ones, and rejects out-of-range coordinates. Block sizes and bounds are checked. The gate checks use hand-derived edges `a(1,5) = 3` (`M = 3`) and `a(1,4097) = 13` (`M = 81`), with a non-gate child as contrast. New tests cover the constant label, the out-of-range coordinate and the zero value of an empty copy. |
| 5 | minor | The random proof is not the only use of 16, since `03:56` is another. The introduction row should run to line 77, and lines 94-108 summarise the labels. | Yes. | `PROOF.md` (S1) corrected. Interface rows `00:74-77` and `00:94-108` added (23 rows). |
| 6 | minor | `REVIEW.md`, `README.md` and `reproduce.sh` were absent. `t_rule` was hard-coded during the controls. | Yes. The files were being written. | The files now exist. `t_rule` follows the control (`16`, `h+1`), and a test covers this. The default summary and its hash are unchanged. |
| 7 | nit | The ceiling equivalence needs `c >= 1`. | Yes. | `PROOF.md` Lemma 2 now says `c >= 1`. |

None of the fixes changed the canonical summary: its SHA-256 is still
`54c3f8b5...`, and it still agrees with the independent implementation.

## Follow-up review of the fixes

The same reviewer ran a second read-only pass on 2026-11-29, on commit
`6b22e2d` plus uncommitted wording edits. The session was `01a228da-c08c-75a1-9654-c09891582081`, the
prompt was `codex-review-prompt-2.md`, and the output is kept verbatim in
`logs/codex-review-2.md`.

**Verdict:** no blocker. The reviewer confirmed all seven earlier
dispositions. It also checked by hand that `a(1,5) = 3`, that
`a(1,4097) = 13`, that both edges exist, and that `h = 15` holds exactly
for `91 <= M <= 127`. All 42 tests passed and all ten controls rejected.
Five new minor findings followed. Each was verified and addressed:

| # | Finding | Disposition |
| --- | --- | --- |
| 8 | The thresholds `M = 91` and `M = 128` mark where Lemma A stops covering a step, not where the recurrence fails. The `M = 5` witness lies outside the range `M >= 81`. | `PROOF.md` §3, `README.md` finding 4 and `PR-BODY.md` now say "unsupported, not false". They describe the witness as sharpness of Lemma A outside the admissible range. |
| 9 | "Only numeric use of 16" needs the qualifier that the random proof has been dropped. The PR list omitted the `d = 1`, `M = 9` failure at `03:55-56`. | The qualifier was already in `README.md` (an edit made during the review) and is now in `PR-BODY.md`. The `M = 9` case was added to `PR-BODY.md`. |
| 10 | The `s(f)` bound also uses `lem:base`. The PR said "two gate edges at `M = 81`", but there is one edge at each of `M = 3` and `M = 81`. | `README.md` and `PR-BODY.md` now name `lem:base` and describe the gate edges correctly. |
| 11 | The printed scan line hard-coded `(h+2)^2` under the controls. | The line now prints `t = {t_rule}: t^2 <= 4M`. `output.txt` was regenerated. The summary hash is unchanged. |
| 12 | `Construction.f` allocated one set per copy. That is infeasible at `M = 9^10`. | `f` now groups only the occupied copies, and reads the cached `P_{d,1}(0)` once if any copy is empty. The existing test of the zero value of an empty copy still covers this path. |

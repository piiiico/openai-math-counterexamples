# Scoped AI review

**Reviewer.** OpenAI Codex (`codex exec -s read-only`) ran on 2026-11-29 at
about 19:20 to 19:24 UTC against commit `37d4cbc` of this packet. It had
read-only access and could run code. It worked from a review brief that
listed statement fidelity, the PROOF.md lemmas, exactness, the controls,
independence and claims language. This is an AI review, not human peer
review. The raw report is kept verbatim in `logs/codex-review-raw.txt`.

## Verdict

The reviewer found no mathematical blocker for the pinned m = 13
certificate. It reproduced the following independently:

- the full replay, with matching outputs and hash;
- every control rejecting in both implementations;
- that the threshold inequality fails at h = 3652 and holds at h = 3653;
- floor(10^12 ρ(M)) = 993316764030, by rational Collatz-Wielandt bounds from
  a positive vector.

It asked for the checker and replay findings to be fixed before submission.
Each finding below was checked against the code before it was acted on.

## Findings and dispositions

| Severity | Finding | Verified | Disposition |
| --- | --- | --- | --- |
| major | `check.py`'s spread check rebuilt the counts from the block formula and never read the table, so a table with one D_0 vertex moved still passed. | Yes. `types_data` looped over `(k*x+i) % V` and ignored `cls_a` and `cls_b`. | Fixed. The spread and the totals a_m and b_m are now read class by class from the table actually checked. `types_data` accepts an explicit table, and a new test moves one D_0 vertex from class 1 to class 0. Exactly the spread check then fails. |
| major | `reproduce.sh` accepted any exit 1 with `RESULT: fails`. An internal error in the independent checker would have counted as a passing control. The README control table also described only `check.py`. | Yes. The independent checker catches exceptions and prints `FAIL: internal error` and `RESULT: fails`. | Fixed. The exact stdout of all ten control runs is committed in `logs/controls/`. `reproduce.sh` now requires each run, in both modes, to match its record byte for byte and to contain no internal error. The README table has a column for each implementation. |
| minor | Standalone `check.py` did not check that t ↦ tbar is fixed-point free. The decay rows only see successor classes, so a `partner` with fixed points would pass. | Yes. Only the unit test checked it. | Fixed. The driver now checks over all 16520 letters that it is a fixed-point-free involution pairing the extras with seven distinct points. |
| minor | PROOF.md credited both implementations with the m ≤ 20000 range check, and the README and PR body said "every m ≥ 13" without the congruence. Exact cutoffs were wanted. | Yes. The independent checker stops at the first m. | Fixed. The range check is credited to `check.py`, the congruence m ≡ 1 (mod 4) is stated, and the exact cutoffs 594461/65149 and 462364/65149 are given. |
| minor | "Within 6.2 · 10^-4" rounded the gap λ - ρ down. The gap is 6.2044 · 10^-4. | Yes. | Fixed. The text now says "about 6.2 · 10^-4 (λ - ρ < 6.21 · 10^-4)". |
| minor | The README cited a REVIEW.md that the reviewed commit did not contain. | Yes. | Fixed. This file. |

No finding changed a mathematical value, the canonical summary or its hash
(`1dbf3f35...e5318`). The `check.py` stdout gained one line (the involution
check) and one reworded line (the spread check), and `output.txt` was
regenerated.

## Follow-up review of the fixes

The same reviewer then checked commit `3ac5270` against `37d4cbc`. It
injected the original mutations and reran `reproduce.sh`. It found all six
findings fixed and raised four new minor points. The raw report is kept in
`logs/codex-followup-raw.txt`.

| Severity | Finding | Verified | Disposition |
| --- | --- | --- | --- |
| minor | `$(...)` stripped trailing newlines before the control `cmp`, so an extra newline would still pass. | Yes. | Fixed. Each control's stdout now goes to a temporary file, and that file is compared raw. |
| minor | The new involution check demanded that the extras pair with points 0..6. That is stricter than the paper, which only needs distinct ordinary partners. | Yes. | Fixed. The check now requires a fixed-point-free involution in which every extra has an ordinary partner. Distinctness follows from the involution. The concrete pairing is still the fixed choice of PROOF.md section 2. |
| minor | An overriding table could carry an explicit empty part with multiplicity -1, and that table was accepted. | Yes. | Fixed. A new check requires classes in Z_v, nonempty parts and positive multiplicities, and a test feeds it the -1 entry. |
| minor | "97% branch coverage" is the combined statement and branch figure. Branches alone are at 94% (173/184). | Yes. | Fixed in PR-BODY.md, HANDOFF.md and `verification.json`. |

The canonical summary and its hash are unchanged. `check.py` gained one
check line, so `output.txt` and the three affected control records were
regenerated. There are now 22 tests.

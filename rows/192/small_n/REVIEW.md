# Scoped AI review

**Reviewer.** OpenAI Codex CLI 0.172.0 (model `gpt-6.2-sol`, reasoning effort
`xhigh`) ran from the worktree root on 2026-11-29, from 18:59 to 19:04 UTC,
with `codex exec -s read-only` and stdin closed. It could read the packet and
run code, but could not write. This is an AI review, not human peer review.
Its final message is kept verbatim in `logs/codex-review.txt`.

**Scope given in the prompt.**
- whether Lemmas 0 to 7, the evaluation formula and the assembly in PROOF.md
  are sound, and whether they cover every Boolean f on n <= 11 variables;
- whether `check.py` and `make_certificate.py` implement exactly those
  statements, including the row-192 mask convention;
- whether the certificates and the D(4,3), D(5,3) enumeration are right;
- whether each negative control fails for a mathematical reason;
- whether `independent/` is really independent and checks the same facts;
- whether README, PROOF.md and LOG.md claim more than the packet supports.

## Verdict

The reviewer found no mathematical gap and nothing blocking. Its verdict:
"The written reductions and exact finite checks exclude every witness in that
range for C >= 1. At n = 12, they reduce a strict violation to degree 5 and
signed singleton sum 9/4, leaving that case unresolved."

- **What it confirmed:** Lemmas 0 to 2 and Corollary 3 (including the
  constant Fourier coefficient on the grid); Lemma 4 and the sign and
  multiplicity in the Krawtchouk formula; Lemmas 5 to 7, including the
  degenerate cases (constant halves, d > n); the Walsh convention and the
  D(5,3) key in `check.py`; the clamp U(n-1, min(d, n-1)); and the (11,4)
  tie and the (12,5) residue.
- **What it re-ran:** `reproduce.sh` (30 tests in both modes, source hashes,
  byte-for-byte certificate and output), all six controls in both modes, and
  a byte comparison of the two canonical results objects (1,965 bytes).
- **Its own spot checks:** B(7,3) = 7/4 and B(12,5) = 331/144 by literal
  subset products over the cube; the degree-2 residual for several n up to
  17, with a closed-form explanation; a short hand proof that A(5,3) = 3/2
  from five-bit majority; and a replay of the 55 primal attainment checks of
  the independent implementation.
- **What it did not do:** it inspected the C scan and checked that it
  compiles, but did not rerun the 2^32 scan.

I checked each finding against the code and files before acting on it.

## Findings and dispositions

| Severity | Finding | Disposition |
| --- | --- | --- |
| should-fix | README stated A(n,3) = 3/2 "for every n", but A(1,3) = A(2,3) = 1. Degree-1 functions should be written as +-x_i. | Fixed. README now says A(n,3) = 3/2 for n >= 3 and 1 for n <= 2, and that the degree-1 Boolean functions are +-x_i, with +x_i attaining ratio 1. PROOF.md already had this. PR-BODY and the HANDOFF clause say "attained for n >= 3". |
| should-fix | LOG.md explained the wrong hand value 3/2 at (7,3) as "a vertex that was not optimal". For a minimization, a feasible dual vertex with value 3/2 would contradict a minimum of 7/4. | Clarified, not a contradiction. The hand calculation was of the primal, a maximization over odd symmetric f = a s + b s^3 with abs(f) <= 1. I redid the primal vertex enumeration: the maximum 7/4 is at f = (49 s - s^3)/120, which equals 1 at abs(s) = 3, 5. This matches the independent T6 witness at (7,3). A feasible primal point with value 3/2 is consistent with that. LOG.md now names the invalid step. |
| should-fix | The certificate loader truncated non-integer indices with `int()`: changing an `n` and `k` from 3 to 3.5 still passed the shape check. A missing entry could raise `KeyError` after the shape check had failed. The wrong-index test used k = 4 at d = 3, which tests parity, not k > d. | Fixed, and reproduced before fixing. `parse_certificate` now accepts only JSON integers (not floats or booleans), fraction strings, exactly the keys n, d, y, bound, and no duplicate entries. It raises `CertificateError` otherwise. `run_checks` reports a malformed or misshapen file as a failed first check and stops, so no later step sees a bad table. New tests cover seven malformed values, a duplicate entry, a missing entry, a wrong or float `n_max`, k = 3 at d = 3, and a malformed file run end to end. `output.txt` is unchanged. |
| nit | The optimality explanation for the certificates skipped two steps: convexity justifies restricting to odd k, and the vertex argument needs full column rank of the odd Krawtchouk columns on the half cube. | Fixed in PROOF.md. It now gives the symmetry and convexity argument for symmetric odd p and the full-column-rank fact, and notes that soundness needs neither. It also points to the independent primal witnesses, which prove optimality directly. |
| nit | `test_certificates_are_locally_optimal` checks two perturbations per coordinate, which does not prove local optimality. The extension tests build joins in the test and check only their degree; a direct test of `d53_classes` would catch a sign or normalization error. | Fixed. The test is renamed `test_certificates_resist_coordinate_perturbations`, with a comment. The join arithmetic is factored into `join_stats(g, h)`, which `d53_classes` calls. A new test compares its key, 32 L and 32 E with a direct 32-point Walsh transform of the joined table for 300 random same-class pairs, and requires more than 50 of them to have halves with different means. |
| nit | `independent/verify.py` reported odd support, the n = 12 residue and the count of attained LP bounds, but its success status did not require them to be exactly all odd, `[[5,"9/4"]]` and 55 of 55. | Fixed by the independent implementation's author agent, still without access to `check.py`. `RESULT: holds` now also requires that every certificate's y indices are exactly the odd k in (d, n], that the n = 12 residue equals the pinned `[[5, "9/4"]]`, and that T6 attains all 55 bounds (a skipped entry counts as not attained). It added three tests (17 in all). Its check count went from 398 to 509, the canonical hash is unchanged, and its five controls still fail in both modes. `independent/output.txt` changed in those two report lines only. |
| nit | Wording: row 192 exhausts every *nonconstant* table; Lemma 6 should write S a subset of [n] and S union {n+1}; the induction should say "each applicable term", since X applies only at (7,3); `check.py` enumerates D(4,3) directly; the canonical object holds 55 certificate values and 11 diagonal M_n values, not 66 certificate values. | Fixed in PROOF.md, README and PR-BODY. |
| nit | The stronger LP experiments in LOG.md had no replay or certificates and should be labelled exploratory. README cited `REVIEW.md` and `verification.json` before they existed. | Fixed. LOG.md, README, HANDOFF and PR-BODY now call those runs exploratory and say they are not replayed or certified. `REVIEW.md` and `verification.json` now exist. |

The reviewer also checked the Kudin and Pasalic attribution against the
published abstract of their paper, which states the majority bound for
degrees 2 and 3. That agrees with the source's summary. The packet still did
not read the paper and makes no novelty claim.

## After the review

The fixes changed `check.py`, `test_check.py`, PROOF.md, README, LOG.md,
HANDOFF.md, PR-BODY.md and, through its author agent, `independent/`. Neither
the certificate, the canonical results hash nor `output.txt` changed. The
final `INDEPENDENT=1 bash reproduce.sh` run, the coverage record and the file
hashes are in `logs/` and `verification.json`. The fixes were not reviewed a
second time.

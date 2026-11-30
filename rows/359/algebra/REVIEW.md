# AI review record (OpenAI Codex), family 359

This is an **AI review**, not a human review. One read-only OpenAI Codex
session reviewed the packet on 2026-11-30:

    codex exec -s read-only -C <worktree> "<logs/codex-review-prompt.md>" < /dev/null

The prompt is `logs/codex-review-prompt.md`. The full transcript is
`logs/codex-review-raw.txt`, with local paths replaced by `<worktree>` and
`<home>` and the account name by `<user>`. Codex found no mathematical
error in sections 07-09 and no sign, transpose or normalization error in
either checker. It reran both checkers, all 24 control runs and the unit
tests. It made 14 findings. Each was checked against the code before
acting. None changed a verdict or the summary hash
`1d1f07cd1ad0b218b58e338254ecb324aa0060243437f3be1df5ce0fe92e3061`.

| # | severity | finding | verified? | disposition |
| --- | --- | --- | --- | --- |
| 1 | high | P06 and P07 check square-completion identities, not the inequalities of the chain in Lemma pinch:algebra (09:83-123) | yes | P06 and P07 relabelled as identities in the ledger, README and PR text; the inequalities are the new not-checked item N11 |
| 2 | high | P08 checks that the stated configuration attains equality (sufficiency); the proof needs necessity (P_h(E) = 0 implies Xi_mix = 0) | yes | P08 relabelled as sufficiency; necessity is the new not-checked item N12, with the review's example h = I, E = diag(2,1). The same-orientation test now checks the identity ||Xi_mix||^2 = 8 |u_H|^2 |y|^2 instead of "some entry is nonzero" |
| 3 | high | `reproduce.sh` ran `sha256sum -c source/SHA256SUMS` from the packet directory, but the manifest paths are relative to `source/`; and `source/build/` is ignored by the workspace `.gitignore` | yes, real bug | fixed: `(cd source && sha256sum -c --quiet SHA256SUMS)`. The `source/build/` files are added with `git add -f`, and `git ls-files` is checked against `SHA256SUMS`. `reproduce.sh` is rerun from a fresh clone of the branch (`verification.json`) |
| 4 | medium | C14 and C15 omitted the hypotheses P >= 0 and C >= 0; the mixed Gram inequality m_P >= 2 sqrt(a_P a_V) has no full ledger status | yes | hypotheses restored in the ledger text, with the review's counterexample P = diag(1,-1,1) for indefinite P; N05 now covers the inequality, linearity and monotonicity, and the equality case with a_P a_V > 0 |
| 5 | medium | `reduce_sq` (and the independent `is_zero_mod`) reduced the numerator modulo sq^2 = q and ignored a denominator that can vanish on the relation | yes (reproduced with (sq^2 - q)/(sq^4 - q^2)); no verdict depended on it | `reduce_sq` rewritten: it cancels first, reduces numerator and denominator, rationalizes a + b sq by its conjugate, and fails if the denominator vanishes. A rejection test was added. The independent `is_zero_mod` is unchanged and disclosed in `independent/NOTES.md` |
| 6 | medium | an unexpected exception could pass as a rejecting control (exit 1); the unit test accepted any superset of the expected failures | yes | both programs now exit 2 with `RESULT: error` on an implementation error (the independent edit is disclosed in its NOTES.md). The unit test now requires the exact failure set, and a test injects an exception and expects exit 2 |
| 7 | medium | the ledger wrote d for partial in M01-M06; M05 needs the unit ball | yes | fixed in the ledger. `independent/TASK.md` keeps its original wording as the record of what the independent agent was given; its code differentiates in the holomorphic slots, as the review notes |
| 8 | medium | P18 checks interval containment only | yes | P18's statement now says "interval containment", and the bound on K_g is assigned to N09 |
| 9 | medium | several finite steps have no explicit coverage status (07:56-58, 105-111; 08:24-49, 202-226, 244-245, 279-282, 351-371; 09:209-212, 226-228, 234-261, 275-280, 393-395, 416-424, 432-434) | yes | added not-checked items N13-N17 with cross-references to the checks that cover their identities. The step E >= h via (1+x)^2 - q = 1 + x is now checked inside P10 |
| 10 | medium | `independent/TASK.md` C11 says 1/(lam + c x) "is the largest eigenvalue" of G^{-1}; it is an upper bound | yes, a wording error in the spec | the ledger and TeX say "bound" and both checks compute the correct difference; TASK.md is left as given and the error is recorded here |
| 11 | low | some comparisons share inputs with the expected value (check.py C03/C04 take F_k from the table; the independent C09 takes the vertical coefficient from the table) | yes | recorded. The table itself is checked against direct differentiation in C01, and directly by the independent C03/C04, so each implementation's shared input is checked elsewhere. This is why `fourth-derivative-5x` fails C04 only in the independent program (README) |
| 12 | low | `fmt` used `nsimplify`, which can turn an irrational close to a rational into that rational | yes (reproduced with sqrt(10^10 + 1)/10^5) | both `fmt` functions now use `cancel` before the rationality test, and a test was added |
| 13 | low | locations: C09 equation at 08:80-82; C08 checks 16 of 32 placements; P04 "squared" E-norms; N10 groups several statements | yes | all fixed in the ledger |
| 14 | low | `check.py --only` reported the unselected items as failures | yes | a focused run now judges only the selected items and skips the hash comparison; test added |

Not acted on: none. Finding 5's independent helper and finding 10's TASK.md
wording are recorded rather than edited, for the reasons given.

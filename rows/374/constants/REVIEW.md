# AI review record (OpenAI Codex), row 374

This is an **AI review**, not a human review.

**First run (aborted).** A first read-only Codex session was started on
2026-11-30 against an earlier state of the packet. It did not finish, and
its partial transcript also contained local account paths. That transcript
was deleted and is not part of the packet; none of its content was used.

**Review used here.** A second, complete read-only Codex session (OpenAI
Codex v0.173.0, model `gpt-6.2-sol`, reasoning effort high, sandbox
`read-only`, workdir `<worktree>`) reviewed the packet after `reproduce.sh`
had passed. It was run by the coordinating agent:

    codex exec -s read-only -C <worktree> "<logs/codex-review-prompt.md>" < /dev/null

The prompt is `logs/codex-review-prompt.md` and Codex's answer, verbatim as written
to its output file, is `logs/codex-review-answer.txt` (kept as plain text
so its punctuation is unchanged). The full session log is not
included. Codex found the exact arithmetic and cube formulas sound within
their stated domains, recomputed the shared summary digest, and confirmed
that the two canonical blocks are byte-identical. It made 12 findings
(1 blocking, 10 minor, 1 nit). Each was checked against the source and the
code before acting. None changed a verdict, a value line or the summary
hash `40ae32877c663c494fd9e18b7393ca881358648fe4f32e269f202523b0658090`.

| # | severity | finding | verified? | disposition |
| --- | --- | --- | --- | --- |
| 1 | blocking | README and PROOF.md claimed that all manuscript items "hold as printed" and that the packet traces every printed constant, while many verdicts are algebra conditional on analytic premises, and printed formulas such as `finite_stability.tex:39` and `:141` are not ledgered | yes | fixed. Every ledger item now has a `kind` (cube computation, algebraic step, consistency check) and, where it applies, a `premises` field naming what is taken from the source. README's scope and finding say what is executed and which premises come from the source, and no longer claim to trace every printed constant. New not-checked item N10 lists the unledgered printed formulas (coupling speed `finite_stability.tex:39-43`, individual intercept speed `:141-146`, the time-derivative bound `:122-132`). PROOF.md's introduction says the same |
| 2 | minor | S03 compared two expressions built from the same hard-coded mass and displacement; S04 checked only `ab = a^2/2`; S08 needs the positive roots | yes | fixed. A new helper `target_laws()` integrates the masses of `mu_a` and `nu_a` from the cells; S03 and S04 now compute the index-matching cost and the projected moment from those laws, after checking that every atom of `mu_a` has second coordinate 0. The projection lower bound is recorded as the source's written argument in the `premises` field; S08's premise records the positive square roots |
| 3 | minor | S09's forced simplifications need positivity; S10 and S11 conclude for every exponent through the written argument; the family range is 0 < a < 1/2, so 125/1024 is a supremum | yes | fixed. The premises fields of S09-S11 say this; PROOF.md section 4 now gives the one-step argument (the prefactor tends to `2^(alpha-1) > 0` and the power of a diverges exactly for alpha > 1/3) and calls 1/16 and 125/1024 the infimum and supremum |
| 4 | minor | P06 positivity needs 0 < t < 1, a nonnegative cross term and distinct pairs; P07 is per unit swapped mass; P08 checks the generic identity with the zero right side from the source; P10 needs the `E_r = 0` case and `k >= 0` | yes | fixed in the premises fields; PROOF.md section 6 gives the P10 implication with both cases |
| 5 | minor | M02, M05, M08 and M10 check the bracket identity, Lagrange's identity, the vector decomposition and the coefficient chain; the aggregate inequalities are deductions from measure and norm estimates | yes | fixed in the premises fields and the README finding. Which coefficients each implementation computes is in `check.py` and `independent/NOTES.md` |
| 6 | minor | M09 "tight" is false under `gamma = sqrt(alpha beta)`; "9 box corners" miscounts | yes. With gamma coupled, `(alpha^2/gamma)^2 = alpha^3/beta <= 16`, so `alpha^2/M <= 4 gamma`: the printed 8 has slack 2 | fixed. M09 now checks the enlarged-box bound 4 <= 4 and, separately, the coupled bound by exact monotonicity of `alpha^3/beta` with maximum 16. Ledger, README and PROOF.md section 5 corrected (PROOF.md records that the earlier draft was wrong). The independent checker made the same observation in its NOTES.md |
| 7 | minor | record the domain arguments for M07 (the `R^2 B = 0` case and the larger root), E01 (the breakpoint order persists for small `|s|`) and E02 (the denominator form is positive definite) | yes | fixed. PROOF.md section 6 gives the M07 and E01 arguments. E02 now also checks positive definiteness of the denominator form on (0, 1/2] by exact Sturm root counts of its leading minor and determinant, and checks `a^3 < a` there |
| 8 | minor | G01 is a quartic instance; G02-G05 are conditional on slice geometry, derivative bounds and translated-integral estimates; G03's fragment cites the strip-measure estimate while it computes `(2L)^2`; G06 checks four dimensions | yes | fixed in the premises fields; PROOF.md section 7 gives the change-of-variables argument for G01 and the general sum over j for G06 (citing `gradient.tex:82`) |
| 9 | minor | C01 covers w > 0 only; C02 needs the two-branch argument; G07 needs that the stationary point is the global minimum | yes | fixed in the premises fields and PROOF.md section 7 (the w = 0 case is the source's separate argument at `gradient.tex:122-124`, not computed) |
| 10 | minor | the slice variable t was a positive sympy symbol but is used on negative slices | yes. No result depended on it (the integrands are polynomials), but it was wrong | fixed. `t` is now `real=True`, with a unit test; all outputs are unchanged. PROOF.md section 3 records the t = 0 case and the P02 admissibility bound |
| 11 | minor | some control failures in the independent logs came from missing prerequisites caught as `KeyError`; each control should require its intended mathematical rejection | yes | fixed. `check.py` has `CONTROL_TARGETS` (control to intended item) and prints `# intended rejection: <item> fails`; `reproduce.sh` requires `<item> fails` in the output of both implementations for every control in both modes, and the unit test requires it too. The independent checker now reports a missing prerequisite as `skipped` (disclosed in `independent/NOTES.md`; no computation changed). README describes `C0-160` and `slice-24` as mutations of the stated comparison values. The control logs were re-recorded |
| 12 | nit | `@@SUMMARY@@` placeholder in README; `verification.json` was missing; shared specification limits what agreement shows | yes | fixed. The digest is in README, `verification.json` is written, and README says that agreement corroborates the computations while source fidelity rests on the fragments and the review |

Not acted on: none.

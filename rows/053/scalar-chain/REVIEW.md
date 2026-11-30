# AI review record (not human review)

One read-only OpenAI Codex review (`codex exec -s read-only`, Codex CLI
0.172.0), run on 2026-11-30 from 00:13:44 to 00:16:39 UTC with the prompt in
`logs/codex-review-prompt.md`. The raw log is `logs/codex-review-raw.txt`,
with local absolute paths replaced by packet-relative ones. The review ran
on the complete packet (commit `6445ca4`). Claude checked each finding
against the code and the tex before acting on it. This is AI review, not
human peer review.

Codex reproduced the common summary hash, the 14 unit tests then present
under normal and `-O` Python, and all 12 optimized control runs with
byte-identical records. It found no algebraic error affecting `prop:scalar`
in `06-coefficient.tex:287-545`.

| # | Codex finding | Verified? | Disposition |
| --- | --- | --- | --- |
| 1 [note] | The sign argument is correct for every chi >= 16. The change of variables preserves the residue, the factor 4^n/2^(n+t+1) = 2^(-chi), and the pole orders are 27chi - 4 and 24chi. The residue at infinity vanishes for chi >= 4, and Res_0 >= C(51chi-6, 27chi-5) > 0, so a_{N,t0} < 0. | Yes. | None needed. |
| 2 [minor] | H01 is a sign-bookkeeping ambiguity. Read as the raw low ratio, the factor is -1/(1+delta_i-(A_0+2D)_i). But the paragraph opens with "After the Euler restrictions" and "including their signs". If one factor -1 of (-1)^r is assigned to each low position, line 330 is literally correct. Both readings give H02. Agreement between the checkers settles the algebra, not the interpretation. | Yes. | Kept the verdict `corrected` under the literal reading that TASK.md fixed (06:327-328 says "the low ratio in eq:moving-ratio"). Rewrote the H01 correction in `identities.json`, `PROOF.md` section 2, `README.md`, `HANDOFF.md` and `PR-BODY.md` to state both readings, and to call it sign bookkeeping or a reading of an intermediate display, not a mathematical error. |
| 3 [minor] | P01-P03 check less than their full statements: m = 3t_0 is not checked, N = r+s comes from Section 5, and primary P03 compared two placements of the division by two. | Yes. | P03 now computes D.(D-K) from the intersection pairing (aK).(bK) = ab s_K. The ledger now says that s_K, d and m = 3t_0 are definitions, that N = r+s (05-quot.tex:721-736) is a Section 5 input, and that Riemann-Roch and the vanishing are not checked. |
| 4 [minor] | H05's ledger statement drops f(x') from the right side. Primary H06 never applies y -> -y to the incidence term. Primary H08 cancels the signed factorial weights, so it cannot see the incidence sign. | Yes. | The H05 statement now includes f. H06 now applies the substitution to the linear form ZL x + ZH y and records the sign. H08 now uses that sign and the explicit weights x^a (sign y)^b/(a!b!) on the left and C(a+b,a)(-1)^b/(a+b)! on the right, so a wrong incidence sign fails. |
| 5 [minor] | Several primary subchecks rebuild their expected answer. H09 selects k = 1 by construction, H10 builds both sides from n^2 w_n/2, H11 negates c_H twice, and H13 fills the exponential with the formula it tests. | Yes. | H09 now expands (u + tau Z)^3 in Q[u, tau, Z]. H10 now composes w(Q) with Q = q e^s as bivariate series and applies q d/dq twice. H13 now builds exp(c p^3/3!) by its series recurrence. The step [x]c = -c_H in H11 combines two inputs (eq:shift-derivative and eq:zero-unshifted-c), and the ledger says so. The independent implementation already did these checks substantively. |
| 6 [note] | The series algorithms and truncations are correct: w_0 by w = q - w^2, the Miller recurrence, the first-order recurrence with half-integral E, the N - t index and the v = 1 extraction. | Yes. | None needed. |
| 7 [minor] | Primary H17 called the same residue routine twice with equivalent arguments, and primary H16 inferred the residue at infinity from the finite residues. PROOF.md section 9 was imprecise in extending the sign formula to all chi >= 1. | Yes. | H17's direct Res_0 now uses the power recurrence for (1+v^2)^t and the generalized binomial theorem for (-1+v)^(-ds_K), while the printed form is a separate positive-binomial convolution. H16 now computes the residue at infinity at infinity, -[u^(2t+2E+2-ds_K)](1+u^2)^t(1-u)^(-ds_K). It checks the residue theorem for chi = 1..200, and that the residue at infinity vanishes exactly when the degree is at most -2. A unit test pins the values -324, -48 and -1 at chi = 1, 2, 3. PROOF.md now says that positivity holds for chi >= 1 and the sign formula for chi >= 4. |
| 8 [note] | The remaining dependencies are accounted for by N01-N14. H20 is a cancellation conditional on N13. No further algebraic error in 287-545. | Yes. | None needed. |
| 9 [note] | All six controls reject for a substantive reason in both implementations. But primary `check.py` exited 1 in control mode unconditionally, so its exit code alone proved nothing. | Yes. | Fixed. `final_result` now returns `holds` (exit 0) in control mode unless some item gets an unexpected verdict, so a control that rejects nothing would fail `reproduce.sh`. A unit test covers this. |

After these changes the canonical summary and `output.txt` are unchanged,
and the 12 control records are byte-identical to the earlier ones. The
review changed the checks, not their verdicts. `reproduce.sh` passes end
to end (see `verification.json`).

## Later relabel of H01 (coordinator request)

After this review, the coordinator asked for H01 to be relabelled from
`corrected` to `holds`, with a reading note. The reason is finding 2: the
paragraph opens with "After the Euler restrictions, the one-body factors
..., including their signs" (`06-coefficient.tex:313-314`). That makes 330
the per-position factor of the signed first term of eq:curve-one-body,
which is what 332 says it gives. Only a literal reading of "the low ratio"
at 327-328 needs the extra -1 per position, and the restriction sign of 296
absorbs it. The relabel changes no computation. Both implementations
still compute the raw factor -1/(1+delta_i-(A_0+2D)_i) and its product
with the per-position restriction sign. Only the verdict label and the
reading note changed, in `check.py`, `independent/independent_check.py`
(disclosed in `independent/NOTES.md`) and the write-ups. The summary hash
changed to `47ca3043...8db4`, and the control records were regenerated.

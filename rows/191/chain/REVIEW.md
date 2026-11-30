# AI review record (not human review)

One read-only OpenAI Codex review (`codex exec -s read-only`) was run on
2026-11-30 at about 02:08-02:19 UTC, on commit `b09b692`, with the prompt
in `logs/codex-review-prompt.md`. The raw log is
`logs/codex-review-raw.txt`. The reviewer was told to ignore
`independent/`, which was still being written. Claude checked each finding
against the code and the TeX before acting on it. This is AI review, not
human peer review.

Codex found **no error in the paper**. It confirmed the threshold 468, the
monotonicity argument, A_k, D_k, C_k, the every-n step, the soundness of the
log enclosures and the Miller-Rabin range, and that "for sufficiently large
n" is correct. Its findings were about what some checks actually test.

| # | Codex finding | Verified? | Disposition |
| --- | --- | --- | --- |
| 1 [major] | E10 took gamma_1 from the designated digits only, not from det C(Y). With nonzero residues at two undesignated positions, E10 still held, although the obstruction then fails (explicit counterexample with det = 2Y^2 - 2). | Yes. The mutation passed the old E10. | Fixed. E10 now expands F(Y) from all generated digits and checks gamma_1 = Vandermonde mod r, \|gamma_u\| <= 6k^2L^3, that S_C represents det C mod h, 2\|S_C\| < h and \|S_C\| > tau. The mutation is now rejected (`gamma_{k-1} != Vandermonde mod r`, tested on a scratch copy). |
| 2 [major] | D09 held with eta = 3/alpha: it checked an identity valid for every eta. | Yes. | Fixed. D09 now checks alpha_derived * eta_printed = 2 (alpha derived from the q exponent, eta as printed at 08:105) and (D r^alpha/D)^(2/alpha) = r^2. Under `q-exponent-99` D09 now fails. |
| 3 [major] | D08 checked only D_k/A_k, so scaling both constants passed. | Yes. | Fixed. D08 now checks both normalizations exactly against the squared bounds from a_r and the B interval. The ledger says that the inequalities feeding them are the written argument (PROOF.md section 3). |
| 4 [minor] | `q-exponent-99` failed D04 although N <= 2^10 h^1000 implies the printed N <= 2^10 h^1010. | Yes. | Fixed. D04 now checks the inequality 10(1+E) <= 1010; under the control D04 holds (unit test added), and D07, D08, D09 fail. |
| 5 [note] | The other controls fail for identifiable mathematical reasons. | n/a | None needed. |
| 6 [minor] | The thresholds table omits Section 4's "sufficiently large r" for E[D \| labels] <= 2 (r^6 >= 400k^2 suffices); c_1 is explicit, only n_0 depends on r_0. | Yes (04:166-217: theta = B(r/L)^4 <= 200k^2 r^-6). | Fixed in PROOF.md and README.md (row added as written, not computed; c_1 called explicit). |
| 7 [note] | The constants and the every-n step survive independent derivation; D10's A_k = 1 emulation would not catch an n/A_k versus n A_k swap. | Yes. | Recorded in PROOF.md and README.md limitations. |
| 8 [note] | 468 is rigorous and is the first integer for the final displayed inequality, but the chain before its last loosening (keeping P(2n/3)) already contradicts at n = 467. | Yes (exact integer comparison rerun by Claude). | Wording in PROOF.md and README.md now says "the final displayed inequality". |
| 9 [note] | Enclosures sound on every verdict path; `atanh_bounds(0.25)` with a float argument would give a wrong interval. | Yes; all call paths pass Fractions. | No change to verdict paths. Recorded here. |
| 10 [note] | Primality range correct. | n/a | None needed. |
| 11 [minor] | Ledger statements lost hypotheses: E09/E10 "exceed" should be absolute value (and E09 needs distinct labels); E11 event wording; A03 "attains"; A06 "three distinct"; B02 qualifier "larger primes". | Yes. | Fixed in the ledger (`tools/make_ledger.py`). B02 now notes that the printed sentence refers to primes > sqrt(2n), with no exception; n = 2 is an exception only without that restriction (a reading ambiguity, not an error). |
| 12 [minor] | S03 with 6 replaced by 5 still held for N <= 6; N = 8 gives a counterexample (z = (7,7,15)). | Yes. | Fixed. S03 now runs N = 1..8, so that mutation fails. |
| 13 [minor] | Partial tests: E05 (domain), E06 (no L), E08 (base factor 200 passes), E09 (other representatives in comments), A01 (hardcoded exponent), A06 (empty allowed list passes), A08 (ledger sign wording), S01 (coprimality), S02, D04 (x = 2). | Partly. E08 with a larger base is mathematically fine (a larger B only strengthens 3/50). E05 counts the printed digit set {1..L}. | A01 now derives from the q exponent; A06 requires at least q/2 allowed coordinates; E10 now checks \|gamma_u\| <= 6k^2L^3 on actual digits (covers the L^3 in E06's bound); E09's ledger names the other-representative step as the printed argument exercised in E10; A08, S01 (moduli are coprime products, CRT) and D04 (x = 2 directly) wording fixed. E05 and E08 unchanged, with the reason above. |
| 14 [minor] | X03 location should reach 06:172; X06 should keep "odd d"; the pinned comparator has `sorry` bodies, so kernel acceptance needs the replay receipt, and the Lean statement differs in exponent as well as in scope. | Yes. | Fixed in the ledger, README.md and PROOF.md. |

After these fixes both implementations still print the summary hash
`5261b7eafb65334c7da823cda3c49d8a8ca4abe2f7d4f9ee4e760bd77fcbbdb3` (no
verdict or value changed). The independent implementation received the same
changes as `independent/TASK.md` UPDATE 1, and its NOTES.md records them.

Transcript note (coordinator, 2026-11-30): the local account name in `logs/codex-review-raw.txt` was replaced by `<user>`. Nothing else in the transcript was changed.

# AI review record (OpenAI Codex), family 278

This is an **AI review**, not human peer review. One OpenAI Codex run
(`codex exec -s read-only`, Codex CLI 0.172.0) reviewed the packet at commit
`075e7de`, before the hash was pinned and before the second implementation
existed. The prompt is `logs/codex-review-prompt.md`. The full transcript is
`logs/codex-review-raw.txt`. In that transcript the absolute worktree paths
were rewritten to packet-relative ones (the packet prefix
`research/family278_coulomb_margins/` was removed, including once in the
quoted prompt), and the home directory and user name were anonymized.
Nothing else was changed.

Each finding below was checked against the code and the TeX before acting
on it. The paper's numbers were not changed by any finding: Codex
independently found no numerical failure in the paper (finding 11).

## Findings and dispositions

1. **[major] S03 threshold.** The ledger said -8/D >= -1/2 - 1/D iff
   D >= 18, and the code tested 1/2 - 9/D. The correct difference is
   1/2 - 7/D, so the threshold is D = 14. **Confirmed; fixed.** The check
   now subtracts the two original sides and solves for both thresholds
   exactly (14 and 56). The paper only needs D >= 100, where both hold, so
   the verdict was right but the recorded statement was wrong. The same
   error was in `independent/TASK.md`. It was corrected there, and the
   independent agent was told while it was still working (see
   `independent/NOTES.md`).
2. **[major] Sign helper false positive.** `holds_for_D_ge_100(100x - 1,
   strict=False)` returned True: an endpoint zero and no interior roots do
   not fix the interior sign. **Confirmed; fixed.** The helper now also
   requires a positive value at the interior point 1/200. The
   counterexample and the zero polynomial are unit tests. None of the
   recorded verdicts depended on the defect, since every polynomial used
   is positive at 1/100. `PROOF.md` section 1 records the change.
3. **[major] A10 statement.** The ledger bounded the product of l kernels
   itself by 20(1+l)^2 eta. The TeX bounds its first two derivatives by
   that amount times the product. **Confirmed; fixed** in the ledger.
   `PROOF.md` and the code already used the correct form.
4. **[major] eta0 mutation passed.** With eta0 = 10^-59, all 45 items held
   and the hash was unchanged, because A13 compared the printed 4 * 10^-30
   against a fresh literal 10^-60. Also, P01 tested `100 * 1 == 100`.
   **Confirmed; fixed.** A13 now requires 4 * 10^30 eta0 <= 4 * 10^-30 from
   the parameter. P01 derives the vertical ratio 1/(1/100) from the weight
   of the fourth term of H_t and compares it with the strip lemma's C. A
   unit test now checks that the eta0 = 10^-59 mutation fails A13. Codex
   also suggested adding the fixed input tuple to the canonical summary. I
   did not do this: the summary format was already given to the
   independent implementation, and the mutation is now caught by a verdict.
5. **[minor] C_2 rounding.** The chain gives C_2 about 4.3148 * 10^14, so a
   strict "C_2 < 4.3 * 10^14" is wrong. **Confirmed; fixed.** The README,
   PR body, handoff and ledger now say < 4.32 * 10^14, and A11 checks that
   bound (it previously checked < 10^15). Codex confirmed the chain itself,
   including the closed form Sigma = 20[(1 + x^2/4) cosh x + (5x/4) sinh x]
   at x = 10, which is 8480189.337...
6. **[minor] C06 and C07 coverage.** C06 checked the recursion cancellations
   but not the printed action on a single term. C07 took
   T_4|eq = (1/2) B_Q^-1 Delta_S T_2|eq as input. **Confirmed; fixed.** C06
   now checks the action on A r^-j T for symbolic real j. C07 now derives
   T_2 = T_3 = 0 and the T_4 equation on the equator from the recursion,
   with odd a_1, a_2 and generic Q W_m phi.
7. **[minor] Missing qualifications.** These are now in the ledger:
   - C08: S is a distinguished-spin-up Q-vector, and the norms come from
     02:113-124. The vacuous `sqrt(2)*2 == 2*sqrt(2)` and `1/(1/2) == 2`
     checks were removed, and the core ratios are marked as written
     consequences.
   - C09: the o_D(1) errors and the real parts. C10: the ratio 20 holds
     eventually.
   - A06: the interpolation-region restriction. A13: the ordering is
     strict for 0 < z <= L, with equality at z = 0.
   - A14: the partition is Lipschitz, and smoothing costs an arbitrarily
     small amount within the slack, as at 01:171-172. The citation now
     extends to line 760.
   - O01: the bulk drift identity is now checked for a general
     three-component omega.
   - P01 and P03: citations as suggested.

   **Accepted.**
8. **[minor] Universal claims supported by examples.**
   - S01 now uses (l+1)^2 - 4 = (l-1)(l+3).
   - O04 now checks that log(integrand)/p tends to 2(a - k) for symbolic
     real beta.
   - P02 no longer evaluates a midpoint. The general rho_D statement is a
     written two-line sum of strict bounds.
   - E03's limits are stated in the ledger and the README: real scalar
     orbitals, one direction, and the +d term not computed (N14).

   **Accepted.**
9. **[minor] Omitted constants.** Added as checks where they are short:
   - the Caccioppoli factor 4 (A04: the Young square);
   - the Cauchy-Schwarz factor 1/4 (A06: the product rule for
     div(n Y F^2) and X <= 2 sqrt(XY) iff X <= 4Y);
   - the strip geometry S^2 >= 17 L^2 (A12).

   The rest are recorded as not checked:
   - N12: the dilation factors;
   - N13: the half-splitting, the cluster radii, c_2 = 0 and the -k0 M
     subsolution coefficient;
   - N14: the normalization, the saturation and the three-particle bound.

   The O04 epsilon window is stated as written, not computed. The false
   claim in N06 that A14 and S07 cover the factor 4 was corrected.
   **Accepted.**
10. **[note] Controls.** Codex confirmed that each control fails for its
    stated mathematical reason. `test_check.py` now asserts the exact set
    of failing items for each control, not just one ID. The README notes
    that `C-1000` defeats the certificate, not the best constant.
    **Accepted.**
11. **[note] The paper's flagged margins check out independently.** These
    margins are 359/1000, 88/1125, 2 * 10^-196 < 10^-195, 49/45,
    2401/5000, 601/22500 > 0, 0.04363416814832..., 0.008 and 10^-11.
    **No action.** The strict ordering k0 < gamma also uses eps_b < eps_e,
    as P01 now states.
12. **[minor] README ahead of evidence.** At review time `output.txt`,
    `REVIEW.md` and the control logs did not exist, and the hash was not
    pinned. **Resolved by completing the packet.** "Tightest printed margin"
    was replaced by the measured excess, 3.42 * 10^-5 over 0.0436.
13. **[note] All other entries are faithful.** **No action.**

## Not acted on

- Adding the parameter tuple to the canonical summary (finding 4): the
  failure is caught by a verdict instead. The reason is given above.

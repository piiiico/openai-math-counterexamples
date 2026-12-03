You are an independent, read-only reviewer of the evidence packet at
research/family374_brenier_constants/ (a ledger of the explicit constants in
OpenAI's "Sharp One-Third Stability of Brenier Maps", pinned source in source/).
Do not modify files. Do not run reproduce.sh (it was just run and passed);
you may run `python3 check.py` or individual checks only if needed.

Review for:
1. Statement fidelity: for each ledger item in identities.json, does the
   "exact form checked" match what the cited source lines actually print?
   Flag any item whose check is weaker than, or different from, the printed claim.
2. Correctness of each exact check in check.py (sympy reasoning, domains,
   sign conditions, symbolic-alpha limit argument in S11/ratio).
3. Independence: is independent/independent_check.py genuinely separate code
   reaching the same canonical summary?
4. Negative controls: does each control (b-equals-a, lebesgue-slice, C0-160,
   slice-24, h-exponent-half) mutate a real hypothesis and fail for the right reason?
5. Overstatement in README.md / PROOF.md: anything claimed beyond finite exact
   computation, or any analytic step presented as checked when it is not.

Write your answer to the output file only, as a numbered list of findings,
each with severity (blocking / minor / nit), file:line, and a concrete fix.
End with a one-line verdict.

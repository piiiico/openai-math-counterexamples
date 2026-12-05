You are an independent, read-only reviewer of the evidence packet at
research/family195_chern_ledger/ (an exact ledger of the Chern numbers and
the obstruction algebra in OpenAI's "A Complete Local Domain without a Small
Cohen-Macaulay Module"; pinned source in source/paper.tex and
source/surface.tex, ledger in identities.json, written arguments in
PROOF.md). Do not modify files. Do not run reproduce.sh (it was just run and
passed); you may run `python3 check.py` or small exact checks of your own
if needed (sympy may not be installed for system python; `uv run
--no-project --python 3.13 --with-requirements requirements.txt python
check.py` works).

Review for:
1. Statement fidelity: for each ledger item in identities.json, does the
   "verified_form" match what the cited source lines actually print? Flag
   any item whose check is weaker than, or different from, the printed
   claim, and any item whose "premises" field omits something the check
   relies on (for example the Picard lattice of B, the strict-transform
   classes, the ramification formula for K_X, the projection formula,
   additivity of e_c, Riemann-Roch and the Todd classes, Bogomolov, the
   Hodge index theorem, Noether's formula).
2. Correctness of each exact check in check.py: the intersection numbers,
   the formal divisors and the Q-divisor representation of H, the
   valuation vectors and the gcd-of-minors argument for independence over
   F_n, the Euler-characteristic stratification, the graded Riemann-Roch
   model in O04, the symbolic Gram-matrix identities in O06, the grids in
   O02 and O09, and the integrality and sign claims in A03 to A05.
3. Overclaiming: does README.md, PROOF.md or identities.json present a
   geometric step (Kummer cover, ramification formula, Chern-Gauss-Bonnet,
   ampleness, Bogomolov, Hodge index, the cone construction) as checked
   when it is only a premise? Is the "added" consistency language accurate?
   Is the description of prior work (the Lean scope note and Arithmetic.lean
   in openai/math, the expositions) accurate as worded?
4. Independence: is independent/independent_check.py genuinely separate
   code reaching the same canonical summary (compare the two canonical
   blocks)?
5. Negative controls: does each control (collinear-triple,
   no-exceptional-branch, full-ramification, stratum-degree, todd-P2,
   interval-two, exponent-five) mutate a real hypothesis or stated
   comparison value and fail its intended item for the stated mathematical
   reason (see logs/controls/)?
6. The findings: is any printed numerical item in the cited sources
   actually wrong, or looser than needed, that the ledger missed? Is the
   observation that n = 7 is the least exponent with
   K_X^2 - 2c_2 > 6H^2 stated correctly and without overstatement?

Write your answer to the output file only, as a numbered list of findings,
each with severity (blocking / minor / nit), file:line, and a concrete fix.
End with a one-line verdict.

You are an independent, read-only reviewer of the evidence packet at
research/family347_hamiltonian_counts/ (an exact ledger of the integral
homology counts in OpenAI's "Hamiltonian Fixed Points Below the Stable Morse
Number in Dimension Twenty-Two"; pinned source in source/, ledger in
identities.json, written arguments in PROOF.md). Do not modify files. Do not
run reproduce.sh (it was just run and passed); you may run
`python3 check.py` or small exact checks of your own if needed (sympy may not
be installed for system python; `uv run --no-project --python 3.13
--with-requirements requirements.txt python check.py` works).

Review for:
1. Statement fidelity: for each ledger item in identities.json, does the
   "verified_form" match what the cited source lines actually print? Flag
   any item whose check is weaker than, or different from, the printed
   claim, and any item whose "premises" field omits something the check
   relies on.
2. Correctness of each exact check in check.py: the graded-group arithmetic,
   the full Kunneth formula with Tor terms, the blow-up shifts, the
   symbolic-in-m generator counts (the "dominating" maximum), the gcd/lcm
   diagonal reduction, the mapping-torus chain complex of item S05, the
   index counts, and the deficit-ratio algebra.
3. Overclaiming: does README.md, PROOF.md or identities.json present a
   topological or analytic step (blow-up formula, Kunneth, Smale, the
   Hamiltonian construction, Lefschetz) as checked when it is only a
   premise? Is the "added" consistency language accurate?
4. Independence: is independent/independent_check.py genuinely separate code
   reaching the same canonical summary (compare the two canonical blocks)?
5. Negative controls: does each control (zeta6-action, blowup-c-shifts,
   drop-P1xP1, sum-primes, mod2-grading, delta-127) mutate a real hypothesis
   or stated comparison value and fail its intended item for the stated
   mathematical reason (see logs/controls/)?
6. The findings: is any printed item in the cited sources actually wrong
   or looser than needed that the ledger missed? Is the delta = 1/128
   versus 1/123 observation stated correctly and without overstatement?

Write your answer to the output file only, as a numbered list of findings,
each with severity (blocking / minor / nit), file:line, and a concrete fix.
End with a one-line verdict.

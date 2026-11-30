You are an independent, read-only reviewer of a mathematical verification
packet. The working directory is the packet root. Do not modify any file.

The packet checks the explicit algebra of "A Smooth Nonquadratic Entire Affine
Maximal Graph in Dimension Ten" (pinned source: `source/main.tex`, openai/math
commit fd4aeeb). Read, in this order: `source/main.tex` (lines 112-475),
`identities.json`, `check.py`, `PROOF.md`, `independent/TASK.md`,
`independent/independent_check.py`, `independent/NOTES.md`, `test_check.py`,
`reproduce.sh`, `README.md`, `PR-BODY.md`, `output.txt` and
`logs/controls/*.txt`.

Review and report, with file:line references, on:

1. Statement fidelity: for each ledger item, does the "statement" match what
   main.tex says at the cited lines, and does the "verified_form" (and the
   code) actually establish that statement, not a weaker or different one?
   Flag any item whose check is circular (assumes what it verifies) or
   vacuous.
2. The matrix code (R01-R10): the jet substitution, the handling of
   u = sqrt(F^2 + t^2) as a symbol U with reduction modulo U^2 - F^2 - t^2
   (is the zero test sound and complete?), the basis matrix S, the adjugate
   traces, and the general-m entry-type argument in PROOF.md section 1.
3. The ODE code (Q, L, T items): the substitution of eq. (radial), the
   symbolic-exponent zero test `sym_zero`/`to_symbols` (can it return a
   false "zero"?), and the series in T06.
4. The box: V(a*) = 0, the cross derivatives and `univariate_nonneg`, the
   affine face certificates, the projection inequality (B05, PROOF.md
   section 3), the C <= 33/2 certificate, and the observation X01 (the
   discriminant (m-9)(m-1)(m+3)^2/64 and the exact root-sign routine
   `root_gt`).
5. The negative controls: does each fail for the stated reason, and is any
   control vacuous? Would any plausible error in the paper's algebra pass
   undetected?
6. The independent implementation: is it genuinely independent in method,
   and does it check the same statements?
7. Anything in main.tex's algebra (lines 112-475) that you believe is wrong,
   including typos or convention issues, with an exact reproducer.
8. Overclaiming in README.md or PR-BODY.md (scope, novelty, review labels).

You may run the programs read-only, for example:
  uv run --no-project --python 3.13 --with sympy==1.14.0 python check.py
(they write only to stdout). Classify each finding as [major], [minor] or
[note]. Be concrete and brief; give a reproducer for any claimed error.

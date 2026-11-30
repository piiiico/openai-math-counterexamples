You are an independent, read-only reviewer of a mathematical verification
packet. The working directory is the packet root. Do not modify any file.

The packet checks the printed constants and arithmetic chain of "Additive
hardness and unbounded configuration gaps in bin packing" (pinned sources:
`source/*.tex`, openai/math commit fd4aeeb). Read, in this order:
`source/instance.tex`, `source/trees.tex`, `source/soundness.tex`,
`source/consequences.tex` (lines 1-91), `source/introduction.tex`
(lines 82-118), `identities.json`, `check.py`, `independent/TASK.md`,
`independent/independent_check.py`, `independent/NOTES.md`,
`test_check.py`, `reproduce.sh`, `README.md`, `PR-BODY.md`, `HANDOFF.md`,
`output.txt` and `logs/controls/*.txt`.

Review and report, with file:line references, on:

1. Statement fidelity: for each ledger item, does the "statement" match the
   TeX at the cited lines, and does the "verified_form" (and the code)
   actually establish it, not a weaker or different statement? Hunt
   specifically for checks that are vacuous, circular, or merely restate an
   expected answer (for example a hard-coded constant compared with itself,
   or an identity that is true by construction of the code rather than by
   the paper's definitions).
2. The encoding items (E01-E09): are the coefficient vectors exactly those
   of instance.tex:290-307, is the enumeration over five-multisets complete,
   and do E03/E04 establish the lemma's first two sentences?
3. The inequality certificate `nonneg_poly` / `positive_rational`: is it
   sound (can it ever certify a false inequality)? Are the domains (lower
   bounds) used for each item the ones the paper's hypotheses give?
4. The toy-grid items (G06-G09, N02, F04) and the trees (T03-T05): do they
   faithfully implement the construction in the TeX? Is the d = 2 auxiliary
   tree built as trees.tex:56-89 says?
5. The row-text item X01 and the threshold claims (G03, S07, K02): is it
   correct that the destination row's "d >= 72K" understates the paper's
   binding condition d >= max{72K, 120K/rho} = 960K at rho = 1/8? Check this
   against instance.tex:33-37, soundness.tex:287-349 and
   consequences.tex:9-23 carefully, and say whether the README/PR wording is
   neutral and accurate. Is the "factor-2 margin" observation (60K/rho
   suffices) right?
6. The negative controls: does each fail for the stated mathematical
   reason, and is any control vacuous? Would any plausible error in the
   paper's arithmetic pass undetected?
7. The independent implementation: is it genuinely independent in method,
   and does it check the same statements?
8. Anything in the TeX's arithmetic that you believe is wrong, including
   typos or convention issues, with an exact reproducer.
9. Overclaiming in README.md, PR-BODY.md or HANDOFF.md (scope, novelty,
   the relation to the Lean formalization, review labels).

You may run the programs read-only, for example:
  uv run --no-project --python 3.13 --with sympy==1.14.0 python check.py
(they write only to stdout). Classify each finding as [major], [minor] or
[note]. Be concrete and brief; give a reproducer for any claimed error.

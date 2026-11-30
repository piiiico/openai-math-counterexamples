You are an independent reviewer of an exact-verification evidence packet. Work read-only. The packet is the directory research/family359_pinching_algebra/ of this repository. It audits the explicit algebra of sections 07-09 of the paper "A negatively pinched Kahler threefold without bounded holomorphic coordinates" (TeX in research/family359_pinching_algebra/source/build/sections/07-hartogs-metric.tex, 08-curvature.tex, 09-pinching.tex).

Files to review: identities.json (the ledger, 44 checked items and 10 not-checked items), check.py (implementation 1), independent/independent_check.py and independent/TASK.md, independent/NOTES.md (implementation 2, written from TASK.md and the TeX only), test_check.py, reproduce.sh, logs/controls/.

Please:
1. Compare every ledger item against the TeX at its file:line. Report any item whose "statement" misquotes the TeX, whose location is wrong, or whose "verified_form" checks something weaker than or different from what the TeX states. Report any explicit finite identity or inequality in sections 07-09 that the curvature and pinching computation uses but the ledger neither checks nor lists as not checked.
2. Hunt for checks that are vacuous or restate the expected answer: a check that compares a formula with itself, builds the expected value from the claim it is testing, cannot fail, or whose certificate does not imply the inequality. Name the function and line in check.py or independent_check.py.
3. Check the negative controls: does each mutate a hypothesis or printed value with real mathematical meaning, and do the failing items make sense?
4. Check the conventions: the index convention g^{p ebar} (08:67-70), the normalization of the vertical index, the definition of H_T and of a_P, b_P, m_P.
5. Anything in the TeX that looks wrong, with a minimal exact reproducer.

Give a numbered list of findings, each with severity (high / medium / low), file and line, and a concrete suggested fix. Say plainly when you find nothing in a category.

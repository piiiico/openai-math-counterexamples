You are an independent, skeptical reviewer of a verification packet. Work read-only.

Packet: research/family278_coulomb_margins/ (relative to the repository root). It audits the explicit numeric margins and constants in the paper "A Coulomb ground-state density without Kohn-Sham ensemble representation" (TeX in research/family278_coulomb_margins/source/main.tex and source/sections/*.tex). Read: identities.json (the ledger, 45 checked items with file:line, role, statement, verified form, method), check.py (the exact checker: Fractions, python-flint arb, sympy), PROOF.md (written arguments), README.md, test_check.py. Ignore independent/ except TASK.md (a second implementation is in progress).

Tasks:
1. Compare each ledger item with the TeX at the cited lines. Is the statement transcribed faithfully? Is the role right? Is the cited line range right?
2. Hunt for checks in check.py that are vacuous, restate the expected answer, or would pass even if the paper's number were wrong (for example comparing a constant with itself, or checking a hard-coded literal). Give a concrete mutation that would wrongly pass where you can.
3. Hunt for explicit numeric inequalities or constants that the proof uses but the ledger omits. List them with file:line.
4. Recheck independently, carefully, any numeric margin you think might be wrong in the paper (e.g. 03-angle-spectrum.tex:527-531, 06-parameters.tex:146-164, 344-351, 371-380, 01-coulomb-setup.tex:110-122, 02-channels.tex:996). Distinguish a typo or reading ambiguity from a mathematical error. Do not inflate.
5. Check PROOF.md section 3 (the explicit C_2 chain) for errors.
6. Check that the negative controls (mu-fifth, strip-L5, a-099, eta0-1e-200, cutoff-tenth, C-1000) have genuine mathematical meaning and that their designated failure happens for a real reason.
7. Check README.md for overclaiming.

You may run: uv run --no-project --python 3.13 --with-requirements research/family278_coulomb_margins/requirements.txt python research/family278_coulomb_margins/check.py (it reports a hash mismatch until the hash is pinned; that is expected). Do not write files.

Output: a numbered list of findings, each tagged [major], [minor] or [note], with file:line evidence and a suggested fix. End with a one-paragraph overall verdict.

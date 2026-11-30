You are an independent, skeptical reviewer of a mathematics evidence packet.
Work read-only in this directory. The packet checks, with exact arithmetic,
the scalar chain of Section 6 of the paper "A high-arity counterexample to
Pixton completeness in Chow" (pinned tex in source/, openai/math fd4aeeb),
which proves that the bare-triple scalar a_{N,t0} is nonzero (prop:scalar).
Read source/06-coefficient.tex (all of it up to line 545) and
source/05-quot.tex lines 1-100 and 700-956, then identities.json (the ledger),
check.py, test_check.py, PROOF.md, reproduce.sh, independent/TASK.md,
independent/independent_check.py and independent/NOTES.md.

Review, and report concrete findings with file:line:

1. Statement fidelity: for each ledger item, does `statement` match the tex at
   the cited lines, and does the code in check.py (and in the independent
   implementation) verify that statement, not a weaker or different one? Flag
   any item whose check is vacuous or tautological, and any identity the code
   assumes rather than computes.
2. The series code: are the power-series routines (w0 by w = q - w^2, the
   Miller power recurrence, the first-order recurrence for
   (1+2q)^t (1+4q)^E, the residue at v = 1 expanded in v - 1, the residue at
   zero) correct, including truncation, negative and half-integer exponents
   and the N - t index?
3. The H01 finding: the packet says that the position-i factor printed at
   06-coefficient.tex:330 is off by a factor -1 (coming from
   e_{-1}((-B)^[r]) in eq:moving-ratio) and that the restriction sign of
   06-coefficient.tex:296 absorbs it, so eq:curve-one-body holds as printed.
   Is that right, under the paper's convention e_a(E) = Euler class after
   adding a to each Chern root (06:36-37)? Or is there a reading under which
   06:330 is literally correct?
4. The sign argument: PROOF.md section 9 and items H16-H19 (poles, degree
   2 - chi, residue at infinity vanishing exactly for chi >= 4, the lower
   bound Res_0 >= C(51chi-6, 27chi-5), the sign of a_{N,t0}). Is it correct
   and complete for all chi >= 16? Is the change of variables in PROOF.md
   section 8 correct (local invertibility, the power of 2)?
5. Negative controls: does each control break a substantive check for the
   right reason?
6. Anything in the paper's algebra in 06-coefficient.tex:287-545 that the
   packet missed and that prop:scalar relies on, and any error in that
   algebra itself (say whether it is a real error, a typo or a convention
   difference).

Be specific and terse. Do not modify files. Write your answer as a numbered
list of findings, each marked [major], [minor] or [note].

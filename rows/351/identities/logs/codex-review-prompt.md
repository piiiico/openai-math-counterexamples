You are an independent, skeptical reviewer of a mathematics evidence packet.
Work read-only in this directory. The packet checks, with exact symbolic
computation, the algebraic identities and inequalities of the paper "A closed
Ricci flow with bounded scalar curvature and finite-time curvature blowup"
(pinned tex in source/, openai/math fd4aeeb). Read source/02-construction.tex
to source/06-barriers.tex, identities.json (the ledger), check.py,
test_check.py, PROOF.md and reproduce.sh.

Review, and report concrete findings with file:line:

1. Statement fidelity: for each ledger item, does `statement` match the tex at
   the cited lines, and does the code in check.py verify that statement (not a
   weaker or different one)? Flag any item whose check is vacuous or
   tautological (e.g. compares a quantity with itself), and any identity the
   code assumes rather than computes.
2. The Ricci code: is the coordinate computation (Christoffel, Riemann sign
   convention, Ricci contraction, Laplacian) correct, and does the jet calculus
   (Dx, Dt from d/dt g = -2 Ric, the r-coordinate chain rule) correctly encode
   the paper's conventions (s arclength, time derivatives at fixed x vs fixed
   r)? Is any formula used as an input that should have been derived?
3. Inequalities and thresholds: are the certificates and the integer threshold
   arguments (q >= 12 for 2 < d < 5/2, q >= 29 for the margin with C = 0,
   q >= 3, q >= 2, q >= 4, q >= 16, even k >= 4) correct and complete? Is
   PROOF.md correct, in particular sections 1 (Cartan), 2, 4 (Gershgorin
   constant) and 5?
4. Negative controls: does each control break a substantive check for the
   right reason, rather than a trivial one?
5. Anything in the paper's algebra that the packet missed and that the main
   theorem relies on, and any error in the paper's algebra itself (say whether
   it is a real error, a typo or a convention difference).

Be specific and terse. Do not modify files. Write your answer as a numbered
list of findings, each marked [major], [minor] or [note].

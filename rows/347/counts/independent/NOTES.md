# Notes on the independent checker for row 347

## Provenance and status

This checker was written with Anthropic Claude (Claude Code). It was written
from `TASK.md` and the six TeX files in this directory only (`introduction.tex`,
`morse.tex`, `geometry.tex`, `dynamics.tex`, `counts.tex`, `handles.tex`, openai/math
commit fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb). No other checker and no other
file of the packet was read. `../requirements.txt` was used only to run the
program.

The result is finite exact computation plus an AI reading of the TeX. It is not
a human review. A passing run does not establish that the TeX statements are
faithful to the paper's intent beyond the items listed in `TASK.md`.

## Result

- All 41 items hold.
- Pinned summary hash:
  `21c26c03eca07911f2a248cb84b0032e39a3193daa990c4fd96e69d6355fe10b`.
- `output.txt` is the exact stdout of a normal run. It ends with `RESULT: holds`,
  and the exit status is 0.
- The run under `python -O` gives byte-identical output.
- Runtime: about 2 to 4 seconds of wall time for a normal run, including uv start-up.
  Each control run takes about 2 to 3 seconds.

Command:

    uv run --no-project --python 3.13 --with-requirements ../requirements.txt python independent_check.py

## General design

- Arithmetic is exact everywhere: Python integers, `fractions.Fraction`, and
  small own types. No verdict uses floating point.
- There is no `assert` statement. Each item records explicit checks.
- Every item runs inside a `try` block. A mathematical mismatch makes the item
  fail. Any unexpected exception is recorded as a failure with its type and
  message, so no traceback is printed.
- A shared computation that cannot be completed raises an internal `Missing`
  exception. Items that need it are reported as `skipped` in a comment line,
  and their verdict line says `fails`. This path never triggers in the normal
  run or in the six controls. I exercised it in a scratch fault-injection run,
  with a non-simplicial map in place of `Z_3`. That run printed `skipped` lines
  for the dependent items and no traceback.
- Building blocks are computed from the (possibly mutated) hypotheses, not
  copied from the TeX. The TeX values are comparison targets only. See
  "Deviations" below.
- Diagnostic lines come after the `summary_sha256` line and start with `#`.
  They contain no timings and no paths.

## Methods by item group

### Integer Smith normal form (all invariant factors)

`smith_invariants` stores a sparse integer matrix as a dictionary of rows and
a dictionary of columns. It repeats these steps:

1. Choose a nonzero entry of least absolute value as the pivot.
2. Clear the pivot column with row operations, using floor division. If a
   remainder is nonzero, it is smaller than the pivot and becomes the new
   pivot.
3. Clear the pivot row with column operations in the same way.
4. If the pivot does not divide some remaining entry, add that entry's row to
   the pivot row and go back to step 3.
5. Record the absolute value of the pivot and delete its row and column.

The absolute value of the pivot strictly decreases whenever the pivot moves,
so the loop ends. The program checks that the recorded diagonal is a
divisibility chain.

Every invariant-factor computation uses this one routine. That includes the
per-degree torsion groups at m = 1..5. For those, the program builds the
diagonal relation matrix of all cyclic summands of the degree (order 0 for a
free summand) and runs the general SNF on it. There is no gcd/lcm pairing of
diagonal entries anywhere. Item S02 also compares the SNF of `Z_p - I` with
the determinantal divisors (gcd of entries, then |det|). In a scratch test
(not shipped), the routine agreed with brute-force determinantal divisors on
400 random integer matrices of size up to 4 x 4.

### Quantities affine in m

Class `Aff` holds a pair (c0, c1), meaning c0 + c1 m. A product of two
m-dependent quantities raises an error, because such a product would not be
affine. A degreewise maximum must be one of its arguments for every m >= 1.
The program tests this with `c1 >= c1'` and `value(1) >= value'(1)`. If no
argument dominates, the result is reported as missing rather than guessed.

Graded groups are dictionaries {degree: {order: multiplicity}}, with order 0
meaning Z. The Kunneth formula runs on cyclic summands with Z written as Z/0.
Then Z/a (x) Z/b = Z/gcd(a, b) covers all four tensor cases, and
Tor(Z/a, Z/b) = Z/gcd(a, b) for a, b > 0 (else 0). The Tor part is returned
separately, so K02 can check that it is empty.

The symbolic X_m is H(CP^9) plus m times the shifted homology of each center.
The explicit X_m for m = 1..5 is built independently, by applying the blow-up
formula 2m times in succession. C_m and M_m come from the Kunneth formula with
CP^1 and Y. Each m-affine count (ranks, primary multiplicities, generator
counts, lambda, index counts, field Betti numbers, aggregated parity groups)
is compared with the explicit SNF data at m = 1..5.

### S01 to S04: the lattice action and the deck group

- `Z_p` is the matrix of multiplication by zeta_p in the lattice basis
  (1, omega). It is derived from omega^2 = -1 (p = 2) and
  omega^2 = -1 - omega (p = 3). zeta_2 = -1 and zeta_3 = omega.
- S01 also computes the order of sigma_p as the least k with k/p integral and
  `Z_p^k = I`.
- S03 models a, d and t_lambda as exact affine maps of Q^4 with Fraction
  entries. It checks the stated relations by composing these maps. The
  relation rows of the abelianization are read off from the computed
  conjugates a t_l a^-1 and d t_l d^-1, not typed in. I added the relation
  t_1 t_2 = t_2 t_1, which gives a zero row.
- S04 takes rank H_1 = 2 from the S03 abelianization. It takes rank H_3 from
  Poincare duality and solves the Euler characteristic equation for rank H_2.

### S05: a triangulated torus and the mapping torus

- Torus: the n x n grid on R^2/(nZ)^2 in scaled coordinates, for n = 3 and
  n = 4. Each unit square is cut along (1, 1).
- Cells are ordered simplices:
  - edges [b, b+d] for d in {(1,0), (0,1), (1,1)};
  - triangles L = [b, b+e1, b+e1+e2] and U = [b, b+e2, b+e1+e2].
- These orderings are compatible. The program checks that every face of an
  ordered triangle is an ordered edge with sign +1.
- Simplicial-complex checks:
  - each simplex has distinct vertices;
  - simplices are determined by their vertex sets;
  - every edge lies in exactly two triangles;
  - the Euler characteristic is 0;
  - the boundary squares to zero;
  - the homology of the torus is Z, Z^2, Z.
- Invariance check:
  - apply `Z_p` to the lifted vertices of each simplex in Z^2;
  - identify the image as the unique translate of an edge direction or a
    triangle shape;
  - the sign is the parity of the vertex permutation into the canonical order;
  - check that the induced cell map is a bijection in dimensions 0, 1 and 2;
  - check that it commutes with the boundary (a chain map).
- A linear map that does not preserve the triangulation makes the
  identification fail. This was tested in scratch with the Anosov map
  [[2,1],[1,1]].
- Mapping torus: cells e x {0} and e x (0,1). The boundary is
  d(e x I) = (de) x I + (-1)^dim(e) (phi(e) - e).
- The product with the circle (one 0-cell, one 1-cell) uses
  d(a x b) = da x b + (-1)^|a| a x db.
- For n = 3 the complex of S_p has 9, 45, 81, 63 and 18 cells in degrees 0..4.
- Homology comes from the SNF of each boundary matrix. Both grid sizes give
  the same answer.
- In scratch tests, the same code gave T^3 and T^4 for the identity map. It
  gave the expected torsion for -I, zeta_3 and zeta_6.

### S06 to B02: centers, projection and blow-up bookkeeping

- Z_3 is the Kunneth product of its factors. Its dimension is the sum of the
  factor dimensions.
- The 3-torsion multiplicities are read from the computed groups. The SNF in
  each degree confirms that all torsion of Z_3 is a sum of copies of Z/3.
- P01, B01 and H02 are finite integer loops over the stated ranges. P01 also
  has a linear argument in d, written as affine functions of d.

### X01 to X04, Y01 to Y03, K01 to K08, T01 to T08, R01, R02: counts

These items all use the shared symbolic and explicit groups described above.

- The half-turn data (Y01) is computed in Q/Z exponent arithmetic. A point of
  a chart is fixed by x -> lambda x if and only if (lambda - 1) x = 0. The
  weight in the chart at infinity is derived by inverting the character,
  because that chart's coordinate is 1/z.
- The four fixed centers from Y01 are also the blow-up centers of Y. Their
  number gives the factor 4 in T03.
- T04 reduces the ratio by the content gcd. It checks that numerator and
  denominator have no common root (n0 d1 - n1 d0 != 0). The condition
  "ratio >= delta exactly when m >= 1 over integers m >= 0" becomes
  beta < 0 <= alpha + beta and alpha >= 0, where
  ratio >= delta  <=>  alpha m + beta >= 0. It is also checked at m = 0..5.
- T07 uses own univariate polynomials with Fraction coefficients. It uses
  sympy for nothing.
- R02 takes the normal degree -1 of an exceptional line from
  geometry.tex:252 (normal bundle O(-1)). It takes the tangent degree 2 as
  chi(CP^1), computed from the CP^1 homology.

### M01 to M03, H01, H02, D01: the general lemmas

- M01 and H01: linear forms in the symbols rho_i, B_i, t_i, as dictionaries,
  for N = 1..8. M01 also checks rank C_i = rho_i + rank B_i + rank B_(i-1) and
  rank B_i >= tau_i on both S05 complexes for both p.
- M02: own Laurent polynomials in named variables. Exact certificates show
  that u_k v_l and T^2 (1 - mu^2) lie in the Lagrange ideal. Substituting
  mu = 1 or mu = -1 shows that the u block or the v block must vanish.
  Explicit critical points give the values T^2 and -T^2. Together with
  Q = T^2 - 2|u|^2 + (constraint), this solves the real system for T > 0.
  As an independent cross-check, a sympy Groebner basis over Q[u, v, mu, T]
  confirms membership of T^2(mu^2 - 1), u_k v_l, T^2(mu - 1) + 2|u|^2 and
  -T^2(mu + 1) + 2|v|^2.
  - Method note: sympy's `solve` returned no solutions for the
    positive-dimensional cases (1,2), (2,1) and (2,2). sympy's `nonlinsolve`
    returned only one of the two branches for (1,2) and (2,1). So neither was
    used.
- M03 and D01: Laurent-polynomial identities, including a certificate
  cR - (L + C(K0/R + 2L)) = [cR - (L + C K0 + 2CL)] + C K0 (1 - 1/R). These
  are backed by exact rational sample grids.

## Deviations from TASK.md

1. TASK.md (Conventions) names the TeX homology of S_p and of Y as the
   building blocks. The checker instead uses the homology of S_p computed by
   the S05 chain complex and the homology of Y computed by the blow-up formula.
   These equal the TeX values whenever S05 and Y02 hold, so the normal run is
   unaffected. Under `zeta6-action` and `blowup-c-shifts` the mutated
   building blocks propagate downstream. This is why those controls make many
   items fail.
2. X02 uses the configured blow-up shift range for its first factor. Under
   `blowup-c-shifts` the first factor becomes u + ... + u^5, so X02 also fails
   there.
3. T05 is a statement about the printed formula with the constants 80 and
   1968. It does not use the computed lambda(M_m), so it holds under every
   control. K06 separately checks that lambda(M_m) = 80 + 1968m.
4. Some items carry extra sub-checks that follow from their cited lines:
   - S01: the order of sigma_p;
   - S05: the simplicial-complex, chain-map and grid-size agreement checks;
   - S06: that the top homology degree equals 2 dim;
   - X04 and T01: no homology outside 0..D.
   All of them hold in the normal run.

## Negative controls

Each control was run under `python` and `python -O` through the uv command.
In every case the exit status is 1 in both modes, the output is
byte-identical between the modes, `RESULT: fails` is printed, and no
traceback appears. No item is skipped. The intended line
`# intended rejection: <ID> fails` is printed for all six.

| Control | Intended | Exit (python / -O) | Items that fail |
| --- | --- | --- | --- |
| zeta6-action | S02 | 1 / 1 | S01 S02 S03 S05 S06 X02 X03 K02 K03 K04 K05 K06 K07 K08 T02 T03 T04 T06 T07 R01 R02 (21) |
| blowup-c-shifts | X01 | 1 / 1 | B02 X01 X02 X03 X04 Y02 Y03 K02 K03 K04 K05 K06 K07 K08 T01 T02 T03 T04 T06 T07 T08 R01 R02 (23) |
| drop-P1xP1 | X02 | 1 / 1 | S06 B02 X01 X02 X03 K02 K03 K04 K05 K06 K07 K08 T02 T03 T04 T06 T07 R01 R02 (19) |
| sum-primes | K08 | 1 / 1 | K01 K03 K04 K05 K06 K07 K08 T02 T03 T04 T06 T07 R02 (13) |
| mod2-grading | K05 | 1 / 1 | K05 K06 K08 T02 T03 T04 T06 T07 R01 R02 (10) |
| delta-127 | T04 | 1 / 1 | T04 (1) |

What each control does to the key numbers:

- zeta6-action:
  - Z_3 - I becomes [[0,-1],[1,-1]], with determinant 1 and SNF (1, 1).
  - The S05 complex gives H_*(S_3) = Z, Z^2, Z^2, Z^2, Z, with no torsion.
  - With no 3-torsion, lambda(M_m) - 4 lambda(C_m) = 0.
- blowup-c-shifts:
  - b(X_m) becomes 10 + 216m.
  - Y gets ranks 1, 0, 6, 0, 5, so b(M) is no longer 4 b(C).
- drop-P1xP1:
  - Z_3 = S_3 has codimension 7, and the X02 product becomes u + ... + u^6.
  - The gap becomes 0.
- sum-primes:
  - sum t_i becomes 112m and 448m, and the gap becomes 0.
  - K01 fails as well, since the count is a + b.
- mod2-grading:
  - sum t_i becomes 64m and 256m. lambda(C_m) becomes 20 + 480m and
    lambda(M_m) becomes 80 + 1920m.
  - R01 and R02 fail only because their comparison uses the fixed-point count
    4 lambda(C_m), which changes.
- delta-127: m/(5 + 123m) >= 1/127 is equivalent to 4m >= 5, that is m >= 2.
  So the item fails at m = 1.

## Observations on the TeX

No item, as written in TASK.md, fails on the TeX. I found no mathematical
error. The points below are ambiguities, a missing file, or hypotheses
stronger than the arithmetic needs.

1. TASK.md item T06 cites `main.tex:44-48`, which was not provided. I used the
   theorem statement in introduction.tex:37-52, which states delta = 1/128
   and the inequality Fix <= (1 - delta) SM.
2. dynamics.tex:246-250 lists the circle weights (1,1), (1,-1), (-1,1),
   (-1,-1) without saying which center has which. TASK.md fixes the order
   (0,0), (0,inf), (inf,0), (inf,inf). With the chart convention of
   dynamics.tex:246-247 (z near 0, 1/z near infinity), that is the natural
   reading, and the checker derives it. The relative weights and the
   half-turn conclusions do not depend on the order.
3. Dimension hypothesis. morse.tex:161-162 and handles.tex:5-6 assume D >= 9.
   The handle arithmetic checked in H02 (handles.tex:56, 62-63, 181) holds
   for every D >= 7. The binding condition is 2 + 2 + 1 - (D - 1) < 0 at
   handles.tex:181. Only the stated margin "D - 1 >= 8" (handles.tex:184)
   needs D >= 9. This is a hypothesis stronger than needed, not an error. The
   paper applies the theorem at D = 20 and 22.
4. morse.tex:143-153 says "for sufficiently large R" without a threshold. The
   bound |h| <= K0 + L|z| forces K0 >= 0 (take z = 0), and the step
   K0/R <= K0 needs R >= 1. With the explicit threshold from TASK.md
   (R >= 1 and R > (L + C K0 + 2CL)/c), the inequality holds. The threshold
   is also at least the critical radius L/c, which the argument implicitly
   needs.
5. geometry.tex:104-115 presents the deck group through the relations of a,
   d and t_lambda. The commutation of the lattice translations is implicit,
   because lambda -> t_lambda is a homomorphism. It contributes only a zero
   row to the abelianization.
6. R02 depends on two inputs that the checker takes from the TeX rather than
   from a geometric model: the normal degree -1 of an exceptional line
   (geometry.tex:252, counts.tex:161-163), and the fact that {x} x E is a
   sphere in pi_2. With those, N = 1 and the grading is modulo 2, as stated.
7. A remark, not an issue: the characteristic-3 Betti number 80 + 1920m
   (counts.tex:145) equals the cyclically graded integral bound 80 + 1920m
   (counts.tex:170). This is not a coincidence. In each parity the aggregated
   3-primary count (128m) dominates the 2-primary count (96m), so the
   aggregated generator count equals the 3-primary count.

## Files

- `independent_check.py`: the checker.
- `output.txt`: stdout of the normal run.
- `NOTES.md`: this file.

## Post-review change (by the coordinating agent, 2026-12-05)

After the OpenAI Codex review (`../REVIEW.md`, finding 12), the
coordinating agent, not the author of this checker, changed one condition
in `run()`. A control now prints `# intended rejection: <ID> fails` only
when the intended item failed with a recorded mathematical mismatch, not
when it was skipped or raised an unexpected exception. Otherwise it prints
`DID NOT FAIL` with the status. No computation changed. The normal output
and all six control outputs are byte-identical to the records made before
the change.

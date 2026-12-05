# Independent checker for row 195: notes

## Provenance

- Written with Anthropic Claude (Claude Code) on 2026-12-05, from `TASK.md`,
  `paper.tex` and `surface.tex` in this directory only. No other checker,
  packet file, repository file or web source was read. `../requirements.txt`
  was used only to run the program; the program imports nothing outside the
  Python standard library (no sympy, no mpmath).
- Source: openai/math commit `fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb`,
  directory
  `preprints/A-Complete-Local-Domain-Without-a-Small-Cohen-Macaulay-Module-September-23-2026/build/`.
- Input SHA-256: `paper.tex` `76d8de92a9ef5850d2f6f185812051aeedfa100885f96fe93ef9cd7b5d94dea0`,
  `surface.tex` `efc4a3511aab3c9271ae7aeaa2dede4412b47ebc2ecfb7466123c72156a5f9c4`,
  `TASK.md` `2215df17a39673a19d91251a49b6ab23ed6a75a07d4ea7e364047a2f27838936`.
- Program: `independent_check.py`, SHA-256
  `121f53642e43de44e9780bff467dd2a3e96404c8f32b3f58224812593ad84cdc`.
  Interpreter: CPython 3.13.15 (via `uv`).
- Kind of evidence: finite exact computation and exact polynomial identities,
  checked by AI-written code. This is not human review and not a formal
  (kernel-checked) proof. The geometric premises listed below are taken from
  the paper and from TASK.md; the program does not prove them.

## Result

- All 34 items hold.
- Pinned summary hash (`PINNED_SUMMARY_SHA256`):
  `cf3fb197b7e5f67275ae190210fbcd850710a4c662a87acd07b968fce3fc87bb`.
- `output.txt` is the exact stdout of a normal run (68 lines, SHA-256
  `0bbae0a3e2c11a55d1270e21ea1550692cda991b8b2f73e909c0fdf6b19221f8`).
  It ends with `RESULT: holds`.
- `python` and `python -O` both exit 0, and their stdout is byte-identical.
  Neither writes anything to stderr.

Run commands (from this directory):

    uv run --no-project --python 3.13 --with-requirements ../requirements.txt python independent_check.py
    uv run --no-project --python 3.13 --with-requirements ../requirements.txt python -O independent_check.py
    uv run --no-project --python 3.13 --with-requirements ../requirements.txt python independent_check.py --negative-control NAME

## Runtimes

Wall time per run, including `uv` start-up, on the development machine:
normal run 0.71 s (`-O`: 0.72 s); each control run 0.72 to 0.76 s in either
mode. The checks themselves take about 0.6 s in process. The budget was about
30 s.

## Negative controls

Every control was run under `python` and `python -O`. All 14 runs exited 1,
printed `RESULT: fails` and the intended-rejection line, and wrote nothing to
stderr (no traceback). For each control the stdout of the two modes is
byte-identical.

| Control | Exit (std / -O) | Intended rejection line | Items failing by mismatch | Items skipped |
| --- | --- | --- | --- | --- |
| `collinear-triple` | 1 / 1 | `# intended rejection: B05 fails` | B05 | A02 |
| `no-exceptional-branch` | 1 / 1 | `# intended rejection: B06 fails` | B06, C03 | C01, C02, C04, C05, H04, P01, P02, A01, A02, A03, A04, A05 |
| `full-ramification` | 1 / 1 | `# intended rejection: C01 fails` | C01 | C02, C05, H04, P01, P02, A03, A04, A05 |
| `stratum-degree` | 1 / 1 | `# intended rejection: C04 fails` | C04 | C05, H04, P01, A03, A04, A05 |
| `todd-P2` | 1 / 1 | `# intended rejection: O04 fails` | O04 | O05, O07, O10 |
| `interval-two` | 1 / 1 | `# intended rejection: O09 fails` | O09 | O10 |
| `exponent-five` | 1 / 1 | `# intended rejection: P01 fails` | P01, P02, A03, A05 | none |

The recorded mismatches are the expected ones. For example, `collinear-triple`
gives determinant 0 for (p1, p2, p4) and lines 1, 3, 5 through three of the
points; `full-ramification` gives K_X multiplier `1` against the target
`1 - 2/n`; `stratum-degree` gives c_2/d = 2 + 5/n against 2 - 10/n + 15/n^2;
`todd-P2` gives linear coefficient 1 + m against 3/2 + m (and the Todd class
used differs from the one derived from x/(1 - e^-x)); `interval-two` gives a
maximum weighted variance 1 against 1/4; `exponent-five` gives H^2 = 625
against 1715.

The intended-rejection rule follows TASK.md: the named item counts only if it
ran, raised no exception, and recorded at least one mathematical mismatch. A
skipped item or an item that raised an exception prints
`# intended rejection: <ID> DID NOT FAIL (skipped|error|holds)` and the run
exits 2 (see "TASK.md ambiguities").

A throwaway mutation harness, kept outside this directory and not part of the
deliverable, imported the program and changed one target or one premise at a
time (22 mutations, for example K_B, the opposite pairs, a figure label swap,
an open inner cycle in the figure, p4 on the line p2p3, the Delta target, a
forced rank 4 in K01, the sign of one paper vector in one numbering, e(P^2),
a wrong total transform, the printed 39 and 1715, K_X = 4H, the ideal-point
value, a wrong ch(O(a)), a wrong Gram entry, the variance and obstruction
constants, the A03 and A05 n = 7 numbers, and chi(O_B)). Each mutation made
its intended item fail through a recorded mismatch.

## Arithmetic and data structures

All arithmetic is `int` and `fractions.Fraction`. The coefficient constructor
of every algebraic type rejects floats with `TypeError`, so a float cannot
enter a verdict. There are no `assert` statements; every check records an
explicit mismatch. No sympy.

- `LPoly`: Laurent polynomials in n with Fraction coefficients, that is
  Q[n, 1/n]. A "polynomial in n" is an element with only nonnegative
  exponents; a "polynomial in t = 1/n" is an element with only nonpositive
  exponents (t^k is stored as n^-k). This one ring holds both kinds of
  quantity, so d = n^5 times a polynomial in t is an ordinary product, and the
  canonical tokens are read off with a check that the exponents have the
  right sign. "Symbolic in n" means equality of coefficient dictionaries; both
  sides are also evaluated at n = 7, as TASK.md asks.
- `MPoly`: multivariate polynomials, a dict from sorted tuples of
  (symbol, exponent) to Fraction, with addition, multiplication, powers,
  equality, coefficient extraction and substitution.
- `RatFunc`: a quotient of two MPolys. Equality is the exact polynomial
  identity num1 * den2 - num2 * den1 = 0. Monomial denominators are reduced.
  Every verdict on a rational identity rests on this polynomial identity;
  rational sample points are used only in O03 and O10, in addition.
- `Chow`: the truncated Chow ring of a smooth projective surface with
  Q-coefficients, (rank, divisor part, degree of the zero-cycle part), with a
  symbolic Gram matrix on the divisor basis. It computes ch(L) = exp(D),
  products of Chern characters with Todd classes, and twists, on P^2 (h^2 = 1)
  and on X (basis c_1(G), K_X, H).
- Pic(B): integer 5-vectors in the basis (l, e1, e2, e3, e4) with the form
  diag(1, -1, -1, -1, -1). Classes in Pic(B) (x) Q(n) are 5-vectors of LPoly.
  A Q-divisor (1/n) pi^* D is represented by the class D/n, and
  intersections on X are d times intersections on B (the projection-formula
  premise of TASK.md).

## Method per item

Each item compares the computed value with a target transcribed from the TeX
(or, where the TeX prints no number, from TASK.md), and cites its TeX lines in
a comment.

- B01 (surface.tex:28-34, 62). Checks the form on the basis (l^2 = 1,
  l.e_i = 0, e_i.e_j = -delta_ij). Derives K_B independently by adjunction: a
  general line and each e_i are smooth rational curves, so C^2 + K.C = -2 on
  each basis vector; solving gives (-3, 1, 1, 1, 1), which is compared with
  the printed K_B. Then K_B^2 = 5, e_i^2 = -1, K_B.e_i = -1, their sum -2, and
  the parity condition D^2 = K_B.D (mod 2) on the five basis vectors.
- B02 (surface.tex:35-43, 59). L_a = l minus e_k for each point p_k on line a
  (multiplicity one). Checks T_a = L_a + e_i + e_j has class l, L_a^2 = -1,
  K_B.L_a = -1, three lines through each p_i, and computes the opposite pairs
  (disjoint endpoint sets): (1,6), (2,5), (3,4).
- B03 (surface.tex:44-58, 95-100). Computes all 45 intersection numbers among
  the ten components with the form and compares each with the incidence rule
  (e-L: endpoint; L-L: opposite; e-e: 0). Checks that every number is 0 or 1,
  every row sum and every graph degree is 3, and that there are 15 meeting
  pairs, 12 of type e-L and 3 of type L-L.
- B04 (surface.tex:65-102). The TikZ figure is transcribed by hand into
  Python data: the ten `\coordinate` names, the seven `\draw` paths (two of
  them closed by `--cycle`), and the ten `\node` labels, with L_{ij} mapped to
  the line with endpoints {i, j}. No TeX parsing. The drawn edge set (15
  segments, no repeats, no loops) equals the meeting graph of B03, and every
  vertex has degree 3. (The drawn graph is the Petersen graph.)
- B05 (surface.tex:27-28, 48-55, 287-292). With p1 = (1:0:0), p2 = (0:1:0),
  p3 = (0:0:1), p4 = (1:1:1): the four 3 x 3 determinants are nonzero; each
  line form (cross product of its endpoints) vanishes at exactly its two
  endpoints; two lines with a common endpoint have a nonzero cross product
  proportional to that endpoint; each opposite pair meets at a point that is
  not any p_k; the three such points are distinct; the 6 x 3 form matrix has
  rank 3 (Fraction elimination). Opposite-pair points: (1,1,0), (1,0,1),
  (0,1,1).
- B06 (surface.tex:44-47, 59-63). Sums the classes of the ten components:
  (6, -2, -2, -2, -2), compared with the printed 6l - 2 sum e_i and with
  -2 K_B.
- K01 (surface.tex:117-147, 248-250). The valuation of r_b = l_b/l_6 along
  L_a comes from the incidence orders (ord along L_a of l_b is [b = a]). The
  5 x 5 matrix is compared with the identity; its determinant is 1, so its
  rank is 5 modulo every prime and the degree is n^5, compared with d. For
  the local model, the exponent columns at a generic point of each component
  (entry gcd 1) and at each of the 15 nodes (2 x 2 minor gcd 1) have rank s
  modulo every prime. Then n^(5-s) sheets times local degree n^s equals d,
  and n^(5-s) equals d/n^s, as Laurent polynomials. Given the rank, these
  last identities are close to tautological; the substantive check is the
  rank condition.
- K02 (surface.tex:149-171). For all 720 numberings of the six lines (the line
  numbered 6 is the denominator), computes the valuation vector of
  (r_1, ..., r_5) along each of the ten components from the incidences only
  (along L_a: [b = a] - [6 = a]; along e_i: [p_i on b] - [p_i on 6]). Each
  vector is compared, as an integer vector, with the paper's epsilon_a
  (epsilon_6 = -(1,1,1,1,1)) and w_i = sum over a in I_i of epsilon_a, where
  I_i is the set of numbers of the lines through p_i. Each vector has entry
  gcd 1, and at each of the 15 nodes the ten 2 x 2 minors have gcd 1. The
  largest such gcd over all numberings and nodes is 1.
- C01 (surface.tex:228-233). K_B + (1 - 1/n) Delta is computed as a vector of
  Laurent polynomials. Its multiplier against -K_B is obtained by dividing one
  coordinate and then checking proportionality in all five; it equals
  1 - 2/n, compared with the printed (1 - 2/n).
- C02 (surface.tex:234-237). (K_B + (1 - 1/n) Delta)^2 with the form gives
  5 - 20/n + 20/n^2, compared with 5(1 - 2/n)^2 expanded by the polynomial
  code.
- C03 (surface.tex:239-247). e(B) = e(P^2) + 4 = 7. For each component the
  Euler number is derived by adjunction, -(C^2 + K_B.C) = 2, and the number of
  nodes on it is read from the B03 meeting graph (3). Sum: 10(2 - 3) = -10.
  Nodes: 15. e_c(B minus Delta) = 7 + 10 - 15 = 2. All compared with the
  printed numbers.
- C04 (surface.tex:248-255). c_2 = sum over s of (stratum degree d/n^s from
  K01) times (e_c of the stratum from C03), divided by d: 2 - 10/n + 15/n^2,
  compared with the printed d(2 - 10/n + 15/n^2).
- C05 (surface.tex:256-260). K_X^2/d - 2 c_2/d = 1 - 10/n^2, compared with
  the printed d(1 - 10/n^2).
- H01 (surface.tex:264-309, 326-328). Divisors on B are formal sums over the
  ten components with Laurent coefficients. T_a = L_a plus e_k for each p_k
  on line a. Checks J_a = R_a + F_i + F_j as formal sums, class(T_a - T_6) = 0
  for every a, J_a + J_b = R_a + R_b + E for each opposite pair,
  n H = 3 T_6 - (e1 + ... + e4) as formal sums with H = 3J - E, and that the
  class of nH is (3, -1, -1, -1, -1) = 3l - sum e_i = -K_B.
- H02 (surface.tex:287-304). Each p_i misses exactly three lines; for a line
  missing p_i every component of its total transform has intersection 0 with
  e_i; for different opposite pairs (L_a + L_b).(L_c + L_d) = 0, and each line
  of one pair shares exactly one endpoint with each line of the other.
- H03 (surface.tex:311-325). L_a + L_b has class 2l - sum e for each opposite
  pair; (2l - sum e).e_j = 1 and l.e_j = 0; -K_B = l + (2l - sum e);
  (-K_B)^2 = 5; (-K_B).C = 1 for all ten components.
- H04 (surface.tex:12-18, 264-266, 331-337). With H represented by
  (1/n)(class of nH), H^2 = d (H.H) = 5n^3, compared with both 5d/n^2 and
  5n^3; d(1 - 10/n^2) = n^5 - 10n^3, compared with n^3 (n^2 - 10).
- P01 (paper.tex:633-637). Evaluates the H04, C02, C04 and C05 Laurent
  polynomials at n = 7: H^2 = 1715, K_X^2 = 42875, c_2 = 14749,
  K_X^2 - 2c_2 = 13377, 6H^2 = 10290. Compared with the printed 1715, 13377,
  10290 and 13377 > 10290; also (K_X^2 - 2c_2)/7^3 = 39 = 7^2 - 10, and the
  printed arithmetic 5 * 7^3 = 1715, 39 * 7^3 = 13377, 6 * 1715 = 10290.
- P02 (paper.tex:161-163). The ratio of the K_X class (C01) to the H class
  (H01) is n - 2; K_X - (n - 2)H is the zero vector in Pic(B) (x) Q[n, 1/n];
  at n = 7 the ratio is 5, compared with the printed K_X = 5H.
- O01 (paper.tex:457-465). For N = 1..6, ch(O(a_1) + ... + O(a_N)) is computed
  as a sum of exp(a_i h) in the Chow ring of P^2; c_1 and ch_2 are compared
  with sum a_i and sum a_i^2/2, and v(F) with the population variance, as
  polynomials in a_1..a_N. The twist formulas are derived as ch(F) exp(b h)
  and compared with the ones in TASK.md; v is unchanged both as a rational
  function in (N, b, c_1, ch_2) and after clearing N^2. The ideal sheaf of a
  point: ch = ch(O) - [pt] = (1, 0, -1), v = -2 < 0.
- O02 (paper.tex:493-522). For J = 1..6 layers, ch(F) = N + sum
  (ch(Q_j) exp(h) - ch(Q_j)) is computed in the Chow ring of P^2; it gives
  c_1 = sum n_j and 2 ch_2 = sum (2 c_j + n_j), and no k_j survives. The
  printed identity is checked as a polynomial identity for J = 1..8.
  Exhaustive check: N = 1..4, J = 1..3, n_j in 0..N, c_j in
  {j n_j, j n_j + 1} (2 ch_2 >= sum (2j+1) n_j and v(F) >= 0 in every case).
- O03 (paper.tex:380-381, 419-441). In a symbolic Chow ring on X:
  c_1(G(H)).H = c_1(G).H + rk(G) h (from ch(G) exp(H)), so mu(G(H)) = mu(G) + 1.
  Adding Chern characters along the two exact sequences gives equal ranks and
  mu(E'|_X) = mu(P) + rk(G)/r; also mu(E'|_X) - mu(P) - 1/r = (rk(G) - 1)/r,
  checked nonnegative for rk(G) in 1..5, rk(B) in 0..5.
- O04 (paper.tex:563-580). Hirzebruch-Riemann-Roch on P^2 for
  ch(F) = R(1 + m h + q h^2), R = u h, with td(P^2) = 1 + (3/2)h + h^2:
  chi(F(t))/R equals the printed left side. The Todd class used is also
  compared with (x/(1 - e^-x))^3, computed from the power series. On X, with
  td(X) = 1 - K_X/2 + chi(O_X)[pt] and the symbolic Gram matrix,
  chi(G(tH))/(u h) equals the printed right side. Solving the equation of the
  linear coefficients for m gives mu - k/(2h) - 3/2, compared with
  paper.tex:563-564.
- O05 (paper.tex:580-586). Solving the equation of the constant terms for q,
  substituting the solved m, and forming 2q - m^2 gives exactly the printed
  eq:RR-variance. The completing-the-square step -m^2 - 3m - 2 =
  1/4 - (m + 3/2)^2 is checked separately.
- O06 (paper.tex:588-601). With C = c_1(G)/u - K_X/2 and the symbolic Gram
  matrix: c_1^2/u^2 - c_1.K/u = C^2 - K^2/4 and mu - k/(2h) = C.H/h. The two
  inequalities are reduced to exact identities:
  middle - (last two terms) = (c_1^2 - 2u ch_2)/(u^2 h), which is >= 0 by
  Bogomolov; and (-K^2/(4h)) - middle = ((C.H)^2 - C^2 h)/h^2, which is >= 0
  by Hodge index, where middle = (C^2 - K^2/4)/h - (C.H)^2/h^2.
- O07 (paper.tex:560, 602). From O05 and O06, the bound for v(f_*G) is
  1/4 + 2 chi/h - K^2/(4h) (checked); substituting chi = (K^2 + c_2)/12 gives
  1/4 - (K^2 - 2c_2)/(12h), compared with paper.tex:560.
- O08 (paper.tex:609-615). For k = 1..6 the mixture identity is a polynomial
  identity after w_k = 1 - w_1 - ... - w_(k-1). For k = 1..6 it is also
  checked in the rank form: N = sum u_i h = r h, the normalized c_1 and ch_2
  of the sum are weighted averages with w_i = u_i/r, and v(F) equals the
  mixture expression as rational functions.
- O09 (paper.tex:616-621). The identity about c is a polynomial identity for
  k = 1..6. With width 1 and c the midpoint, the largest squared distance to
  c on the interval is 1/4 (endpoints, by convexity). Exhaustive grid
  (k = 1..3, x_i in {0, 1/4, ..., 1}, weights j/4 on the closed simplex):
  no value exceeds 1/4, the maximum is exactly 1/4, and two endpoints with
  weights 1/2 attain it.
- O10 (paper.tex:622-626, 123-125, 195-199). The lemma bound of O07 plus the
  variance bound of O09, with K^2 = X + 2c_2, equals 1/2 - X/(12h) exactly.
  The constant c in "0 <= bound iff X <= c h" is derived from the rational
  function (c = -B(0,1)/(B(1,1) - B(0,1)) = 6), compared with the printed 6,
  and the exact rearrangement bound = (1/2)(6h - X)/(6h) is checked as an
  identity. The equivalence is also checked at 246 rational sample points,
  including the boundary X = 6h.
- A01 (added). 12 chi(O_B) - K_B^2 = 12 - 5 = 7, compared with 7 and with
  e(B) from C03.
- A02 (added). All 15 pairwise intersections of the six line forms are
  computed and grouped as projective points; the multiplicity of each point is
  the number of forms vanishing there. There are 4 triple points (the p_i) and
  3 double points (the opposite-pair points of B05). e(union) =
  6 * 2 - sum (mult - 1) = 1, so e(P^2 minus the lines) = 2, equal to
  e_c(B minus Delta) from C03.
- A03 (added). chi = (K_X^2 + c_2)/12 and tau = (K_X^2 - 2c_2)/3 are compared
  with n^3(7n^2 - 30n + 35)/12 and n^3(n^2 - 10)/3; both are integers for every
  odd n in 3..199; at n = 7 they are 4802 and 4459. H.K_X is computed from the
  classes of C01 and H01; H^2 - H.K_X = 5n^3(3 - n), even for every odd n in
  3..199.
- A04 (added). (3c_2 - K_X^2)/d = (1 - 5/n)^2; 3c_2 - K_X^2 = n^3 (n - 5)^2
  and K_X^2 = 5n^3 (n - 2)^2 as polynomials; on 3..199 the first is >= 0
  with its only zero at n = 5, and K_X^2 > 0.
- A05 (added). K_X^2 - 2c_2 - 6H^2 = n^3 (n^2 - 40); on 3..199 it is positive
  exactly for n >= 7; the least such integer and the least such prime are 7;
  at n = 7 it is 3087 = 9 * 7^3.

## Premises (from the paper or TASK.md, not proved here)

- The intersection form diag(1, -1, -1, -1, -1) on Pic(B) and
  K_B = -3l + sum e_i (B01 also re-derives K_B by adjunction).
- Intersection numbers between distinct components count meeting points
  (transversality and simple normal crossings, surface.tex:48-53).
- The Hurwitz-type formula K_X ~_Q pi^*(K_B + (1 - 1/n) Delta), the
  projection formula (pi^* D).(pi^* D') = d D.D', the local model of
  `lem:cover-smooth` (surface.tex:117-133: sheet counts and local degrees),
  multiplicativity of e_c over
  finite etale covers, and Chern-Gauss-Bonnet.
- e(P^2) = 3, chi(O_B) = 1, e(P^1) = 2 (used through adjunction).
- The Todd classes td(P^2) = 1 + (3/2)h + h^2 (also re-derived) and
  td(X) = 1 - K_X/2 + chi(O_X)[pt]; ch(O_p) = [pt].
- Bogomolov's inequality, the Hodge index theorem, Noether's formula,
  c_1(Q_j) >= j n_j and 0 <= n_j <= N, and w_i >= 0 with sum w_i = 1.
- In O10, sum w_i v(f_*G_i) is bounded by the common lemma bound because the
  weights are nonnegative and sum to 1.

## Prerequisites (an item whose prerequisite does not hold is skipped)

B02: B01. B03: B01, B02. B04: B03. B06: B01, B02. C01: B01, B02, B06.
C02: C01. C03: B01, B03. C04: K01, C03. C05: C02, C04. H01: B01, B02.
H02: B02. H03: B01, B02. H04: H01, H03, C05. P01: C02, C04, C05, H04.
P02: C01, H01. O05: O04. O07: O05, O06. O10: O05, O06, O07, O08, O09.
A01: B01, C03. A02: B05, C03. A03: C01, C02, C04, H01, H04. A04: C02, C04.
A05: C05, H04. B01, B05, K01, K02, O01, O02, O03, O04, O06, O08 and O09 have
no prerequisites (K01 and K02 work from the incidences, not from B03).

## Where the TeX is wrong, loose or ambiguous

No printed value disagrees with the computation. I found no error. Points of
looseness or of scope:

- surface.tex:35-36 numbers the six lines without fixing an order. K02 checks
  every one of the 720 numberings, and the valuation vectors agree with the
  paper's epsilon/w description for all of them.
- surface.tex:150-163 states the valuation vectors modulo n, in
  U_n = F_n^6/<(1,...,1)>. The integer statement checked here (in Z^5, with
  epsilon_6 = -(1,1,1,1,1)) is stronger. The independence at nodes holds for
  every prime n, because the minor gcd is 1, not only for prime n >= 3.
- The TeX prints no individual values of K_X^2 or c_2 at n = 7. The summary
  values 42875 and 14749 are computed only, and P01 checks only their
  difference against the printed 13377.
- The TeX does not print L_a^2 = -1, K_B.L_a = -1, (-K_B).C = 1 for each
  component, the coordinates of the opposite-pair points, or the A-item
  numbers (chi = 4802, tau = 4459, 3087). Those targets come from TASK.md.
- surface.tex:322 says only that -K_B has positive intersection with every
  integral curve. The check (-K_B).C = 1 for the ten components covers the
  branch components only; positivity on other curves is the paper's argument
  (l nef and positive on nonexceptional curves, 2l - sum e globally
  generated), which is not a finite computation.
- paper.tex:163 writes K_X equiv 5H (numerical equivalence). The computation
  gives the stronger statement that K_X and (n - 2)H have the same class in
  Pic(B) (x) Q[n, 1/n] under the paper's Q-divisor representation, so K_X and
  5H are Q-linearly equivalent at n = 7 (given the paper's premises).
- paper.tex:610 has w_i > 0. The O09 grid uses the closed simplex
  (w_i >= 0). The maximum 1/4 is attained with positive weights as well
  (k = 2, weights 1/2 and 1/2), so the convention does not change the result.

## TASK.md ambiguities and how I resolved them

- `value K_B <5 ints>`: I print the five integers separated by single spaces
  (`value K_B -3 1 1 1 1`), because TASK.md says "joined by commas" for
  `Delta` and for the `line_classes` tokens but not for `K_B`. If the other
  implementation joins them with commas, the summary hashes will differ on
  this line only.
- `value incidence ... <degree>`: the common number of other components that
  each component meets (3). It is printed only if all ten agree.
- `value independence ... <largest minor gcd>`: the maximum, over all 720
  numberings and all 15 nodes, of the gcd of the ten 2 x 2 minors (1).
- "Evaluate at n = 7" for symbolic items: both sides of each Laurent
  polynomial identity are evaluated at n = 7. Under `exponent-five` this
  evaluation is at n = 5; the identities still hold there, so only items with
  printed n = 7 numbers fail (P01, P02, A03, A05).
- `no-exceptional-branch` ("wherever Delta is used"): applied to B06 and to
  C03, where the strata are built from the components of Delta. C01 uses
  Delta through B06 and is skipped. C03 also fails by mismatch.
- `full-ramification` ("wherever K_X is computed"): the coefficient enters
  only in C01. Items that use K_X take it from C01 and are skipped.
- A04 "so it is >= 0 for all n": d(1 - 5/n)^2 = n^3 (n - 5)^2 is negative for
  negative n. I read "all n" as all positive n (the exponent of the cover),
  checked through the factorization and on 3..199.
- O02 "v(F) >= 0" in the exhaustive check uses c_1 = sum n_j and
  2 ch_2 = sum (2 c_j + n_j), the formulas verified symbolically in the same
  item.
- O09 "weights on the simplex grid with denominator 4": the closed simplex
  (zero weights allowed): 1, 5 and 15 weight vectors for k = 1, 2, 3.
- Exit status when a control does not produce its intended rejection
  (skipped, exception, or the item holds): 2, with `RESULT: fails` and
  `# intended rejection: <ID> DID NOT FAIL (...)`. TASK.md does not say. A
  controlled run never prints `RESULT: holds`. An unknown control name or bad
  usage prints `RESULT: fails` and exits 2.
- Diagnostic comment lines (`# <ID> mismatch: ...`, `# <ID> skipped: ...`,
  at most six mismatch lines per item) are printed before the summary block,
  so they never enter the hashed bytes. For a normal run, a hash mismatch adds
  a comment line before `RESULT`.
- K01 "the local model has n^(5-s) sheets": the sheet count is taken from the
  lemma once the rank condition is verified, so that part of K01 is a
  consistency check rather than an independent derivation.

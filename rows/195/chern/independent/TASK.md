# Independent checker task: row 195, the numerical content of "A Complete Local Domain without a Small Cohen-Macaulay Module"

You are writing an independent verification program. Work only in this
directory. Read only the two TeX files here (`paper.tex`, `surface.tex`;
openai/math commit fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb, directory
`preprints/A-Complete-Local-Domain-Without-a-Small-Cohen-Macaulay-Module-September-23-2026/build/`)
and this file. Do not look for, or read, any other checker or any file
outside this directory.

Write `independent_check.py` and `NOTES.md` (method, any deviations, any
place you think the TeX is wrong, loose or ambiguous). Run it with

    uv run --no-project --python 3.13 --with-requirements ../requirements.txt python independent_check.py

(`../requirements.txt` pins sympy==1.14.0 and mpmath==1.3.0). Use only the
standard library. Do not import sympy at all (see "Method requirement").

## Rules

- Exact arithmetic only: integers and `fractions.Fraction`. No floating
  point in any verdict.
- No `assert` in verification logic (must behave the same under
  `python -O`). Use explicit `if not ...: fail(...)`.
- Exit 0 only if every item holds and the printed summary hash equals the
  pinned hash (see "Hash pinning"); otherwise print `RESULT: fails`, exit 1.
  Never a traceback. An item whose prerequisite is missing (because an
  earlier item failed) must be reported as `skipped` in a comment line, and
  its verdict line printed as `fails`. A skipped item, or an unexpected
  exception, never counts as the intended rejection of a control: only a
  recorded mathematical mismatch does.
- Support `--negative-control NAME` for the controls listed below. Each one
  must make its named item fail through a mathematical mismatch, print
  `RESULT: fails` and exit 1, in both `python` and `python -O`.
- Runtime under about 30 seconds.
- Every item compares what you compute with the value printed in the TeX
  (transcribed into your code as a target), not with a value you computed
  a second way only.

## Method requirement (independence)

The other implementation uses sympy (symbolic polynomials in n, symbolic
Gram matrices, sympy matrices). Use different methods:

- Write your own small exact polynomial arithmetic: polynomials in one
  variable with `Fraction` coefficients (for quantities in n, and for
  quantities in t = 1/n), and, where several symbols are needed (items O01
  to O10), your own multivariate polynomial type (a dict from exponent
  tuples to Fraction), with addition, multiplication and equality.
- Represent the Picard lattice of B as integer (or Fraction) vectors with
  your own bilinear form.
- For identities in several free symbols you may, in addition to the
  symbolic check, evaluate at many exact rational points; but the verdict
  must rest on an exact polynomial identity, not on sampling alone.
- Compute the valuation vectors (K02) from the incidence of lines and
  points, not from the paper's formula for w_i; then compare.

## Conventions

- B is P^2 blown up at p1..p4 (no three collinear). Pic(B) has basis
  (l, e1, e2, e3, e4) and intersection form diag(1, -1, -1, -1, -1). Classes
  are printed as 5 coefficients in this basis.
- The six joining lines are numbered by their endpoint pairs in
  lexicographic order: 1 = {1,2}, 2 = {1,3}, 3 = {1,4}, 4 = {2,3},
  5 = {2,4}, 6 = {3,4}. (The paper fixes no numbering; K02 must also be
  checked for every numbering.) L_a is the strict transform, T_a the total
  transform.
- Coordinates for B05 and A02: p1 = (1:0:0), p2 = (0:1:0), p3 = (0:0:1),
  p4 = (1:1:1). A projective point is printed as its primitive integer
  vector whose first nonzero entry is positive, entries joined by commas.
- d = n^5. "Symbolic in n" means an exact identity of polynomials (or of
  polynomials in t = 1/n); check it as such, and also evaluate at n = 7.
- Polynomial tokens: coefficients from the constant term upward, joined by
  commas, with no trailing zero coefficients (the zero polynomial is `0`).
  A coefficient is an integer, or `p/q` in lowest terms with q > 1. For
  example 5n^5 - 20n^4 + 20n^3 is `0,0,0,20,-20,5`, and 5 - 20/n + 20/n^2,
  as a polynomial in t = 1/n, is `5,-20,20`.
- A Q-divisor (1/n) pi^* D on X is represented by the class D/n in
  Pic(B) (x) Q; intersections on X follow the projection formula
  (pi^* D).(pi^* D') = d D.D'. These rules are premises (the paper's), not
  things you prove.

## Items (in this order; verdict "holds" or "fails")

B01 surface.tex:28-34, 62: K_B = -3l + e1 + e2 + e3 + e4 has K_B^2 = 5;
    for each i, e_i^2 = -1 and K_B.e_i = -1, so e_i^2 + K_B.e_i = -2; K_B is
    characteristic: D^2 and K_B.D have the same parity for each basis
    vector D.
B02 surface.tex:35-43, 59: L_a = l - e_i - e_j for line a = {i,j}, so
    T_a = L_a + e_i + e_j has class l; each p_i lies on exactly three of the
    six lines; exactly three opposite pairs (disjoint endpoint pairs), which
    are (1,6), (2,5), (3,4); L_a^2 = -1 and K_B.L_a = -1 for every a.
B03 surface.tex:44-58, 95-100: on the ten components L_1..L_6, e_1..e_4:
    L_a.e_i = 1 if i is an endpoint of a and 0 otherwise; L_a.L_b = 0 if
    a, b share an endpoint and 1 if they are opposite; e_i.e_j = 0 for
    i != j (all from the classes of B01, B02). Every pairwise intersection
    number is 0 or 1; each component meets the others in exactly 3 points
    (sum of its intersection numbers with the other nine); the number of
    meeting pairs (nodes) is 15 = 12 (e-L) + 3 (opposite L-L).
B04 surface.tex:65-102 (the TikZ figure): transcribe the figure's ten
    vertex labels and fifteen drawn edges by hand from the TeX (coordinates
    named outer*/inner*, the \draw commands, and the \node labels; L_{ij}
    is the strict transform of the line joining p_i and p_j). The drawn graph
    must equal the meeting graph of B03 (same 15 edges), and every vertex
    has degree 3.
B05 surface.tex:27-28, 48-55, 287-292: with the coordinates above: no
    three of p1..p4 collinear (all four 3x3 determinants nonzero); each line
    form (the cross product of its endpoints) vanishes at exactly its two
    endpoints among p1..p4; the three lines through each p_i are pairwise
    non-proportional; two lines with a common endpoint meet only at that
    endpoint; each opposite pair meets in a point not among p1..p4; the
    three opposite-pair points are pairwise distinct (print them in the
    order of pairs (1,6), (2,5), (3,4)); the 6 x 3 matrix of the line forms
    has rank 3 (no point lies on all six lines).
B06 surface.tex:44-47, 59-63: Delta = L_1 + ... + L_6 + e_1 + ... + e_4 has
    class 6l - 2(e1+e2+e3+e4) = -2K_B, computed from the classes in B02.
K01 surface.tex:117-147, 248-250: the valuation of r_b = l_b/l_6 (b = 1..5)
    along L_a (a = 1..5) is delta_ab, so the 5 x 5 valuation matrix along
    L_1..L_5 is the identity (independence modulo n-th powers) and the
    degree is d = n^5; for s = 0, 1, 2 the local model has n^(5-s) sheets of
    local degree n^s, total n^5, and the s-branch stratum has a reduced
    inverse image of degree d/n^s (symbolic in n).
K02 surface.tex:149-171: compute the valuation vector of (r_1, ..., r_5)
    along each of the ten components from the incidences (the order of
    vanishing of l_b along L_a is [b = a]; along e_i it is [p_i on line b]).
    Check it equals the paper's vector as an integer vector in Z^5:
    epsilon_a along L_a (epsilon_6 = -(1,1,1,1,1)) and
    w_i = sum over a in I_i of epsilon_a along e_i. Each vector has entries
    with gcd 1 (nonzero modulo every prime). At each of the 15 nodes, the
    two vectors have 2 x 2 minors with gcd 1, so they are independent over
    F_n for every prime n. Repeat for all 720 numberings of the six lines
    (the line numbered 6 is the denominator).
C01 surface.tex:228-233: in Pic(B) (x) Q, with Delta from the ten component
    classes, K_B + (1 - 1/n) Delta = (1 - 2/n)(-K_B), symbolically in n.
C02 surface.tex:234-237: K_X^2 = d (K_B + (1 - 1/n) Delta)^2, computed with
    the intersection form, equals 5d(1 - 2/n)^2.
C03 surface.tex:239-247: e(B) = e(P^2) + 4 = 3 + 4 = 7; each component
    contains 3 nodes (B03), so e_c of the one-branch stratum is
    10 (2 - 3) = -10; the node set has 15 points; e_c(B \ Delta) =
    7 - (-10) - 15 = 2.
C04 surface.tex:248-255: c_2(X) = e_c(X) = d e_c(B \ Delta) +
    (d/n) e_c(Delta-one-branch) + (d/n^2) 15 = d(2 - 10/n + 15/n^2),
    symbolically in n.
C05 surface.tex:256-260: K_X^2 - 2 c_2(X) = d(1 - 10/n^2).
H01 surface.tex:264-309, 326-328: represent divisors on B as formal
    integer combinations of the ten components (T_a = L_a + e_i + e_j as a
    formal sum). Then J_a = T_a/n equals R_a + F_i + F_j (R_a = L_a/n,
    F_i = e_i/n) as formal sums; the class of T_a - T_6 is 0, so every J_a
    is linearly equivalent to J = T_6/n; for each opposite pair (a, b),
    J_a + J_b = R_a + R_b + E (E = F_1 + ... + F_4) as formal sums;
    H = 3J - E satisfies nH ~ 3l - (e1+...+e4) = -K_B.
H02 surface.tex:287-304: each p_i lies off exactly three lines (so off at
    least one); for two different opposite pairs {a,b} and {c,d},
    (L_a + L_b).(L_c + L_d) = 0, and every line of one pair shares exactly
    one endpoint with every line of the other.
H03 surface.tex:311-325: for each opposite pair, the class of L_a + L_b is
    2l - (e1+...+e4); (2l - sum e).e_j = 1 and l.e_j = 0 for each j;
    -K_B = l + (2l - sum e); (-K_B)^2 = 5; (-K_B).C = 1 for each of the ten
    components C.
H04 surface.tex:12-18, 264-266, 331-337: H^2 = d (-K_B)^2 / n^2 = 5d/n^2,
    which with d = n^5 is 5n^3; K_X^2 - 2c_2(X) = n^3 (n^2 - 10)
    (symbolic in n).
P01 paper.tex:633-637: at n = 7: H^2 = 5 * 7^3 = 1715,
    K_X^2 - 2 c_2(X) = 39 * 7^3 = 13377, 6 H^2 = 10290 and 13377 > 10290.
    Compute these from your formulas of C02, C04, H04 evaluated at n = 7,
    and compare with the printed numbers (including 39 = 7^2 - 10).
P02 paper.tex:161-163: numerically K_X = (n - 2) H, since
    K_X = (1 - 2/n) pi^*(-K_B) and nH = pi^*(-K_B) (C01, H01): the class
    difference K_X - (n-2)H is 0 in Pic(B) (x) Q(n); at n = 7, K_X = 5H as
    printed.
O01 paper.tex:457-465: for F = O(a_1) + ... + O(a_N) on P^2 (c_1 = sum a_i,
    ch_2 = sum a_i^2 / 2), v(F) = 2 ch_2/N - (c_1/N)^2 equals the population
    variance (1/N) sum (a_i - mean)^2, as a polynomial identity in symbols
    a_1..a_N for N = 1..6; twisting by O(b) (c_1 -> c_1 + N b,
    ch_2 -> ch_2 + b c_1 + N b^2/2) leaves v unchanged (symbolic in N, b,
    c_1, ch_2 with N != 0; you may clear the denominator N^2). Example for
    "need not be nonnegative": the ideal sheaf of a point has rank 1,
    c_1 = 0, ch_2 = -1 and v = -2.
O02 paper.tex:493-522: for J = 1..6 layers with symbols n_j (rank),
    c_j = c_1(Q_j) and k_j = ch_2(Q_j): from
    ch(F) = N + sum_j (ch(Q_j(1)) - ch(Q_j)) with
    ch(Q(1)) = ch(Q) * (1 + h + h^2/2): c_1(F) = sum n_j and
    2 ch_2(F) = sum (2 c_j + n_j) (the k_j cancel). The identity
    N sum (2j+1) n_j - (sum n_j)^2 = sum n_j (N - n_j) + 2 sum_{j > l} n_j (N - n_l)
    (j, l from 0; symbolic for J = 1..8 layers). Exhaustively for
    N = 1..4, J = 1..3, all n_j in 0..N and all c_j in {j n_j, j n_j + 1}:
    2 ch_2(F) >= sum (2j+1) n_j and v(F) >= 0.
O03 paper.tex:380-381, 419-441: with symbols for ranks and the
    intersection numbers c_1(.).H and H^2 = h: c_1(G(H)).H =
    c_1(G).H + rk(G) h, so mu(G(H)) = mu(G) + 1; from
    0 -> G(H) -> E'|_X -> B -> 0 and 0 -> B -> P -> G -> 0 (additivity of
    rank and c_1): mu(E'|_X) = mu(P) + rk(G)/r, which is >= mu(P) + 1/r
    for rk(G) >= 1.
O04 paper.tex:563-580: Hirzebruch-Riemann-Roch on P^2 for a sheaf of rank
    R = uh, c_1 = mR, ch_2 = qR, with td(P^2) = 1 + (3/2)h + h^2 and h^2 = 1:
    chi(F(t))/R = t^2/2 + (3/2 + m) t + 1 + (3/2) m + q (the printed left
    side). On X, with td(X) = 1 - K_X/2 + chi(O_X) [pt], ch(G) = u + c_1(G)
    + ch_2(G) and H^2 = h, K_X.H = k, c_1(G).H = u h mu, c_1(G).K_X = s:
    chi(G(tH))/(uh) = t^2/2 + (mu - k/(2h)) t + chi(O_X)/h + ch_2(G)/(uh)
    - s/(2uh) (the printed right side). Equating the linear coefficients
    gives m = mu - k/(2h) - 3/2 (paper.tex:563-564).
O05 paper.tex:580-586: equating constant terms and completing the square
    gives eq:RR-variance: 2q - m^2 = 1/4 + 2 chi(O_X)/h
    + (2 ch_2(G)/u - s/u)/h - (mu - k/(2h))^2 (symbolic).
O06 paper.tex:588-601: with C = c_1(G)/u - K_X/2 and a symmetric bilinear
    form with symbolic Gram matrix on (c_1(G), K_X, H):
    c_1(G)^2/u^2 - c_1(G).K_X/u = C^2 - K_X^2/4 (identity), and
    mu - k/(2h) = C.H/h (identity). Hence, given Bogomolov
    (2u ch_2(G) <= c_1(G)^2) and the Hodge index theorem
    (C^2 h <= (C.H)^2), the last two terms of eq:RR-variance are at most
    (C^2 - K^2/4)/h - (C.H)^2/h^2 <= -K^2/(4h); the two inequalities are
    premises, the identities are what you check.
O07 paper.tex:560, 602: 1/4 + 2 chi/h - K^2/(4h) with 12 chi = K^2 + c_2
    equals 1/4 - (K^2 - 2c_2)/(12 h) (symbolic).
O08 paper.tex:609-615: for k = 1..6 factors, with weights w_i (sum 1),
    m_i, q_i: v(F) = 2 sum w_i q_i - (sum w_i m_i)^2 equals
    sum w_i (2 q_i - m_i^2) + sum w_i (m_i - mbar)^2, mbar = sum w_i m_i
    (symbolic, after substituting w_k = 1 - w_1 - ... - w_(k-1)); and the
    normalized c_1 of the sum with ranks u_i h is the weighted average with
    w_i = u_i / r (symbolic).
O09 paper.tex:616-621: for k = 1..6 the identity
    sum w_i (x_i - xbar)^2 = sum w_i (x_i - c)^2 - (xbar - c)^2 (sum w_i = 1);
    hence for x_i in [a, a+1] and c = a + 1/2 the weighted variance is at most
    1/4. Exhaustively, for k = 1..3, x_i in {a, a+1/4, ..., a+1} (a = 0)
    and weights on the simplex grid with denominator 4: the maximum weighted
    variance is exactly 1/4, attained (two endpoints, weights 1/2 each).
O10 paper.tex:622-626, 123-125, 195-199: combining O05 to O09:
    v(F) <= 1/4 + (1/4 - (K^2 - 2c_2)/(12h)) = 1/2 - (K^2 - 2c_2)/(12h);
    for h > 0, 0 <= 1/2 - X/(12h) is equivalent to X <= 6h (the printed
    constant 6), checked as an exact rearrangement and at sample rationals.
A01 (added) Noether's formula on B: with chi(O_B) = 1 (B rational),
    12 chi(O_B) - K_B^2 = 12 - 5 = 7, which equals e(B) = 7 from C03.
A02 (added) with the coordinates of B05, the six lines of the complete
    quadrangle in P^2 meet in 4 points of multiplicity 3 and 3 points of
    multiplicity 2 (compute all pairwise intersection points and their
    multiplicities); e(union of lines) = 6 * 2 - sum over points of
    (multiplicity - 1) = 1, so e(P^2 minus the lines) = 3 - 1 = 2, equal to
    e_c(B \ Delta) of C03.
A03 (added) integrality: chi(O_X) = (K_X^2 + c_2)/12 =
    n^3 (7n^2 - 30n + 35)/12 and tau = (K_X^2 - 2c_2)/3 = n^3 (n^2 - 10)/3
    (check these polynomial forms) are integers for every odd n with
    3 <= n < 200; at n = 7, chi = 4802 and tau = 4459; H^2 - H.K_X =
    5n^3 (3 - n) is even for every odd n in that range.
A04 (added) 3 c_2 - K_X^2 = d (1 - 5/n)^2 (symbolic), so it is >= 0 for all
    n, and among integers 3 <= n < 200 it is 0 exactly at n = 5;
    K_X^2 > 0 for n >= 3.
A05 (added) K_X^2 - 2 c_2 - 6 H^2 = n^3 (n^2 - 40) (symbolic); among
    integers 3 <= n < 200 it is > 0 exactly when n >= 7, so 7 is the least
    such integer (and the least such prime); at n = 7 it is 3087 = 9 * 7^3.

## Canonical summary (exact bytes)

```
family195 canonical summary v1
source_commit fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb
<ID> <verdict>                       (one line per item, in the order above)
value K_B <5 ints>                   (owner B01)
value K_B_squared <int>              (B01)
value line_classes <6 tokens>        L_1..L_6, each 5 ints joined by commas (B02)
value opposite_pairs 1-6 2-5 3-4     (B02)
value incidence <components> <nodes> <e-L nodes> <L-L nodes> <degree>   (B03)
value figure <vertices> <edges>      (B04)
value diagonal_points <3 tokens>     (B05)
value Delta <5 ints joined by commas>   (B06)
value degree <poly token in n>       d (K01)
value valuations_e <4 tokens>        along e_1..e_4, standard numbering, each 5 ints joined by commas (K02)
value independence <numberings> <nodes> <largest minor gcd>   (K02)
value K_X_multiplier <poly token in t>  K_X / pi^*(-K_B) (C01)
value K_X_squared_over_d <poly token in t>   (C02)
value euler <e(B)> <e_c one-branch> <nodes> <e_c(B minus Delta)>   (C03)
value c2_over_d <poly token in t>    (C04)
value gap_over_d <poly token in t>   (C05)
value H_squared <poly token in n>    (H04)
value gap <poly token in n>          (H04)
value n7 <H^2> <K_X^2> <c_2> <K_X^2 - 2c_2> <6H^2>   (P01)
value K_over_H <poly token in n> <value at n = 7>    (P02)
value ideal_point_v <v>              (O01)
value variance_bound <p/q>           (O09)
value obstruction_constant <int>     (O10)
value c2_B <int>                     (A01)
value complement_euler <triple points> <double points> <e(lines)> <e(complement)>   (A02)
value chi_tau_n7 <chi> <tau>         (A03)
value miyaoka_yau_over_d <poly token in t> <n of equality>   (A04)
value threshold <poly token in n> <least n>   (A05)
end
```

Values are separated by single spaces, with no trailing spaces. A value
whose owning item fails is printed as `missing` (the whole remainder of the
line after the name). After the block print
`summary_sha256 = <sha256 of the block bytes, each line ending in \n>`, then
`RESULT: holds` or `RESULT: fails`.

## Hash pinning

Pin the hash your program computes in a constant `PINNED_SUMMARY_SHA256`
only after every item holds. Report the hash in NOTES.md. Write the exact
stdout of a normal run to `output.txt`.

## Negative controls

Each mutates one hypothesis or one stated comparison value; the named item
is the intended rejection and must fail (others may fail too):

- `collinear-triple`: p4 = (1:1:0), which lies on the line through p1 and
  p2 (intended: B05).
- `no-exceptional-branch`: the branch divisor is L_1 + ... + L_6 only (the
  e_i are dropped from Delta wherever Delta is used) (intended: B06).
- `full-ramification`: ramification coefficient 1 in place of (1 - 1/n) in
  the canonical class, wherever K_X is computed (intended: C01).
- `stratum-degree`: the reduced inverse image of the two-branch stratum
  (the nodes) is given degree d/n instead of d/n^2 in c_2 (intended: C04).
- `todd-P2`: td(P^2) = 1 + h + h^2 in O04 (intended: O04).
- `interval-two`: in O09 the points x_i range over [a, a+2] (grid
  {a, a+1/2, ..., a+2}), so the bound 1/4 must fail (intended: O09).
- `exponent-five`: n = 5 in place of n = 7 in P01 and wherever the n = 7
  numbers are evaluated (intended: P01).

For each control print the line `# negative control: <NAME>` (or
`# negative control: None` for a normal run) right after the
`summary_sha256` line, then `# intended rejection: <ID> fails` when the
named item fails (or `... DID NOT FAIL` otherwise). Comment lines start
with `# `.

# Independent checker task: family 191, the Heilbronn parameter chain

You are writing an independent verification program. Work only in this
directory. Read only the files here: `sections/*.tex` (the paper "A power
improvement in the Heilbronn triangle lower bound", openai/math commit
fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb, `build/sections/`),
`ComparatorChallenges-HeilbronnTriangle.lean` (the Lean comparator statement)
and this file. Do not look for, or read, any other checker or any file
outside this directory.

Write `independent_check.py`. Run it with

    uv run --no-project --python 3.13 --with sympy==1.14.0 --with mpmath==1.3.0 python independent_check.py

Rules:

- Exact arithmetic only: Python integers, `fractions.Fraction`, exact sympy
  cancellation, or rigorous interval arithmetic (`mpmath.iv` at a stated
  precision, or your own rational enclosures). No floating-point verdicts.
- No `assert` in verification logic (the program must behave identically
  under `python -O`). Use explicit `if not ...: fail(...)`.
- Exit status 0 if every item gets the verdict `holds` and the canonical
  summary is printed; exit 1 otherwise (print `RESULT: fails`).
- Support `--negative-control NAME` for the controls listed at the end. Each
  control mutates one hypothesis; the affected items must fail; the program
  must print `RESULT: fails` and exit 1 (not a traceback).
- Keep the runtime under about 2 minutes. Seeded randomness is allowed where
  this file says "seeded"; use your own seeds.

## Method requirement (independence)

The other implementation uses lookup tables for F_{r^d} with dictionary
polynomial products, atanh-series rational enclosures for logarithms,
brute-force enumeration for the cap and the affine counts, and sympy for the
exponent algebra. Where you can, use different methods, for example:

- represent F_{r^d} elements as polynomials over F_r (or use a different
  irreducible modulus / normal basis) and build N by a different route (for
  example, expand the product of the d conjugate determinants one variable
  group at a time, or compute the coefficients c_pqs via the alternating
  structure directly);
- for the appendix inequality use `mpmath.iv` intervals (or exact
  integer-power comparisons such as 4^(n b) versus (2n+1)^(3b) (2n)^(3a) with
  a/b a rational bound for sqrt(2n));
- for the cap line property, count intersections algebraically (the
  quadratic in the line parameter) as well as, or instead of, by listing
  points;
- for orbit/transitivity questions, use orbit-stabilizer counting rather than
  building the orbit.

Say in `NOTES.md` which methods you used.

## Canonical summary (must match byte for byte)

stdout starts with exactly these lines, in this order:

    family191 canonical summary v1
    source_commit fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb
    <ID> <verdict>          (one line per item below, in the order listed)
    value <name> <value>    (one line per value below, in the order listed)
    end

then `summary_sha256 = <sha256 of the text above, each line ending in \n>`,
then any lines you like starting with `#`, then `RESULT: holds` or
`RESULT: fails`. A verdict is `holds` or `fails`. If an item fails, its value
lines may print `missing`.

## Items

Line numbers refer to `sections/`. Parameters (03:14-15): d = 41,
M = C(4d-1, d), T = C(M, 3), k = T^2 + 1. Where an item asks for a check
"for small cases", do the cases listed.

- **N01** (03:12-16). d is odd; M >= 3, T >= 1, k >= 2. Values: `M` (decimal),
  `T_digits` (number of decimal digits of T), `T_mod_1e12` (T mod 10^12),
  `k_digits`, `k_mod_2`, `alpha_digits` (decimal digits of 45435k + 16).
- **N02** (03:75). For d = 1..4, the number of degree-d monomials in 3d
  variables equals C(4d-1, d) (count by enumeration).
- **N03** (03:41-59). At small odd degree d = 3 and r = 3 and r = 5: build
  K = F_{r^3} with the basis beta_nu = theta^(nu-1) (nu = 1, 2, 3), theta a
  root of a monic irreducible cubic over F_r, Z(X) and D as at 03:30-40, and
  N = prod_{j<d} sigma^j(D) as a polynomial in the 27 variables. Check every
  coefficient lies in F_r and every monomial has degree d in each variable
  group. Values: `norm_d3_r3_terms`, `norm_d3_r5_terms` (number of monomials
  with nonzero coefficient). These counts may depend on the modulus, so use
  this one: iterate (c0, c1, c2) over `itertools.product(range(r), repeat=3)`
  in that order and take the first polynomial c0 + c1 x + c2 x^2 + x^3 with
  no root in F_r (for the `d-even` control, the same rule with (c0, c1) and
  a quadratic).
- **N04** (03:59, 03:76-90). Write each monomial of N as
  m_p(X^(1)) m_q(X^(2)) m_s(X^(3)) (same local monomial indexing in each
  group). Coefficients with a repeated monomial (p = q, q = s or p = s)
  vanish, and permuting (p, q, s) multiplies the coefficient by the sign of
  the permutation (r = 3 and r = 5).
- **N05** (03:61-96). Sum over the unordered triples {p, q, s} with nonzero
  coefficient (taking p < q < s in your local monomial order) of
  c_pqs det(f_ia(X^(j))) with (f_1, f_2, f_3) = (c_pqs m_p, m_q, m_s)
  (the det rows are i, columns are groups j) reproduces N exactly; the
  number of such triples is at most C(M_3, 3) with M_3 = C(11, 3). Values:
  `norm_d3_r3_triples`, `norm_d3_r5_triples` (number of such triples).
- **N06** (03:98-107). In F_27 (r = 3): for every ordered triple of labels,
  det(z(xi_1), z(xi_2), z(xi_3)) = prod_{i<j}(xi_j - xi_i), z(xi) =
  (1, xi, xi^2); its norm is nonzero for distinct labels. For r = 3 and 5,
  N evaluated at (X(xi_1), X(xi_2), X(xi_3)) (coordinates of z(xi) in the
  basis) equals the norm of the Vandermonde product and is nonzero, at
  seeded distinct triples (at least 30 per r). For r = 5 the Vandermonde
  identity may be checked at seeded triples.
- **E01** (03:118-121). Lemma norm:prime-interval holds for every n >= 1:
  check directly that (n, 2n] contains a prime for 1 <= n < 468 (the
  appendix argument, items B01-B04, covers n >= 468).
- **E02** (03:123-131, 03:207). For r = 3, 5, 7, 11, n = 100 k^2 L^3
  (L = r^10) is at least 468, so the B of 03:126-127 exists for every odd
  prime r, and L < n (so L < B). With B - 1 >= 100 k^2 L^3,
  A0/(B-1) <= 6 k^2 L^3/(100 k^2 L^3) <= 3/50.
- **E03** (03:133-138). For general T, ell_0 = T^2 and ell_{T-1} = 1
  (symbolic); for every T = 1..60, the positions i_a = a, j_a = T a,
  ell_a = T^2 - (T+1) a are distinct within each row, lie in the printed
  intervals [0, T-1], [0, T^2-T], [1, T^2], and lie in [0, k-1].
- **E04** (03:140-147). For every T = 1..40 and all a, a', a'' in [0, T):
  i_a + j_a' + ell_a'' = k - 1 iff a = a' = a''.
- **E05** (03:162-165). r = 3: each residue class mod r has exactly r^9
  members in {1, ..., r^10} (count them); L < 100 k^2 L^3.
- **E06** (03:183-187). For every k = 1..60, the number of (v1, v2, v3) in
  [0, k)^3 with a given sum u is at most k^2, for every u. Value
  `A0_max_count_k60`: the maximum over u of that number at k = 60.
- **E07** (03:188-198). For T = 1, 2, 3 (k = T^2 + 1): with symbolic digits
  y_{i,a,j} at the designated positions (row i, position i_a / j_a / ell_a,
  column j) and every undesignated digit equal to 0 (its value mod r), the
  coefficient of Y^(k-1) in det(sum_v c_iv^(j) Y^v) equals
  sum_a det(y_{i,a,j})_{i,j} exactly.
- **E08** (03:207-215). A0/(B-1) <= 3/50 (as in E02); the geometric sums
  sum_{u<k} B^u = (B^k - 1)/(B - 1) (check exactly on small B >= 2,
  k >= 1); (3/50)(h - 1) < h/2 for every h >= 1.
- **E09** (03:216-223). B^(k-1) - (3/50)(B^(k-1) - 1) = (47 B^(k-1) + 3)/50,
  and (47X + 3)/50 > floor(X/2) for every integer X >= 1 (identity plus an
  exhaustive check for X <= 5000).
- **E10** (03:169-224, end to end at d = 1). Take d = 1, so K = F_r,
  beta_1 = 1, M = 3, T = 1, k = 2, (f_1, f_2, f_3) = (m_1, m_2, m_3) (check
  c_123 = 1 yourself), positions i_0 = j_0 = 0, ell_0 = 1. For r = 3 and
  r = 5: choose the smallest prime B with 100 k^2 L^3 < B <= 200 k^2 L^3
  (L = r^10, deterministic primality proof or deterministic Miller-Rabin
  within its proven range), h = B^2, tau = floor(B/2). For every ordered
  triple of distinct labels and several seeded digit draws (digits uniform in
  {1..L} with the residues of 03:149-156), the residue det C mod h has no
  representative in [-tau, tau], and the designated coefficient gamma_{k-1}
  is congruent mod r to the Vandermonde determinant of the labels.
- **E11** (03:226-230). For Q = 2..30, the probability that three
  independent uniform labels in a Q-set are not pairwise distinct is exactly
  (3Q - 2)/Q^2 (count) and is at most 3/Q.
- **B01** (09:10-19). P(x) = prod_{p <= x} p < 4^x for integers
  1 <= x <= 2401; C(2m+1, m) < 4^m for 1 <= m <= 1200.
- **B02** (09:21-33). For 1 <= n <= 1200: 4^n <= (2n+1) C(2n, n); every
  Legendre summand floor(2n/p^j) - 2 floor(n/p^j) is 0 or 1 and their sum
  is v_p(C(2n, n)); p^(v_p) <= 2n; v_p <= 1 when p^2 > 2n; record the n
  for which some prime p in (2n/3, n] has v_p != 0. Value
  `binomial_zero_exponent_exceptions`: those n, comma separated, or `none`.
  The item holds if every such n is < 5.
- **B03** (09:34-40). Let f(n) = (n/3) log 4 - sqrt(2n) log(2n) -
  log(2n + 1). Decide the sign of f(n) rigorously for every integer
  1 <= n <= 1200. The item holds if f(n) < 0 for every n <= 467 and
  f(n) > 0 for 468 <= n <= 1200. Values: `bertrand_log_last_failure` (last n
  with f(n) < 0 in that range) and `bertrand_log_threshold` (= the claimed
  threshold 468).
- **B04** (09:34-40, extension to all n). f'(468) > 0 and f(468) > 0
  rigorously, with f'(x) = log(4)/3 - (log(2x) + 2)/sqrt(2x) - 2/(2x + 1);
  and the derivative of g(y) = (log y + 2)/sqrt(y) is -log(y)/(2 y^(3/2))
  (exact symbolic), so f' increases on [468, oo) and f > 0 there.
- **A01** (05:10-19). q > h^100 >= 2000 H^2 = 2000 h^4 for every h >= 2;
  h^100 >= 468 (Bertrand applies for every h >= 2); x/2 <= floor(x) <= x for
  rationals x >= 2 (exact check on a grid of your choice).
- **A02** (05:36-48). For q = 3, 5, 7 and nu the least nonsquare mod q:
  Q(x, y) = x^2 - nu y^2 vanishes only at (0, 0); every affine line in
  F_q^3 meets Gamma = {(x, y, Q(x, y))} in at most 2 points, and every line
  with direction (0, 0, v3) in exactly one. Value `cap_max_line_meet`: the
  maximum number of points of Gamma on a line, over q = 3, 5, 7.
- **A03** (05:50-54). For q = 3, 5, 7 and every w = 1..q: summed over all
  translates b, |(b + Gamma) cap {0..w-1}^3| totals q^2 w^3, and some
  translate attains at least w^3/q.
- **A04** (05:59-60). With w >= q/(2000 H^2): w^3/q >= q^2/(2000^3 H^6)
  (exact identity at the lower bound).
- **A05** (05:110-119). For (q, H) = (2003, 1), (2011, 1), (9973, 1),
  (8009, 2), (12007, 2) (check each q is prime and q >= 2000 H^2),
  w = floor(q/(1000 H^2)): 3Hw < q/2; for each 1 <= m <= 3H exactly
  6Hw + 1 residues a_1 have ||m a_1||_q <= 3Hw; the number G of a_1 meeting
  all conditions satisfies G q^2 >= q^3/2; and
  3H(6Hw+1)/q <= 18/1000 + 3/(2000H) < 1/2. Value `aux_good_a1_q2003_H1`:
  G for (2003, 1).
- **A06** (05:97-143). At q = 8009, H = 2, w = 2, S = {0,1}^3: for every
  allowed a_1 (05:72-75), every nonzero integer x with |x|^2 <= H^2 and
  m = x_1 + x_2 + x_3 != 0, and all first coordinates v^(i)_1 in {0, 1},
  m a_1 + sum x_i v^(i)_1 != 0 mod q; 0 is not allowed; distinct points of
  S are affinely independent over F_q.
- **A07** (05:185-189, 05:199-201). For q = 3: the number of ordered
  affinely independent triples in F_q^3 is q^3 (q^3 - 1)(q^3 - q); the
  number of ordered linearly independent pairs is (q^3 - 1)(q^3 - q); the
  affine group acts transitively on the affinely independent triples. Value
  `affine_indep_triples_q3`.
- **A08** (05:190-218). Explicit constants: 2 q^6/((q^3-1)(q^3-q)),
  q^6/((q^3-1)(q^3-q)) and q^3/(q^3-1) are decreasing for q >= 3 (exact
  argument) and equal 243/104, 243/208, 27/26 at q = 3. Value
  `W_constants`: `243/104,243/208,27/26` (as computed).
- **S01** (06:29-31, 06:94-99). For m in {6, 10, 15} and N = m, 2m, every
  residue class mod m (coordinatewise) has exactly (N/m)^3 points in
  [0, N)^2 x [N, 2N); and (1/O)(Pr/s^3)(hq/N)^9 = h^9 W/(N^9 O) with
  W = (q^3/s)^3 Pr (exact).
- **S02** (06:105, 06:129, 06:156-159). (h^9/N^9)(D^3 E^2/h^8)(N^6/(D^2 E^2))
  = h D/N^3; 2 tau < h and tau < h for tau = floor(B^(k-1)/2), h = B^k,
  B in {3, 5, 7, 11}, k in {2, 3, 4}.
- **S03** (06:42-52). For N = 1..6, in the box [0, N)^2 x [N, 2N): every
  primitive z with t multiples in the box has t^2 |z|^2 <= 6 N^2, and the
  number of ordered proportional pairs (including equal pairs) is at most
  sum over those z of 6 N^2/|z|^2.
- **D01** (08:21-31). C(2n, 2)/n = 2n - 1 and C(2n, 3)/n = (2n-1)(2n-2)/3
  <= (4/3) n^2 (exact).
- **D02** (08:34-36). With N = (hq)^10, a = r sqrt(N^3/tau):
  a (hq)^6 N^(-3) = r tau^(-1/2) (hq)^(-9) (exact).
- **D03** (08:38-41). a^2 (log 2N)^2 h/(N^3 r^d) = (log 2N)^2 (h/tau) r^(2-d).
- **D04** (08:43-48). floor(x/2) >= x/3 for integers 2 <= x <= 20000;
  (2 - d) + 30 = -9 at d = 41; N = (hq)^10 <= 2^10 h^(10(1+100)) with
  10(1+100) = 1010.
- **D05** (08:60-71). With p_j = (A_1j/A_3j, A_2j/A_3j), the 2x2
  determinant det(p_2 - p_1, p_3 - p_1) equals det A/(A_31 A_32 A_33)
  (exact); and (tau+1)/(2 (2N-1)^3) > tau/(16 N^3) for all N, tau >= 1.
- **D06** (08:73-77). floor(a) >= a/2 for rationals 1 <= a <= 20 (grid of
  your choice); (r^2 N^3/(4 tau)) (tau/(16 N^3)) = r^2/64.
- **D07** (08:83-95). 1515k - (k-1)/2 = (3029k+1)/2; the B-exponent of
  a_r^2 under h^E < q <= 2 h^E (E = 100), N^3 = (hq)^30 and 1/tau in
  [2/B^(k-1), 3/B^(k-1)], namely 30(1+E)k - (k-1), equals 2 beta; and the
  constant squares 2 = (sqrt 2)^2, 3 * 2^30 = (2^15 sqrt 3)^2.
- **D08** (08:97-102). alpha = 1 + 30 beta = 45435k + 16, with beta derived
  from E as in D07; (3029k + 1) is even for the actual k.
- **D09** (08:104-113). With eta = 2/alpha: (n/D)^eta/(64 n^2) =
  n^(-2+eta)/(64 D^eta) (exact); 0 < eta < 2 for the actual k.
- **D10** (08:117-133). Integer emulation of the interpolation with
  A_k = 1, alpha in {1, 2, 3, 5} and every 1 <= n <= 60000:
  m = ceil(n^(1/alpha)) satisfies m^alpha <= 2^alpha n; there is a prime in
  (m, 2m]; every prime r there satisfies n < r^alpha <= 4^alpha n; and
  c (C n)^(-2+eta) = c C^(-2+eta) n^(-2+eta) (exact).
- **D11** (Lean comparator, lines 39-40). 1/(100000 k) < 2/(45435k + 16)
  for the actual k. Value `lean_exponent_ratio_floor`:
  floor((2/(45435k+16)) / (1/(100000k))).

Values, in this order: `M`, `T_digits`, `T_mod_1e12`, `k_digits`,
`k_mod_2`, `alpha_digits`, `norm_d3_r3_terms`, `norm_d3_r3_triples`,
`norm_d3_r5_terms`, `norm_d3_r5_triples`, `bertrand_log_last_failure`,
`bertrand_log_threshold`, `binomial_zero_exponent_exceptions`,
`A0_max_count_k60`, `cap_max_line_meet`, `aux_good_a1_q2003_H1`,
`affine_indep_triples_q3`, `W_constants`, `lean_exponent_ratio_floor`.

## Negative controls

- `d-even`: d = 40 in the parameters and d = 2 in N03-N06 (with an
  irreducible quadratic). N01 (d not odd) and N04/N05 must fail; D04 must
  fail ((2 - 40) + 30 = -8).
- `positions-shift`: ell_a = T^2 - T a. E03, E04 and E07 must fail.
- `base-10`: the lower factor 100 in 100 k^2 L^3 < B becomes 10 (and the
  upper 200 becomes 20). E02 and E08 must fail.
- `bertrand-467`: the claimed threshold is 467. B03 must fail.
- `q-exponent-99`: h^99 < q <= 2 h^99. D07 and D08 must fail (and D04).
- `cap-square`: nu = 1 (a square). A02 must fail.

If a control makes other items fail as well, that is fine; say which in
NOTES.md. Under each control print the same canonical-summary format.

## NOTES.md

Record: the methods, the run command, the runtime, any reading of the TeX
that you found ambiguous, any item you believe is mis-specified here
relative to the TeX, and the summary hash.

## UPDATE 1 (after the AI review; applied to both implementations)

- **N05 wording.** The sum is over the triples of
  det(f_ia(X^(j))) with (f_1, f_2, f_3) = (c_pqs m_p, m_q, m_s): the
  coefficient appears once, inside f_1 (03:66-68, 03:91-93). The earlier
  text "c_pqs det(...)" applied it twice by mistake.
- **E10.** Extract the coefficients gamma_u of F(Y) = det(sum_v c_iv^(j) Y^v)
  from the actual generated digits (all positions). Check
  gamma_{k-1} = Vandermonde mod r, |gamma_u| <= 6 k^2 L^3 for every u,
  S_C = sum_{u<k} gamma_u B^u represents det C mod h, 2|S_C| < h,
  |S_C| > tau, and S_C equals the centered representative.
- **A01.** Derive the check from the q exponent E (= 100; 99 under
  `q-exponent-99`): E > 4 and 2^(E-4) >= 2000, and 2^E >= 468.
- **A06.** Also require that the allowed first coordinates number at least
  q/2 (so the loop is not vacuous).
- **S03.** Extend to N = 1..8.
- **D04.** The q-exponent check is an inequality: 10(1+E) <= 1010 (a smaller
  E only strengthens N <= 2^10 h^1010). So D04 must hold under
  `q-exponent-99`.
- **D08.** Also check the normalizations exactly: with alpha = 45435k + 16,
  A_k = (100k^2)^beta/sqrt2 and D_k = 2^15 sqrt3 (200k^2)^beta satisfy
  A_k^2 r^(2 alpha) = (1/4) * 2 r^2 (100 k^2 r^30)^(2 beta) and
  D_k^2 r^(2 alpha) = 3 * 2^30 r^2 (200 k^2 r^30)^(2 beta), and
  D_k/A_k = 2^(15+beta) sqrt6.
- **D09.** Also check alpha_derived * eta_printed = 2, where
  alpha_derived = 1 + 15 (30(1+E)k - (k-1)) and eta_printed =
  2/(45435k+16), and (D r^alpha / D)^(2/alpha) = r^2. Under
  `q-exponent-99`, D09 must now fail (with D07, D08).

The canonical summary format and every verdict and value are unchanged.

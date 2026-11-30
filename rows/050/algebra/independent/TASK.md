# Independent implementation task: family 050 algebra ledger

Write `independent_check.py` in this directory. It re-verifies, exactly, the
algebraic statements listed below from the paper "Ample rank-two bundles on
the quadric surface without Griffiths-positive metrics" (openai/math
`fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb`). The TeX sources are in
`../source/` (`02-construction.tex`, `03-ampleness.tex`, `04-limit.tex`,
`05-obstruction.tex`, `01-introduction.tex`). Read the TeX for each item; this
file only fixes what is checked and the output format. Do not read
`../check.py`, `../output.txt`, `../identities.json` or `../logs/`.

## Rules

- Exact arithmetic only: integers, `fractions.Fraction`, exact algebraic
  numbers, sympy exact cancellation. No floating point in any verdict. Do not
  use `assert` for verification logic (the script must behave identically
  under `python3 -O`).
- Allowed dependencies: the standard library and sympy 1.14.0 (mpmath 1.3.0).
- Choose your own methods. Where possible use a method different from the
  obvious one (for example, a different representation of the field
  Q(i, sqrt2, sqrt3), a different way to find fixed points, a different way
  to derive the filtration). Record your methods in `NOTES.md`.
- Compute; never print an expected answer that was not computed. Each item
  must be able to fail.

## Data

a = e^{i pi/3}, s = 1/2 - i(1+2 sqrt2)/(2 sqrt3),
A = [[a, 0], [0, a^{-1}]], B = [[s, 1], [sqrt2/3, 1-s]], b = 24,
graphs Gamma_M = {(x, Mx)} for M in {I, A, B}, D their union.
P = O(1,1). f_m raises homogeneous coordinates to the m-th power.
L1 = O(b, 0), L2 = O(0, b), so after pullback L1~ = (bm, 0), L2~ = (0, bm),
D~ = (g m, g m) with g = number of graphs (3). K_i = L_i~(-D~), K = K1 K2.
W = Sym^n V (x) P^(n-1), n even, n - 1 >= 3m.

## Items (in this order)

Each item's verdict is `holds` or `fails`.

- M01 (02:20-23, 43-44): a is the root of t^2 - t + 1 with Re a = 1/2,
  Im a = sqrt3/2; s(1-s) = 1 + sqrt2/3; a^{-1}s + a(1-s) = -sqrt2.
- M02 (02:28-30): det A = det B = 1 and tr A = tr B = 1.
- M03 (02:31): tr(A^{-1}B) = -sqrt2.
- M04 (02:32, 53-57): tr(AB) = 1 + sqrt2; A + A^{-1} = I; tr(AB) = tr B - tr(A^{-1}B).
- M05 (02:47-49): characteristic polynomials t^2 - t + 1 (A and B) and
  t^2 + sqrt2 t + 1 (A^{-1}B); the printed roots e^{+-i pi/3}, e^{+-3i pi/4}
  are roots, and the two roots in each pair are distinct.
- M06 (02:34-35): the orders of A, B, A^{-1}B in SL2 are 6, 6, 8 (least k
  with X^k = I).
- M07 (02:51): A^3 = B^3 = -I.
- M08 (02:35-36): projective orders of A and B are 3 (least k with X^k scalar).
- M09 (02:36-37, 56-58): AB has det 1, real trace > 2, and discriminant
  tr^2 - 4 = 2 sqrt2 - 1 > 0 (decided exactly), so two distinct positive
  real reciprocal eigenvalues.
- M10 (02:37, 59-61): A and B have no common eigenline (check exactly).
- G01 (02:72, 78): each Gamma_M is the zero set of a bihomogeneous form of
  bidegree (1,1); D has bidegree (3,3).
- G02 (02:79-85): each pair of graphs meets at exactly two points, the
  eigenlines (fixed points) of M^{-1}N; at each, the derivative (multiplier)
  of the projective map M^{-1}N equals the ratio of its eigenvalues (the
  other one over the one at the point) and is not 1.
- G03 (02:72-74, 85-88): the six intersection points (x, Mx) are pairwise
  distinct and none lies on the third graph.
- B01 (02:94-98): b = 24 is a common multiple of the orders of A, B, A^{-1}B,
  and their lcm is 24.
- B02 (02:140-146): at each of the six nodes, with v spanning x, N v = lambda
  M v for an eigenvalue lambda of M^{-1}N, and lambda^b = 1 (and
  lambda^24 = 1).
- B03 (02:147-149): for the reversed pair, M v = lambda^{-1} N v and
  lambda^{-b} = 1.
- L01 (02:166-176): in a commutative ring with h a unit and d a
  non-zero-divisor, (u1, h u1 + k d) = u1 e + k f for e = (1, h),
  f = (0, d), and det[e f] = d.
- L02 (02:178-189): rho1(e) = 1, rho2(e) = h; d e - h f = (d, 0) generates
  ker rho2 and f = (0, d) generates ker rho1; (alpha v)(beta u1) = v u1 when
  beta = alpha^{-1} (rank-one scalars).
- L03 (03:90-92, 96): k = d e - h f; (e, k) is a basis of V (determinant -h).
- L04 (03:96-98): (e^2, ke, k^2) is a basis of Sym^2 V (determinant -h^3 in
  the monomial basis e^2, ef, f^2).
- L05 (03:99-102): kf = (d/h) ke - (1/h) k^2 in Sym^2 V, and (kf, ke) is a
  basis of kV (determinant 1/h in the basis ke, k^2).
- L06 (03:44-56): for r = 1..8, the monomials e^a k^(r-a) form a basis of
  Sym^r V, with determinant (-h)^(r(r+1)/2) relative to e^a f^(r-a).
- A01 (03:22-33): K1 = (21m, -3m), K2 = (-3m, 21m); also K1 + L2~ =
  K2 + L1~ = (21m, 21m) (both quotient sequences give the same c1(V)).
- A02 (03:37-38): K = (18m, 18m), O(D~) = (3m, 3m).
- A03 (03:58-86): iterating eq:symmetric-first and eq:symmetric-second on
  Sym^n V gives exactly the printed factor list (03:73-80), in order, for
  even n = 2..40 (symbolic m); and K^j K1 L1~^(n-2j-1) = K^j L1~^(n-2j)(-D~).
- A04 (03:71-80): the printed list has n + 1 factors (rank of Sym^n V),
  n = 2..40 even.
- A05 (not printed; consistency): the sum of the printed factor bidegrees
  equals n(n+1)/2 c1(V) for every even n (symbolic in n and m).
- A06 (03:109-117): the factors of W (twist P^(n-1)) are the printed
  bidegrees, symbolic in m, n, j.
- A07 (03:108, 119-120): every printed entry is >= 0 when n is even,
  n - 1 >= 3m, m >= 1, 0 <= j < n/2 (an exact certificate for all
  parameters, plus a grid m <= 12, n <= 80).
- A08 (03:144-165): twist algebra in Pic P(V) = Z xi + Pic S: Veronese
  n xi, plus P^(n-1) from W, plus P from Segre, equals n (xi + P), which is
  O_{P(E_m)}(n) because O_{P(E_m)}(1) = xi + P.
- A09 (01:21, 02:197-198): f_m^* O(r,t) = O(mr, mt) on bihomogeneous forms,
  and deg f_m = m^2 (count of preimages of a generic point, for some m).
- F01 (04:59-74, 198-204): (1/m) sum over y^m = x of (1 + |y|^2) equals
  1 + |x|^(2/m) for sample x != 0 (exact, choose x so that the roots are in
  an exact field), and the m-th roots of unity have |zeta|^2 = 1.
- F02 (04:274-277): the polarization identities for q(v) = v^* H v with H
  Hermitian (r = 2, 3).
- F03 (04:42-48): at a normal point (h = I, dh = 0), with C =
  -d^2h/dzeta dzetabar, d^2/dzeta dzetabar ||s||^2 = ||D's||^2 - <Cs, s> for
  holomorphic s (rank 2, generic jets).
- F04 (04:50): the dual metric is normal at the same point and its
  curvature is -C^T, so its curvature quadratic has the opposite sign.
- F05 (04:143-145, 170-171): (Tw)^* H (Tw) = w^*(T^*HT)w; and
  c^*Hc - d^*Hd = (c-d)^*Hc + d^*H(c-d).
- O01 (05:126-136): the Levi matrix of u(z)|w|^2 at w = 1 is
  [[u_zzb, u_z], [u_zb, u]]; its determinant is u u_zzb - |u_z|^2; and
  (log u)_zzb equals that determinant over u^2.
- O02 (05:173-176, 200-206): u_{ge} = |g|^2 u_e, log u_{ge} = log u_e +
  log |g|^2, and the isometry condition gives u_e = |c|^2 u_{e'} o T.
- O03 (05:222-243): u0 = (1 + |z|^2)^b; ddc log u0 has density
  b/(1+|z|^2)^2 against i dz ^ dzb; the mass is
  4 pi b int_0^oo r/(1+r^2)^2 dr = 2 pi b with b = 24.
- O04 (05:280-287): an order-3 permutation of a set with at most two points
  is the identity; A and B have projective order 3; no eigenline of A or B
  is an eigenline of AB.
- X01 (observation): Gamma_M . Gamma_N = 2 for each of the three pairs,
  matching the node count 6, and p_a of a (3,3) curve, (3-1)(3-1) = 4,
  equals 0 + 6 - 3 + 1 (three rational components, six nodes).
- X02 (observation): the least b >= 1 with lambda^b = 1 at all six nodes is
  24 (equal to the printed b), and the multiset of the orders of the six
  lambdas is {6, 6, 6, 6, 8, 8}.
- X03 (observation): for m = 1..12 the least even n for which all printed
  twisted factor entries (the j-rows, 0 <= j < n/2) are >= 0 equals the
  least even n with n - 1 >= 3m; and the entry 18mj - 3m + n - 1 at j = 0 is
  n - 1 - 3m.

## Output (must match byte for byte)

```
family050 canonical summary v1
source_commit fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb
M01 holds
... one line per item, in the order above ...
X03 holds
value orders_A_B_AinvB 6,6,8
value projective_orders_A_B 3,3
value node_count 6
value node_lambda_orders 6,6,6,6,8,8
value min_common_b 24
value range_thresholds_m1_to_12 <12 comma-separated least even n from X03's brute force>
value sym_r_det_exponents_r1_to_8 <the exponents t with det = (-h)^t in L06, r = 1..8>
value mass_over_pi <mass / pi as an integer>
end
summary_sha256 = <sha256 hex of all lines above, through "end\n", UTF-8>
RESULT: holds
```

Every value is computed (the numbers shown are what the paper implies; your
program must compute them). If an order does not exist up to 200, print
`none` in its place; if no b <= 199 works, print `none`. Exit 0 only if all
items hold; otherwise print `RESULT: fails` and exit 1.

## Negative controls

`--negative-control <name>` mutates one hypothesis, prints the summary for
the mutated data, then `failed items: <ids>` and `RESULT: fails`, and exits 1
(it must exit 1, cleanly, under `python3` and `python3 -O`). Items compare
computed values with the printed values, so a mutation makes them fail.

- `b-12`: b = 12 everywhere (lambda^b tests, L_i = O(12) pulled back, the
  mass 2 pi b).
- `s-conjugate`: s replaced by its complex conjugate.
- `range-n-ge-3m`: the Prop 3.1 hypothesis n - 1 >= 3m weakened to n >= 3m
  (A07 grid and X03's "least even n with the hypothesis").
- `drop-gamma-B`: D = Gamma_I u Gamma_A (only two graphs; D~ = (2m, 2m)).
- `twist-P-n`: W = Sym^n V (x) P^n instead of P^(n-1).

Also write `NOTES.md` (methods, any judgement calls, and the items you
consider weak). Run your script with
`uv run --no-project --python 3.13 --with sympy==1.14.0 python independent_check.py`
and save its stdout as `output.txt`.

## UPDATE 1 (after the AI review)

The AI review found that a checker can pass B02 and B03 under `s-conjugate`
by silently dropping a pair of graphs whose fixed points it cannot compute
(the mutated A^{-1}B is hyperbolic). Required behaviour:

- B02 and B03 must fail unless every pair of graphs contributes exactly two
  computed nodes, and must also test (M^{-1}N)^b = I for every pair (this
  covers both eigenvalues at once).
- `min_common_b` is the least b <= 199 with (M^{-1}N)^b = I for every pair;
  `none` if there is none.
- `node_lambda_orders` prints `incomplete` when some pair does not
  contribute two computed nodes.
- A07 and X03 must use the factors of W derived from the active parameters
  (b, the number of graphs, the twist), and A07 must test every coordinate
  of every factor, including both coordinates of the last factor.

The normal-run output is unchanged by this update.

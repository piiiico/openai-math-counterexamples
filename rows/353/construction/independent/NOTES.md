# Independent checker for family 353: notes

This is a second, independent implementation. It was written by Anthropic
Claude (Claude Code) for Alexander Richard Towell's workspace. It was built
only from `TASK.md` and `main.tex` in this directory: openai/math commit
fd4aeeb, `build/source/main.tex`, "A Smooth Nonquadratic Entire Affine Maximal
Graph in Dimension Ten". No other checker or file was read. Nothing in this
document is a human review.

Run:

    uv run --no-project --python 3.13 --with sympy==1.14.0 python independent_check.py
    uv run --no-project --python 3.13 --with sympy==1.14.0 python independent_check.py --negative-control NAME

The interpreter was Python 3.13.15 with sympy 1.14.0. symengine is not used.
A normal run takes about 21 to 35 s on this machine, and each control run
takes about 20 to 40 s. Stdout is deterministic, and `python -O` gives
byte-identical output. Verification logic uses no `assert`, and all
arithmetic is exact (integers, `Fraction`, sympy rationals, rational-function
fields). Every item gets a verdict. An exception inside an item is caught,
printed as a `# ` line, and turns that item into `fails`. It never produces
a traceback.

## Result

All 35 items `holds`. `summary_sha256 = e6df546b822216d3c81aa803f30c888f2e3d39ffa9a24a06b3dde68a6ed248ee`.

    value corner 9/2 7/2 33/7
    value corner_C 33/2
    value face_A 9/2
    value face_B 7/2 147/11
    value face_D 44/7 132/49
    value lower_face_D 11
    value local 1 1/9 1 -11/9
    value singular_exponents 9/2 -33/2
    value disc_m8 -847/64
    value disc_m9 0
    value m_min_interior_stationary 9
    value corner_multiplicity 2

I found no statement in the covered parts of the tex that is false or needs
a correction. No item is `corrected` or `fails`.

## Method by item group

### Section 2 (R01-R10): Taylor jets and the square root

* **Jets.** The base point is x = 0. Because the coefficients are generic,
  this means any point of Omega. F and P are their generic second-order
  Taylor polynomials, F = F0 + sum F_i x_i + 1/2 sum F_ij x_i x_j with
  F_ij = F_ji one symbol, and the same for P. This is exact for every second
  derivative at the base point. The t coordinate is t + tau, with t a symbol
  (the base value) and tau the coordinate offset. The program differentiates
  in (x, tau) and then sets x = tau = 0.
* **The square root u.** u is a positive symbol U with a hand-written
  derivation. For an expression e, D_i e = de/dx_i + (de/dU) F dF/dx_i / U
  and D_tau e = de/dtau + (de/dU)(t + tau)/U. This is the chain rule for
  U = sqrt(F^2 + t^2). The second derivatives of U are evaluated at the base
  point, where U means U0 = sqrt(F0^2 + t^2). Only after differentiation,
  t = F0 (s^2 - 1)/(2 s) and U0 = F0 (s^2 + 1)/(2 s) with s > 0 are
  substituted. This is the rational parametrisation of U0^2 = F0^2 + t^2.
  The map s -> t is a bijection from (0, oo) onto R, and it gives U0 > 0, so
  an identity of rational functions in s holds for every real t. Every R
  comparison is then an identity in a rational function field.
* **Arbitrary h (R07, R08).** h enters through its 2-jet
  h0 + h1 (zeta - zeta0) + h2/2 (zeta - zeta0)^2 at zeta0 = t/F0, with
  zeta = (t + tau)/F(x). Here h0, h1, h2 stand for h(zeta0), h'(zeta0) and
  h''(zeta0). This is exact for second derivatives at the base point.
* **h = (1 + zeta^2)^(k/2) (R09, R10).** h is a formal sum
  sum_j c_j(zeta) Y^(k/2 + j) with Y = 1 + zeta^2, and the program
  differentiates it by d/dzeta Y^a = 2 a zeta Y^(a-1). In R09, k and m are
  symbols. The difference L - k h normalises to Y^(k/2-1) E(zeta), and the
  check is E = k (k - m - 2) zeta^2 exactly. E vanishes identically iff
  k = 0 or k = m + 2, and the configured k is then tested. In R10, h, h'
  and h'' at zeta0 are computed exactly with sqrt(1 + zeta0^2) =
  sigma = (s^2 + 1)/(2 s). The program checks sigma^2 = 1 + zeta0^2.
* **Linear algebra.** Matrices are sympy `DomainMatrix` over
  Q(s, F0, F_i, F_ij, P0, P_i, P_ij, h0, h1, h2). Denominators are cleared,
  then the adjugate and the determinant are computed division-free in the
  polynomial ring. The program checks adj * M = det * I as an internal
  consistency check. Comparisons are equalities in the fraction field.
  R08 compares (F/u) tr(M^-1 W) directly in standard coordinates. It does
  not use the basis S. R10 forms sum_ij adj(D^2u)_ij w_ij literally.
* **What each R item checks.** R01, R02, R06 and R07 compare entries. R02
  also checks det S = 1 and that F/u and F^2/u^3 are positive. R03 and R08
  use determinants and traces. R04 and R05 are symbolic in m. They use the
  power-product normaliser (below) with independent positive bases F, P,
  det H, u. R05 also checks 1 + zeta^2 = u^2/F^2. R10 checks that the
  factor det(D^2u)(u/F) h is positive: sigma > 0, h = sigma^k, and
  det D^2u > 0 by R03 when det H > 0. It also checks that 11/12 is
  (n+1)/(n+2) at n = 10.
* R01-R03, R06-R08 and R10 are checked for m = 1, 2, 3 only. R04, R05 and
  R09 are checked for symbolic m (and symbolic k in R09).

### Radial and autonomous items (Q, L, T, S)

* **State and derivation.** The state is r, F, y, P (positive symbols) and
  Z = P' (a real symbol). A free y' (`yp`) and a free P'' (`Zp`) are
  separate symbols. X = d/dr is a hand-written derivation:
  X e = e_r + e_F y + e_y y' + e_P Z + e_Z Z'. y' and Z' come either from
  eq. (radial) solved for symbolic m, gamma, k, or from the free symbols.
  A = r y/F, B = r G/y, C = -r Z/P and D = C/B are state functions, and the
  dot is r X. No sympy `Function` is used.
* **Normaliser.** An expression is expanded into a sum of
  coefficient * prod base^exponent over positive bases. Each exponent is
  canonicalised as a reduced rational function of (m, gamma, k, n) with a
  monic denominator. Coefficients are summed per exponent key and cancelled.
  Since the bases are independent positive quantities, a zero result proves
  the identity. Signed symbols (Z, P'') may only carry integer exponents,
  and the program checks this.
* **Q01: radial Hessian.** A radial function is a 2-jet in rho = |x| at
  radius r. It is differentiated with D_i = d/dx_i + (x_i/rho) d/drho and
  evaluated at x = r n, rho = r. For m = 1, 2, 3 and m = 9, n is the inverse
  stereographic image of symbolic tau in R^(m-1); the program checks
  |n|^2 = 1 exactly. The points e_1 and the pole are added, and n = -1 for
  m = 1. The checks are: the spectral form
  y' n n^T + (y/r)(I - n n^T) entrywise, H n = y' n, H v = (y/r) v on a
  basis of n-perp, det H = y'(y/r)^(m-1), and
  tr(H^-1 D^2P) = P''/y' + (m-1)P'/y. For m <= 3, det and trace use the
  symbolic direction. For m = 9 they use e_1, the pole and one rational
  direction (tau_i = 1/(i+1)); the symbolic m = 9 direction checks only the
  eigen-structure.
* **Q02.** E1_rad = r^(m-1) E1_red, and
  E2_rad = y' y^(m-1) E2_red - (kP/F) E1_rad, with symbolic m, gamma, k.
  The multipliers are positive, so the two systems are equivalent.
* **Q03 and Q04** compare the configured k(9), gamma(9) and eq. (radial) at
  m = 9 with eq. (constants) and eq. (regular) as printed (G at line 309,
  Z' at line 314).
* **L01 (rewritten for UPDATE 1).** q and j are primitive positive
  symbols. y is not used to define them.
  * From eq. (fixed-point) by the fundamental theorem of calculus,
    f_s = q and p_s = -k j q^(1-m). The chain rule with d(r^2/2)/dr = r
    then gives y = r q and P' = -k r j q^(1-m). The program checks that
    these agree with the definitions at line 234: q = y/r and
    j = -y^(m-1) P'/(k r^m).
  * Both averages are carried as structured integrals: a prefactor, the
    variable, the limits, the kernel power v^(m-1), and the factors
    f(v^2 s) and p(v^2 s)^(-gamma), or p(v^2 s)^(1-gamma) for the second.
    Here f and p are arbitrary, shown only by name and argument, and m and
    gamma are symbolic.
  * The program substitutes v = rho/r (dv/drho = 1/r > 0, limits
    [0, 1] -> [0, r]) with s = r^2/2. It checks that r^m q^m becomes exactly
    m int_0^r rho^(m-1) F(rho) P(rho)^(-gamma) d rho, and that k r^m j
    becomes k int_0^r rho^(m-1) P(rho)^(1-gamma) d rho, with
    F(rho) = f(rho^2/2) and P(rho) = p(rho^2/2). The comparison covers the
    prefactor, the variable, the limits, the kernel power, and each
    factor's name, argument and exponent.
  * Exact cross-check: f and p are generic quadratics, gamma is -1 or -2,
    m is symbolic, and both sides are integrated by the power rule.
  * Self-test: with f(s) in place of f(v^2 s) in the first average, the
    structural check and both polynomial tests must reject the statement,
    and they do. If they did not, L01 would fail.
  * Then y^m = r^m q^m = m I1 and y^(m-1) P' = -k r^m j = -k I2.
  * Both integral equations are differentiated with I1' and I2' from the
    fundamental theorem of calculus. The derivative of the first is
    m (y^(m-1) y' - r^(m-1) F P^-gamma), which is m times the first
    equation of eq. (radial). The derivative of the second, at y' = G, is
    y^(m-1) (P'' - Z'_radial), where Z'_radial is eq. (radial) solved for
    P'' (the same function the T items use).
  * In-memory mutation tests reject a wrong second-average exponent,
    p(s) in place of p(v^2 s), and a wrong Z'.
* **L02.** The averages at f = p = 1 are evaluated exactly:
  int_0^1 v^(m-1) dv = 1/m. The Hessian of g(|x|^2/2) at 0 is g'(0) I, for
  m = 1, 2, 3 and m_fix. p_s(0) at m_fix is compared with the printed
  -11/9.
* **T01-T04.** r X applied to A, B, C, D, with symbolic m, gamma, k. T03
  also checks Cdot = C + C^2 - r^2 P''/P with a free P''. T05 substitutes
  the configured constants into the same right-hand-side functions. It does
  this by two routes, sympy `Poly` and the program's own `QPoly`, and
  compares both with eq. (autonomous) typed from lines 333-335.
* **T06.** Truncated Taylor series in s = r^2/2 up to order 2. f_ss(0),
  f_sss(0), p_ss(0) and p_sss(0) are free symbols, and p_s(0) = -k/m comes
  from L02. A = 2 s f_s/f, B = (f_s + 2 s f_ss)/f_s, C = -2 s p_s/p and
  D = C/B. The program checks the coefficients 0, 2 for A (r^2 = 2 s), 1
  for B, and 0, 22/9 for D. It checks that these coefficients do not depend
  on the free jets, and that the leading coefficients are positive.
* **S01.** Exact power products: rational coefficient * prod p^(e_p) *
  r^e, with p prime and 0 < e_p < 1. By unique factorisation this form is
  canonical, so the constant ((63/4)(9/2)^8)^(-11/12) is handled exactly.
  The program computes A, B, P = (F/det D^2F)^((m+2)/(m+3)), beta, C, D and
  both equations of eq. (radial) from F = r^(9/2).

### Box items (B, G, X)

* **Representation.** Polynomials are dicts of exponent tuples with
  `Fraction` coefficients (`QPoly`). Nonnegativity on a box is certified
  when every Bernstein coefficient after the affine map to [0,1]^3 is
  nonnegative, with bisection available. A negative vertex value is a
  genuine refutation. V is built from the general-m right-hand sides at the
  configured (m, k, gamma), and T05 shows that it equals the printed V.
* **B01-B04.** B01 evaluates V(a*). B02 differentiates and compares with the
  printed entries, certifies each entry >= 0 on the box, and checks
  33/7 < 11. B03 restricts V_i to the upper face, checks that the result is
  affine with only the stated variables, and checks that it vanishes at the
  corner, which gives the form -sum c_j (ub_j - x_j). It reports c_j and
  also certifies -V_i >= 0 on the face with Bernstein coefficients. B04 does
  the same for the lower faces. Since UPDATE 1, B04 also requires the
  printed value V3|_{D=0} = 11 A (line 403), not only c A with c >= 0.
* **B05.** The program takes all 27 below/inside/above patterns. For each
  coordinate that is not inside, it certifies the required sign of V_i on
  the face piece where Pi z lies (a face, edge or vertex box): V_i >= 0
  below and V_i <= 0 above. That gives 54 conditions, all proved. Each term
  (z - Pi z)_i V_i(Pi z) is then <= 0.
* **B06.** (0, 1, 0) is in the box, strictly below every upper bound with
  margin 5/2, and it equals the T06 limit.
* **G01.** Bernstein certificates for 0 <= BD and BD <= 33/2 on the box,
  BD at a* = 33/2, and the exact maximum of C used by G02 and G03.
* **G02.** d log F/d log r = A, d log y/d log r = B and
  d log P/d log r = -C by the derivation. The bound exponents follow from
  the interval product [lo, hi] x [0, log(R/r0)], which gives
  [min(lo, 0), max(hi, 0)] times log(R/r0). They match the printed exponents
  (0, 9/2), (0, 7/2) and (-33/2, 0). The program also checks
  1 <= 4^(9/2) <= 9^(9/2) and 9^(-33/2) <= 4^(-33/2) <= 1 exactly.
* **G03.** The certificate is
  (33/2)P0/r0 - C P/r = (33/2 - C)P0/r0 + C(P0 - P)/r0 + C P (r - r0)/(r r0),
  and every factor has a known sign. The program also checks P' = -C P/r and
  that C_max <= 33/2 on the box.
* **G04** uses the Q01 and L02 results at m_fix. **G05** applies the
  U-derivation three times to sqrt(1 + t^2) at t = 3/4, U = 5/4. The result
  is d^3/dt^3 = -2304/3125, which is not 0.
* **X01.** All work is exact in Q[m][A, B, D], with k = m + 2 and
  gamma = (m+3)/(m+2) as polynomials in m after clearing gamma's
  denominator. From V1 = 0 and A != 0, A = 1 + B. Then (m+2) V2/B is linear
  in D, and D is eliminated from (m+2) V3 by
  R = a1^2 P3(-a0/a1) = B (r2 B^2 + r1 B + r0). This is valid because
  a1 = (m+3) B != 0. So Q_m = B^2 + b_m B + c_m with
  b_m = (-m^2 + 2m + 7)/8, c_m = (m^2 + 2m - 1)/8 and
  disc_m = (m^4 - 4m^3 - 42m^2 - 36m + 81)/64 = (m - 1)(m - 9)(m + 3)^2/64.
  For each m the roots are handled in exact Q(sqrt disc) arithmetic, and
  the signs of B, A = 1 + B and D = -a0/a1 are decided exactly. The search
  for m_min runs m = 1..60 and stops at the first hit.
  * m = 1: disc = 0, with a double root B = -1/2 < 0.
  * 2 <= m <= 8: disc < 0, so there is no real root.
  * m = 9: Q_9 = (B - 7/2)^2, so B = 7/2 has multiplicity 2. It gives
    D = 33/7 and the point (9/2, 7/2, 33/7) = a*, with V(a*) = 0 checked.
    So a* is the only stationary point with A, B, D > 0, and it is a
    degenerate (double) one.
  * m = 8: disc_8 = -847/64 < 0, so there is no real stationary point with
    A, B != 0. In particular there is none with A, B, D > 0.

## What is and is not covered

* **Covered.** The algebraic identities and finite exact inequalities listed
  in TASK.md. For R01-R03, R06-R08 and R10 that means m = 1, 2, 3; R04, R05,
  R09 and the Q/L/T items are for symbolic m, gamma, k.
* **Not covered (analysis, not machine-checked).**
  * Lemma local: the contraction-mapping argument, Lipschitz constants,
    smoothness by induction, and smooth extension at x = 0.
  * The Gronwall and squared-distance invariance argument (lines 411-421),
    including the C^1 property of the squared distance to a box.
  * The continuation argument of Proposition global, and the compactness
    and limit at R.
  * Taylor's theorem, which turns T06's exact coefficients into O-terms.
  * The fundamental theorem of calculus in L01 and G02, and monotonicity of
    x -> x^e beyond the exact sample check.
  * Extension of eq. (reduced) to x = 0 by continuity.
  * Section 2 for general m beyond 1, 2, 3 (except R04, R05, R09).
  * Q01 det and trace at m = 9 in a fully symbolic direction. Those are
    checked at three exact directions plus the symbolic eigen-structure;
    O(m) invariance is not machine-checked.
  * The eq. (affine) form with w the literal determinant power, which would
    need fourth-order jets. R10 uses w = P h(zeta), as TASK.md specifies,
    and R05 supplies the equality.
* A passing check does not establish statement fidelity or novelty, and it
  does not establish hypotheses that the paper inherits.

## Reading choices

* X01 always studies the m = 9 system, as TASK.md states it, under the
  configured k(m) and gamma(m). The m-eight control does not list X items,
  so X01 still holds under that control. The program adds a `# ` line with
  the number of positive stationary points of the m_fix system.
* B04 (UPDATE 1) requires c = 11, as printed at line 403. The value line
  still reports the computed c, which is 10 under k-m-plus-1 and m-eight.
* B03 values print `missing` when the restricted component is not of the
  stated corner-vanishing affine form.
* G02 and G03 take the A and B bounds from the configured box and the C
  bound from G01's exact maximum of BD on that box. They then compare these
  with the printed exponents and constant.

## Negative controls (python and python -O give identical outcomes, exit 1, no traceback)

| control | items not holding |
| --- | --- |
| `k-m-plus-1` | R05 R09 R10 Q03 Q04 L02 T05 T06 S01 B01 B02 B03 B04 X01 |
| `gamma-inverse` | R04 R05 Q03 Q04 T05 S01 B01 B02 B03 B05 X01 |
| `corner-perturbed` | B01 B03 B05 G01 G02 G03 X01 |
| `d-bound-12` | B01 B02 B03 B05 G01 G02 G03 X01 |
| `m-eight` | Q03 Q04 L02 T05 T06 S01 B01 B02 B03 B04 B05 |

After UPDATE 1, B04 now also fails under k-m-plus-1 and m-eight, because
V3|_{D=0} = 10 A there. The other lists are unchanged. Each required
failure occurs: R09 under k-m-plus-1, R05 under gamma-inverse,
B01 and B03 under corner-perturbed, B02 under d-bound-12, and B01 under
m-eight. Under m-eight the program also reports that the m = 8 system has no
real stationary point with A, B, D > 0, because disc_8 = -847/64 < 0.

In-memory mutation tests were also run (no files written). They mutate
T02/T03/T04 right-hand sides, the u-power in R01, the exponent in R03, the
m zeta h' coefficient in R08, the sign in R07, the Q01 determinant exponent,
and the G03 certificate. They also include a polynomial that is negative
only in the interior of a box. Each mutated statement is rejected, and the
true statements are still accepted.

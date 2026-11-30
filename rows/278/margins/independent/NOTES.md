# Independent checker notes: family 278 (Coulomb paper margins)

Written by Anthropic Claude (Claude Code) as an independent implementation.
Only `TASK.md` and `tex/` were read. This is a finite exact computation
together with short written arguments. It is not a formal proof and not
human review.

Run (from this directory):

    uv run --no-project --python 3.13 --with python-flint==0.9.0 --with sympy==1.14.0 python independent_check.py

- Result: all 45 items `holds`, `RESULT: holds`, exit 0, under both `python` and `python -O`.
- `summary_sha256 = 3fef0cccaeb7fb80772699100c0ccffd4f4ad5fe119466a4ee9340b82619bdcb`
- Runtime: about 23 s wall time for a plain run. The plain-run stdout is in `output.txt`.

Value lines:

    value ext_gap_floor_1e8 4363416
    value strip_series_floor 8480189
    value third_gap_D100 359/1000
    value exp_margin_D100 88/1125
    value a_sq_half 2401/5000
    value weighted_div_floor_1e6 -1770966
    value spin_ratio_floor_1e6 5828427

## General method

- Rationals are `fractions.Fraction` or `sympy.Rational`. A symbolic identity
  counts only if `cancel(together(expand(lhs - rhs)))` is exactly 0. Noncommutative
  identities count only if `expand` gives exactly 0.
- Transcendental comparisons are decided in one of two ways. Some are squared
  exactly, e.g. A12, C09, C10, A06 and the `sqrt2` floor. The rest use
  `flint.arb` at 320 bits, and a comparison counts only when it is certain
  (python-flint returns False for overlapping balls). Floors are taken only when
  `arb.floor().unique_fmpz()` exists.
- Section 1 polynomial bounds hold for every D >= 100, i.e. for x = 1/D in
  (0, 1/100]. Each is proved with a Sturm root count (`Poly.count_roots`): there
  is no root in (0, 1/100] and the value at 1/100 is positive, so by the IVT
  the polynomial is positive on the whole interval. A sign at the midpoint is
  checked too, for consistency.
- Pointwise differential identities (A02-A04, E03, O03) use **generic
  polynomial test functions with symbolic coefficients**:
  - n = s^2 with s a generic quadratic in x, y, z (no sqrt and no exp).
  - The angle is theta = 2 atan(tau) with tau a generic quadratic. Then
    cos theta = (1 - tau^2)/(1 + tau^2), sin theta = 2 tau/(1 + tau^2) and
    grad theta = 2 grad tau/(1 + tau^2), so everything is rational.
  - After differentiating, each identity is evaluated at the origin.

  This is a jet argument. Each identity has differential order at most 2, has
  constant coefficients and is translation invariant. Its value at a point
  depends only on the 2-jets of the data there. A generic quadratic with
  symbolic coefficients realizes an arbitrary 2-jet at the origin, so exact
  cancellation there proves the identity at every point. The identities that
  hold only under an equation (the angle equation, div(n grad delta) = n q delta,
  div(w grad f) = -2 d w f) are checked in multiplier form,
  `lhs - rhs - M * (equation) == 0`, with M explicit.
- A08 is checked in Cartesian coordinates. U(p, z) and s(p, z) are generic
  quadratics in (p, z), composed with p = sqrt(x^2 + y^2). The check is at a
  generic point (P0, 0, Z0) with P0 > 0, which loses no generality by axial
  symmetry.
- O01 is a full identity in x, y, z, with a generic horizontal unit vector
  omega = ((1-t^2)/(1+t^2), 2t/(1+t^2), 0) and a generic quadratic w.
- A05 uses a generic polynomial in z. The trial identity is reduced modulo
  S^2 + C^2 - 1 after replacing sin(az) and cos(az) by the symbols S and C.

## Per-item methods (brief)

- **S01.** Both factorization identities are applied to f = (cubic with
  symbolic coefficients) * e^{-t rho}, with t and l symbolic. Cubics are
  enough, because a 2nd-order operator that kills 1, rho and rho^2 is zero.
  The eigenfunction identities are checked exactly. For l >= 1, write
  l = 1 + m: then 2(l+1)^2 - 8 = 2m^2 + 8m, which has nonnegative coefficients.
- **S02.** The slope (pi/2)/(D/4) = 2pi/D is symbolic. For the cos/sin pair,
  the gradient sum is reduced modulo S^2 + C^2 - 1. The bounds pi^2 < 10 are
  certified with arb.
- **S03.** The geometry gives distance >= 3D/2, attraction <= 2/(3D) < 1/D,
  and 4/D + 4/D = 8/D. Subtracting the two sides and multiplying by D > 0
  gives linear inequalities in D with thresholds **D >= 14** and D >= 56. Both
  are increasing in D, so both hold for all D >= 100. (See the TASK note below.)
- **S04.** The antiderivative is checked by its derivative
  (-4R^2 e^{-2R}), by its limit 0 at infinity, and by sympy `integrate`. The
  D-derivative is -(D^2/16) e^{-D/2} < 0. At D = 100 the bound reduces to
  e^50 > 2602, and the 4th Taylor partial sum of e^50 already exceeds that.
- **S05-S07.** Exact expansion and the Sturm positivity on (0, 1/100]. In S06,
  max(80x^2, 2x + 40x^2) = 2x + 40x^2, which needs x <= 1/20.
- **S08.** The factor is 1 + c^2 with c = cutoff = 1/3, and it is compared
  with the printed 10/9. The margin polynomial is identical to
  1/9 - 2x - 1160x^2/9 and is positive on (0, 1/100]. Also 0.98 * 10/9 = 49/45.
  At D = 10^200: k0^2 >= 1 - 80x^2 > 0.98 and gamma^2 <= 1 + 2x + 40x^2 < 49/45.
- **C01.** Triangle inequality (r - 3r/4 = r/4). The factor 1 + c^2 is
  compared with 10/9.
- **C02.** Sympy series in u = 1/r of u(1 - 2uw + u^2 Y)^{-1/2}, using
  |omega| = 1. The nuclear expansion gives 0 at order r^-2 and
  -D^2(3 omega_z^2 - 1) at order r^-3 (Legendre P2).
- **C03, C04.** The exponential factor is divided out exactly with `powsimp`,
  and the Laurent coefficients in 1/r are read off. In C04 the spherical
  Laplacian is an abstract symbol, written LapS_Y for Delta_S Y. The radial
  profile is a generic Laurent polynomial.
- **C05.** (i) H' = 2e^{2kr} r^{-2(beta+1)} I with I' = -e^{-2kr} r^{2beta+2} G
  substituted. (ii) and (iii) use **noncommutative** sympy symbols for
  Delta_S, c2, c3 and a0, so the operator order in a1 and a2 is tested.
- **C06.** The full conjugated Q-operator is
  B - h''/2 + (k - (beta+1)/r)h' + K0 h/r^2 + sum_{m=2}^{6} C_m h r^-m.
  B, Delta_S, C_m, W_m, Q, phi and T_j are noncommutative, and a_i are
  commutative. The operator is applied by sympy differentiation to
  sum_{j=2}^{4} T_j r^-j, so no action formula is assumed. In the source,
  Q phi is set to 0 (this is the W_1 = 2 term). Checks:
  - The source coefficients equal S_2, S_3 and S_4.
  - At orders j = 2, 3, 4, the residual is exactly B T_j - (printed RHS_j).
  - C_3 is absent through order 4, and at order 5 it appears exactly as C_3 T_2.
- **C07.** Delta_S = sum_{i<j} (x_i d_j - x_j d_i)^2 is applied to polynomial
  extensions. The profile is a_0 = al1 z + al3 z^3 + al5 z^5, W_2 = x.Y, and
  the point is a generic equatorial point given by a rational parameter. With
  B^-1 Q = b a scalar, T_4|eq = (1/2) b Delta_S T_2 = -a_0'(0) b^2 Y_z.
- **C08.** The exact square identity is
  c(2x^2 + y^2) - 2xy = (2^{1/4}x - 2^{-1/4}y)^2 with c = 2^{-1/2}.
- **C09.** Both product-rule identities are checked for a 3-vector of generic
  cubic functions. The m identities are checked for a generic polynomial n.
  The constants are checked exactly: 32 < 100^2 and 32 < 84^2.
- **C10.** radsimp gives exactly 3 + 2sqrt2. The bound < 6 is 8 < 9.
- **A01.** Symbolic trig gives -d sin 2theta = -d sin 2delta and
  n cos^2 theta = n sin^2 delta. The endpoint values are exact. Written reasons:
  - q = d sin(2 delta)/delta lies in [0, 2d] on [0, pi/2]: sin(2 delta) >= 0
    there, and sin u <= u gives sin(2 delta) <= 2 delta.
  - sin delta <= delta holds for delta >= 0, because (delta - sin delta)' =
    1 - cos delta >= 0.
  - sin delta >= (2/pi) delta on [0, pi/2] (Jordan) holds because sin is
    concave there. The chord from (0, 0) to (pi/2, 1) has slope 2/pi, and
    sin(pi/2) = 1 = (2/pi)(pi/2).
  - Squaring the nonnegative sides gives (4/pi^2) delta^2 <= sin^2 delta <= delta^2.
- **A02-A04.** Generic jets as above. The divergence fields are:
  - A03(i): X = (1/2) phi^2 g grad g.
  - A03(iii): X = w xi^2 grad f/(2f), with multiplier xi^2/(2f).
  - A04: X = n delta xi^2 grad delta. The boundary flux on z = 0 with
    nu = -e_z is checked to equal -n(-delta_z/delta) F_1^2.
- **A06.** Cartesian sympy with positive x, y, z: r^2|grad(z/p)|^2 = (1+s^2)^2,
  (r/p)^2 = 1 + s^2, div e_p = 1/p and div(x/r) = 2/r. The total
  sqrt5/2 + 22 < 100 is checked by squaring (5 < 4 * 78^2).
- **A07.** The symbolic equality with the printed form is exact. The bounds
  > 0.0436 and > 0.03 are certified with arb.
- **A09.** The closed form 20[(1 + X/4) cosh sqrt X + (5 sqrt X/4) sinh sqrt X]
  with X = mu^2 C L^2 comes from theta = x d/dx applied to cosh. It is
  evaluated with arb and must lie in the exact rational bracket. The bracket's
  tail argument is my own: for l >= N the term ratio
  ((l+2)/(l+1))^2 X/((2l+1)(2l+2)) is decreasing in l. N starts at 80 and
  doubles until the ratio is < 1/2, and then tail <= t_N/(1 - rho_N). The
  bracket is [S_N + t_N, S_N + t_N/(1 - rho_N)]. For X = 100 the sum is
  8480189.337..., which is < 10^8.
- **A10.** The identities are checked with m(p, t) and m(p, s) generic cubics
  in p. The inequalities use the certificates below, with A = |x|, B = |y|,
  A + B <= eta <= 1. Each is an exact polynomial identity whose right side is
  a sum of nonnegative products.
  - eta - (B + A^2) = (eta - A - B) + A(1 - A).
  - 3 eta - (2A^2 + B) = 3(eta - A - B) + A(3 - 2A) + 2B.
  - 6 eta - (2 eta + 4 eta^2) = 4 eta(1 - eta).
  - For l kernels, 6l + 4l(l-1) = 4l^2 + 2l, and
    20(1+l)^2 - (4l^2 + 2l) = 16l^2 + 38l + 20.

  As the corrected TASK says, the bound is on the first two p-derivatives of
  the product, relative to the product.
- **A11.** Derivation (in the code `C2_from_sigma`):
  - Let Sigma bound sum_l 20(1+l)^2 (mu^2 C)^l L^{2l}/(2l)!. Since J >= 1,
    |J_p|, |J_pp| <= Sigma eta J.
  - Let g = J/m, so U~(z) = int_z^L g ds. Then
    g_p/g = J_p/J + m (1/m)_p, so |g_p| <= (Sigma + 1) eta g.
  - g_pp/g = J_pp/J + 2(J_p/J)(m (1/m)_p) + m (1/m)_pp, so
    |g_pp| <= (Sigma + 2 Sigma eta + 3) eta g <= 3(Sigma + 1) eta g, using eta <= 1.
  - Differentiating under the fixed-limit integral transfers both bounds to U~.
  - Write a_z = U~_p/U~ and b_z = U~_pp/U~ at height z. For
    U = U~(z)/U~(0): U_p/U = a_z - a_0 and
    U_pp/U = b_z - b_0 - 2 a_z a_0 + 2 a_0^2.
  - Hence |U_p| + |U_pp| <= [2(Sigma+1) + 6(Sigma+1) + 4(Sigma+1)^2 eta] eta U
    <= [8(Sigma+1) + 4(Sigma+1)^2] eta U.

  So **C_2 = 8(Sigma+1) + 4(Sigma+1)^2**. With the exact upper bracket
  Sigma = 8480189.34 this gives C_2 = 2.8765e14 < 10^30. The bound <= 10^8 would
  also be enough (about 4e16). The algebra of the eta <= 1 steps is checked
  symbolically.
- **A12.** At the worst case k = 0.99 and r = 10^6 the statement reduces to
  16k^2 > 5(1 + eta0 + 10^-4)^2, which is checked exactly. The left side
  decreases in k and r. The floor value comes from an exact isqrt and is
  cross-checked with arb.
- **A13, A14, P01, P02, P04, P05.** Rational arithmetic. A14's variance
  identity is checked symbolically and on a rational 3-point measure. The
  bound Delta s + 0.03(1 - s) = 0.03 + (Delta - 0.03)s is linear in s.
- **E01.** Explicit unnormalized antisymmetrized tensors
  A(u (x) v (x) w) = sum_sigma sgn(sigma) (permuted tensor) in (Q^6)^{(x)3}.
  These are dict tensors with spin-orbital index 2a + spin and inner product
  <.,.>/6. No determinants are used.
  - The 20 basis tensors are orthonormal, and one-body operators preserve
    antisymmetry.
  - For a spin-coherent rational unit f = (2/3 up, 2/3 down, 1/3 ...), N_f is
    symmetric and idempotent with trace 10.
  - Gamma is a rational 3-term mixture. It is PSD by exact LDL pivoting and
    has trace 1.
  - gamma_ab = Tr(Gamma M(|e_b><e_a|)) has trace 3, and gamma >= 0 and
    1 - gamma >= 0 by exact PSD tests. The characterization is consistent for
    A = |f><f|.
  - Tr(gamma P~) <= 2, and equality holds for (g up)^(g down)^(h up) with
    g = (1,2,2)/3 and h = (2,1,-2)/3.
- **E02.** The same tensors with a symbolic symmetric q (6 symbols) and a
  symbolic f (3 symbols). The identity is checked by exact expansion.
- **E03.** Generic jet for sqrt(n) Delta sqrt(n), and the Lagrange identity
  for three orbitals in symbols. The bound then follows by Cauchy-Schwarz
  component by component.
- **O02.** Symbolic |grad rho|^2 and Delta rho. The certificate is
  9(1+u)^3 - (3+2u)^2 = 9u^3 + 23u^2 + 15u >= 0 with u = |x|^2, which gives
  Delta rho <= 3.
- **O03.** The quadratic partition uses the rational parametrization with a
  generic tau. The identity sum chi grad chi = 0 and the no-cross-term
  identity hold by generic jets. With eta = eps/(1+K), eta <= eps and
  eta(1+K) = eps.
- **O04.** Symbolic. The integrand ratio simplifies to 1. sympy limits give
  (2beta-7) log p/p -> 0 and 2 eps p + (2beta-7) log p -> oo.
- **P03.** f = atan q - q/(1+q^2) has f(0) = 0 and f' = 2q^2/(1+q^2)^2 >= 0.
  The derivative formulas use l = log Q with Q a generic quadratic, as a jet
  at p = 0.
- **P06.** All 4096 subsets of {1/q : q <= 8} ∪ {2/3, 3/5, 3/4, 5/7} are
  checked exhaustively. General reason: Z = 2 + ceil(C_B) >= 2 + C_B > C_B.
  If 1/Z were in B, then C_B >= 1/(1/Z) = Z, which is a contradiction.

## Negative controls

Each control exits 1 with `RESULT: fails` and no traceback, under both
`python` and `python -O`. The failing items are:

| control | failing items |
| --- | --- |
| `mu-fifth` | A07, A09, P01 |
| `strip-L5` | A07 |
| `a-099` | P05 |
| `eta0-1e-200` | P01, P02 |
| `cutoff-tenth` | S08, C01, P05 |
| `C-1000` | A09, A11 |

Notes on the extra failures:

- P01 under `mu-fifth` and `eta0-1e-200`: P01 compares the parameters in use
  with the printed 06:12 values.
- A09 under `mu-fifth`: mu^2 C = 4 > 1.
- A11 under `C-1000`: Sigma is about 1.57e17, so the derived C_2 is about
  9.9e34 > 10^30.
- Under `mu-fifth`, A11 still holds: Sigma is about 6.1e11, so C_2 is about 1.5e24.

Changed values:

| control | changed values |
| --- | --- |
| `mu-fifth` | ext_gap 3755489, strip_series 611308146216 |
| `strip-L5` | ext_gap 2863416, strip_series 20035 |
| `a-099` | a_sq_half 9801/20000 |
| `cutoff-tenth` | exp_margin -69/3125 |
| `C-1000` | strip_series 157320775546181779 |

## Things in the TeX / TASK that looked wrong or ambiguous

1. **TASK.md S03 (transcription error, not the paper):** "-8/D >= -1/2 - 1/D
   (true iff D >= 18)" is wrong. The inequality is 1/2 - 7/D >= 0, i.e.
   D >= 14. With the paper's displayed -20/D^2 term included it would be
   D >= 10. The paper itself (01:192-196) only says "for D >= 100", which holds.
   The checker prints a diagnostic line about this. The coordinating agent has
   confirmed the correction.
2. **03:341-348 and 03:306 (not an error):** "C_2 < 10^30 with ample slack" is
   correct. My explicit derivation gives about 2.9e14 (about 4e16 using only
   Sigma < 10^8).
3. **02:744-786 (reading):** the inequality |Re<bG, S>| <= |b| ||S|| uses
   |bG|^2 = 2b^2, i.e. two spin components of size b. The constant
   c = 2^{-1/2} is then sharp for the square certificate. No problem.
4. **03:693-707 and 06:373-378 (wording):** "|U_pp| + 3|U_p| <= 3C_2 eta0 U"
   is stated as "at most 4*10^30 eta0 U". The 4 is slack over 3 and is
   harmless.
5. **06:12 versus the lemma (not an error):** the quantitative lemma needs
   M >= 10^4, and the definition supplies M > 10D = 10^201, which is consistent.
6. **03:494-505 (consistent):** the bound |div Y| <= 100/r has a large margin
   (about 23.1/r).

I found no mathematical error in the paper in these 45 items. All
discrepancies were in the TASK transcription (S03, and the A10 wording that
was corrected mid-task).

## Coordinator note (added after the run, not by the independent agent)

- The independent agent was one Claude subagent. It read only `TASK.md` and
  `tex/`. It did not see `check.py`, `identities.json` or the review.
- While it was working, the Codex review of `check.py` found the S03
  threshold error (TASK.md said D >= 18, the correct value is D >= 14), the
  A10 wording error and the endpoint-sign defect in the polynomial helper.
  The coordinating agent sent one message with these three corrections and
  fixed S03 in `TASK.md`. The agent had already found the S03 error itself
  (item 1 above).
- No line of `independent_check.py` was edited by the coordinating agent.
  Its stdout is recorded unchanged in `output.txt` and `logs/controls/`.
- Its C_2 chain (about 2.9e14) differs from the one in `PROOF.md` section 3
  (about 4.315e14). Both are explicit upper bounds below 10^30, and the
  canonical summary records only the verdict.
- Under `mu-fifth` and `eta0-1e-200` this implementation also fails P01,
  because it checks the printed values of 06:12. `check.py` does not fail
  P01 there. The controls' designated items fail in both.

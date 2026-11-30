# Written arguments for the family 278 ledger

These short arguments extend the exact checks in `check.py` where a check
covers a finite instance or where the paper leaves a constant unstated.
Locations are files under `build/sections/` of the pinned paper.

## 1. Bounds for every D >= 100 (items S03, S05-S08)

Section 1 states its numerical bounds for every D >= 100. With x = 1/D,
each bound has the form P(x) > 0 (or >= 0) for a polynomial P with rational
coefficients, on 0 < x <= 1/100. `check.py` isolates the real roots of P
exactly (sympy `real_roots` over QQ) and requires that no root lies in the
open interval (0, 1/100). P is continuous, so its sign is constant on that
open interval. The checker reads that sign at the interior point 1/200 and
requires it to be positive. (If P had no interior root and P(1/200) = 0,
P would be identically zero.) The included endpoint is checked separately:
P(1/100) > 0 for a strict bound, P(1/100) >= 0 otherwise. So the bound
holds for every D >= 100.

An earlier draft read the sign only at the endpoint 1/100. The AI review
showed that this accepts 100x - 1, which is zero at 1/100 and negative
inside, and the helper was corrected before any result was recorded.

For S03 the two comparisons are made by subtracting the original sides.
The IMS cost -20/D^2 is common to both bounds and cancels, leaving
1/2 - 7/D (zero at D = 14) and 1/8 - 7/D (zero at D = 56). Both are
positive for D >= 100, as the paper needs.

Item S06 also uses |s - 1| <= |s^2 - 1| for s > 0. This holds because
|s^2 - 1| = |s - 1|(s + 1) and s + 1 >= 1.

## 2. Classical inequalities (item A01)

On [0, pi/2] the function sin is concave and agrees with 2x/pi at both
ends, so sin x >= 2x/pi. Also sin x <= x for x >= 0. Hence

- (4/pi^2) delta^2 <= sin^2 delta <= delta^2 on [0, pi/2];
- q = d sin(2 delta)/delta lies in [0, 2d], because 0 <= sin(2 delta) <=
  2 delta on this interval. The value at delta = 0 is the limit 2d.

`check.py` verifies the trigonometric identities and the limit exactly.

## 3. The strip constants (items A09-A11)

Here eta <= 1, C <= 100, mu = 1/10 and L = 10, as in
`03-angle-spectrum.tex:290-306`. Write x = m_p/m and y = m_pp/m. The
hypothesis is |x| + |y| <= eta at every point.

**Kernels (A10).** For K = m(p,t)/m(p,s), `check.py` verifies
K_p/K = x_t - x_s and K_pp/K = (y_t - x_t^2) - (y_s - x_s^2) + (x_t - x_s)^2.
Put u = |x| <= eta. Then |y - x^2| <= (eta - u) + u^2 <= eta, since
u^2 <= u. So

- |K_p| <= 2 eta K;
- |K_pp| <= 2 eta + 4 eta^2 <= 6 eta (times K).

For a product of l kernels, the logarithmic derivative is a sum of l terms.
So the first derivative is at most 2 l eta, and the second is at most
2 l eta + 4 l^2 eta^2 <= (4 l^2 + 2 l) eta, times the product. This is
<= 20 (1 + l)^2 eta, because 20(1+l)^2 - (4l^2 + 2l) = 16l^2 + 38l + 20.
Also (1/m)_p m = -x and (1/m)_pp m = 2x^2 - y. So |(1/m)_p| <= eta/m, and
|(1/m)_pp| <= (eta - u + 2u^2)/m <= 2 eta/m <= 3 eta/m.

**Series (A09).** The l-th term of J is mu^(2l) times an integral of a
product of l kernels over the ordered chain z <= t_1 <= s_1 <= ... <= s_l <= L.
That chain has volume (L - z)^(2l)/(2l)!. Each kernel is at most C. Since
mu^2 C <= 1 and L - z <= 10, the term is at most 10^(2l)/(2l)!. Write
Sigma = sum_{l >= 0} 20(1+l)^2 10^(2l)/(2l)!. `check.py` brackets Sigma
exactly: it sums the terms to l = 200 and bounds the tail geometrically,
since the term ratio decreases. This gives 8480189 < Sigma < 8480190
< 10^8.

**C_2 (A11).** The paper states C_2 < 10^30 "with ample slack" but gives
no explicit chain. Here is one.

1. J >= 1, and termwise differentiation gives |J_p|, |J_pp| <= Sigma eta
   <= Sigma eta J.
2. For g = J/m:
   - |g_p| <= (Sigma + 1) eta g;
   - |g_pp| <= (Sigma + 2 Sigma eta + 3) eta g <= (3 Sigma + 3) eta g.
3. U~(z) = int_z^L g ds inherits the same relative bounds, since g > 0.
4. U = U~(z)/U~(0). With a = log U~(z) - log U~(0):
   - |U_p|/U = |a_p| <= 2(Sigma + 1) eta;
   - |a_pp| <= 2((3 Sigma + 3) eta + (Sigma + 1)^2 eta^2);
   - U_pp/U = a_pp + a_p^2, so |U_pp|/U <= [2(3 Sigma + 3) + 2(Sigma+1)^2 + 4(Sigma+1)^2] eta.
5. So C_2 <= 2(Sigma + 1) + 2(3 Sigma + 3) + 6(Sigma + 1)^2, which is about
   4.315 * 10^14. This is below 4.32 * 10^14, and so below 10^30.

At z = L the bound is trivial, because U(p, L) = 0 for every p, so U_p and
U_pp also vanish there. `check.py` evaluates this chain exactly with the
upper bracket for Sigma. Under the `C-1000` control (C = 1000) the same
chain gives about 1.5 * 10^35, and A09 and A11 fail.

The strip subsolution in `lem:quantitative-gap` (A13) needs only C_2 <
10^30: the horizontal error is |U_pp| + 3|U_p| <= 3 C_2 eta0 U, which the
paper bounds by 4 * 10^30 eta0 U = 4 * 10^-30 U.

## 4. The charge rule (item P06)

Let B be a subset of (0, 1] and C_B = sup_{t in B} 1/t (0 if B is empty),
assumed finite. Then Z = 2 + ceil(C_B) is an integer >= 2 with Z > C_B.
If 1/Z were in B, then C_B >= 1/(1/Z) = Z, a contradiction. So
t_* = 1/Z is not in B. `check.py` confirms the rule exhaustively on all
2^11 subsets of an 11-point set. The general fact is this one-line argument.
The finiteness of C_B is the content of `lem:explicit-charge-finite`, which
rests on limit statements (ledger N09) and is not computed here.

## 5. What is not argued here

The analytic steps listed as N01-N11 in `identities.json` are not checked
or re-proved. They include the operator theory, the weighted and elliptic
estimates, compactness, Harnack, Agmon and trace arguments, and the limit
statements of section 6. The ledger checks only the explicit numbers and
algebraic identities that those steps use.

# Written arguments that extend the finite checks

`check.py` computes each item exactly, but some items are computed for a
fixed number of sites, a fixed dimension or at sample points, and many
items check only the algebraic step inside an inequality whose analytic
premises come from the source. This file gives the short arguments that
extend the finite checks to the full statements. They are written proofs,
not machine-checked proofs. The analytic premises each item takes from the
source are listed in its `premises` field in `identities.json`; they are
not proved here.

## 1. Vector identities in R^3 hold in every dimension (P06, P07, M01, M04, M08)

Each identity is a polynomial identity in inner products of a fixed number
of vectors (two to four). Both sides are bilinear or quadratic expressions
in the vectors, so each side is a polynomial in the Gram entries
(for example `|a|^2`, `a.b`, `|b|^2`). The identity holds in R^3 for
symbolic coordinates. The Gram matrix of at most three vectors in R^d
(d >= 3) can be realized by vectors in R^3. So the Gram-polynomial
difference vanishes on every realizable Gram matrix, and the identity holds
in every dimension. P07 has four vectors. Its two sides are both linear
combinations of the inner products `y_k . y_l`, and the identity holds
coefficient by coefficient, which does not depend on the dimension. For
d = 2 restrict to a coordinate plane.

## 2. Pairwise identities for N = 4 sites hold for every N (P08, P09, M05)

The quantities in P08 and P09 are sums over ordered pairs `(i, j)`, i != j,
of terms in which only the indices i and j occur. Group the pair `(i, j)`
with `(j, i)`. By the symmetry `g_ij = g_ji`, `b_ij = b_ji`, each unordered
pair contributes the same expression for every N. So an identity that holds
for N = 4 with all coefficients generic holds term by term for every N >= 2.
The N = 4 check includes every pattern (a pair and a disjoint pair, pairs
sharing one index). M05 is the Lagrange identity
`(sum x_i^2)(sum y_i^2) - (sum x_i y_i)^2 = sum_{i<j} (x_i y_j - x_j y_i)^2`.
Both sides are sums over pairs of indices of terms in `x_i, x_j, y_i, y_j`,
so the same argument applies.

## 3. The piecewise integrals of the cube family (S05, S07, P03, P04)

On a slice `x2 = t` the potentials restricted to `x1 >= 0` are
`max{x1, a}` and `max{x1, a + bt}`. By S01, both constants lie in (0, 1)
for every 0 < a < 1/2 and |t| <= 1. The breakpoints of the integrand on
[0, 1] are therefore exactly `a` and `a + bt`, and their order is the sign
of `t`. At t = 0 the two potentials coincide on the slice, so the slice
integrand is 0, which both printed cases of P03 give; t = 0 is a null set
for the averages. For the tilted path of P02, `a/2 <= a + s b t <= 3a/2 < 1`
for 0 <= s <= 1 and |t| <= 1, again by S01. The slice variable t is a real
(not a positive) symbol in `check.py`. On each subinterval between consecutive breakpoints, the active
piece of `max{x1, c}` is `x1` when the subinterval lies right of `c` and
`c` when it lies left of `c`. This depends only on the order, not on the
values. `check.py` reads off the active piece at the midpoint of each
subinterval at 16 rational sample points per sign of `t`, and requires
agreement and the order at every sample. By the argument above, this
identifies the pieces for every admissible (a, t). The integrals over each
piece are then computed symbolically in (a, t), and the t-averages
symbolically in a. The x1 < 0 half equals the x1 > 0 half because both
potentials are even in x1. The remaining d - 2 coordinates do not occur.

## 4. Statements for all alpha > 1/3 (S09, S10, S11)

S09 is an identity for symbolic alpha > 0; the forced log and power
simplifications are valid because a > 0 and every base is positive. S10
uses it. As a -> 0 the prefactor `2^(alpha-1) sqrt(1+a^2)` tends to
`2^(alpha-1) > 0`, and `a^((1-3alpha)/2)` tends to infinity exactly when
the exponent (1 - 3 alpha)/2 is negative, that is, alpha > 1/3 (computed as
a solution set). So the ratio tends to infinity for every alpha > 1/3. The exact limits at five sample values of
alpha are an extra check. S11: at alpha = 1/3 the sixth power of the ratio is
the polynomial `(1+a^2)^3/16`. Its derivative has nonnegative coefficients
times a, so it is increasing on a > 0. On the family's range 0 < a < 1/2
its infimum is 1/16 (the limit at 0, not attained) and its supremum is
125/1024 (the value at the excluded endpoint 1/2). For alpha < 1/3 the exponent is positive and the prefactor is at
most `2^(alpha-1) sqrt(5/4)`, so the ratio tends to 0. Hence, on this family,
`sup_a ||T_mu - T_nu|| / W_2^alpha` is finite exactly when alpha <= 1/3.
This shows that the family attains the exponent 1/3. It does not show that
no other family does better; that is the upper bound of the paper.

## 5. Box and sample checks (M09, S12, P05, G07)

M09 is homogeneous of degree one in (alpha, beta, gamma, M), so M = 1 is
no loss. If alpha and gamma were independent in [1/2, 2], the worst case
alpha = 2 against gamma = 1/2 would give 4 <= 4. In the source
gamma = sqrt(alpha beta) (moments.tex:146), so these extremes cannot occur
together: `(alpha^2/gamma)^2 = alpha^3/beta` is increasing in alpha and
decreasing in beta, so `alpha^2/gamma <= 2^3/(1/2)` under the square root,
that is `alpha^2/gamma <= 4`. The printed factor 8 holds with slack 2. An
earlier draft of the ledger called the bound tight; that was wrong (AI
review finding 6). S12
and P05 use d >= 2 and the monotonicity of the bounds in d (the constants
grow like d^2 and d). In G07 the cubed ratio is
`(1+a^2)^3 / (79380 d^3)`, which is increasing in a and decreasing in d,
so the check at a = 1/2, d = 2 covers the whole range.

## 6. Domain arguments (P10, M07, E01)

P10. The source gives `E_r <= k sqrt(E_r)` with `k = sqrt(C0) R w >= 0`.
If `E_r = 0` the claim `sqrt(E_r) <= k` is immediate. If `E_r > 0`, the
checked factorization `E_r - k sqrt(E_r) = sqrt(E_r)(sqrt(E_r) - k)` and
`sqrt(E_r) > 0` give `sqrt(E_r) <= k`.

M07. If `R^2 B = 0`, then `B = 0` (R >= 1), and the inequality
`A/4 <= R^2 B/8 + (R/2) sqrt(AB)` forces `A <= 0`, so `A = 0`. Otherwise put
`z = sqrt(A)/(R sqrt(B)) >= 0`. The inequality becomes
`z^2/4 - z/2 - 1/8 <= 0`, a quadratic with positive leading coefficient, so
z is at most its larger root `1 + sqrt(6)/2`, and
`A <= (1 + sqrt(6)/2)^2 R^2 B = (5/2 + sqrt 6) R^2 B`.

E01. For fixed 0 < a < 1/2 and a fixed direction q, the cells at
`c -+ s q` have breakpoints `-a -+ s(q_L - q_C)` and `a -+ s(q_C - q_R)` in
x1. At s = 0 they satisfy `-1 < -a < a < 1` strictly, so the same order
holds for all sufficiently small |s|. On that range the masses are affine
and the moments quadratic in s, as `check.py` computes, and the difference
quotients have the stated limits.

## 7. Gradient section (G01, G06, G07, C01, C02)

G01. For an integrable g on [alpha, beta] and h <= beta - alpha, the change
of variables `t -> t + h` gives
`int_alpha^(beta-h) g(t+h) dt = int_(alpha+h)^beta g`, and subtracting
`int_alpha^(beta-h) g` leaves
`int_(beta-h)^beta g - int_alpha^(alpha+h) g`. The quartic check is an
instance of this identity.

G06. The per-coordinate bound of G05 has the same coefficients for every j.
Summing over j = 1..d gives `12d/h^2 ||f||^2` and, since
`sum_j A_j = P_K`, `28 L^2 P_K h/|K|` (gradient.tex:82). The checks at
d = 2..5 are instances.

G07. For `A, B > 0`, the function `A/h^2 + B h` tends to infinity as
h -> 0 and as h -> infinity, and its derivative `-2A/h^3 + B` has the
single zero `h = (2A/B)^(1/3)`. So that point is the global minimum on
h > 0, with value `3 (A B^2/4)^(1/3)`.

C01. The identity is checked for w > 0. For w = 0 the source argues
separately (gradient.tex:122-124): the potential difference vanishes and
letting h -> 0 in the slice bound gives the same conclusion. That step is
not computed.

C02. With `h = w^theta`, the two terms of the slice bound are of orders
`w^(2 - 2 theta)` and `w^theta` as w -> 0, so the bound has order
`w^min(2 - 2theta, theta)`. Since theta increases and 2 - 2 theta decreases
in theta, the minimum is largest exactly at the crossing theta = 2/3, where
it equals 2/3. The map exponent is half of that, 1/3. This shows only that
this interpolation method cannot give a better exponent. That no exponent
above 1/3 can hold at all is the sharpness proposition, whose closed forms
S01 to S11 check.

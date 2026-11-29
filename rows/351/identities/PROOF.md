# Written arguments for the family 351 ledger

This file holds the steps of the ledger (`identities.json`) that are argued
rather than computed. The computed steps are in `check.py` and
`independent/independent_check.py`. Line numbers refer to
`source/<file>.tex` at openai/math `fd4aeeb`. Throughout, p = 2 where the
paper fixes it (`02-construction.tex:7`), m = p + q, A^2 = (p-1)/(m-1),
B^2 = (q-1)/(m-1).

## 1. Curvature of the doubly warped product for all (p, q) (G01, G02, K01)

`check.py` computes the full coordinate Riemann tensor of
chi(x)^2 dx^2 + phi(x)^2 g_{S^p} + r(x)^2 g_{S^q} at eight explicit (p, q).
For general (p, q) we use the Cartan structure equations. Take the orthonormal
coframe e^0 = ds, e^i = phi theta^i (i in S^p), e^a = r theta^a (a in S^q),
where theta are orthonormal coframes of the unit spheres with connection
forms w^i_j, w^a_b and curvature forms theta^i ^ theta^j, theta^a ^ theta^b.
Then de^i = (phi_s/phi) e^0 ^ e^i - w^i_j ^ e^j, and the torsion-free
metric connection is

    omega^i_0 = (phi_s/phi) e^i,   omega^a_0 = (r_s/r) e^a,
    omega^i_j = w^i_j,             omega^a_b = w^a_b,   omega^i_a = 0.

The curvature forms Omega = d omega + omega ^ omega are

    Omega^i_0 = (phi_ss/phi) e^0 ^ e^i,
    Omega^a_0 = (r_ss/r) e^0 ^ e^a,
    Omega^i_j = ((1 - phi_s^2)/phi^2) e^i ^ e^j,
    Omega^a_b = ((1 - r_s^2)/r^2) e^a ^ e^b,
    Omega^i_a = -(phi_s r_s/(phi r)) e^i ^ e^a.

Each Omega is a multiple of the wedge of its own two indices, so the curvature
operator is diagonal on the wedge basis ("pure") with the sectional curvatures
h = -phi_ss/phi, h_q = -r_ss/r, j, l, mu of `03-geometry.tex:14-21`. The
computation uses one index of each kind at a time, so it holds for every p
and q (for p = 1 there are no j-planes and the j terms carry the factor
p - 1 = 0). Ricci is the sum of sectional curvatures over the other frame
directions, which gives eq. ricci-eigenvalues; the scalar curvature is
lambda_0 + p lambda_p + q lambda_q; and |Rm|^2 = 4 sum over unordered planes
of K^2, with p, q, p(p-1)/2, q(q-1)/2 and pq planes of the five kinds
(eq. curvature-norm). The coordinate computation agrees with these formulas
at all eight samples. The independent implementation does the Cartan
computation symbolically.

## 2. The exponent d and the dimension thresholds (C03, C04, K06, G10, R03, B01, B08)

Let p = 2, so m = q + 2, and S = (m-1)(m-9).

**d is real** iff S >= 0. For q >= 1 we have m >= 3, so this is m >= 9,
that is q >= 7.

**d > 2 for every q >= 7.** d > 2 iff m - 5 > sqrt(S). Here m - 5 > 0, so
this is (m-5)^2 > S, and (m-5)^2 - S = 16.

**d < 5/2 iff q >= 12.** d < 5/2 iff m - 6 < sqrt(S). Here m - 6 > 0, so
this is (m-6)^2 < S, and S - (m-6)^2 = 2m - 27. So d < 5/2 iff m >= 14 iff
q >= 12. Explicitly, q = 10 gives d = (11 - sqrt 33)/2 and q = 11 gives
d = (12 - sqrt 48)/2, both above 5/2 because 2m - 27 = -3, -1 < 0; q = 12
gives d = (13 - sqrt 65)/2 < 5/2.

**Monotonicity and limit.** d (m - 1 + sqrt S) = ((m-1)^2 - S)/2 = 4(m-1),
so d = 4/(1 + sqrt((m-9)/(m-1))). The ratio (m-9)/(m-1) = 1 - 8/(m-1)
increases strictly to 1, so d decreases strictly to 2. The same algebra gives
d^2 - (m-1) d + 2(m-1) = 0, and with m = q + 2 the formula d_q of
`06-barriers.tex:286`.

So the paper's "q >= 10" (`02-construction.tex:15`, `01-introduction.tex:69`)
is only a domain statement; the choice "q large enough that 2 < d < a" with
a = 5/2 (`06-barriers.tex:23-25`) needs q >= 12. This is consistent with the
paper, which never claims the argument works at q = 10 or 11.

**The dimension margin is the binding condition.** At a = 5/2,
m_frak = (a-2)(q-1) - C sqrt q - 2a^2 - 1 = (q - 28)/2 - C sqrt q. For
C >= 0 this is positive iff q - 2C sqrt q - 28 > 0 iff
sqrt q > C + sqrt(C^2 + 28). Even with C = 0 this needs q >= 29, so every q
admissible in `06-barriers.tex:26-27` already has d < 5/2. The paper does not
give C, so no explicit admissible q follows.

**Other "large q" steps.**

- B(1+B) > 1 (`04-cap.tex:194`): B(1+B) > 1 iff B > 1 - B^2 = 2/(q+1) iff
  B^2 (q+1)^2 > 4 iff (q-1)(q+1) > 4 iff q^2 > 5 iff q >= 3.
- e^(2/q) <= 1 + 4/q (`03-geometry.tex:168`): for x in [0,1], convexity
  gives e^x <= 1 + (e-1)x <= 1 + 2x since e < 3 (the rational series bound
  sum_{n<=9} 1/n! + 1/(9! 9) < 3). With x = 2/q this holds for every q >= 2.
  At q = 1 it fails: e^2 > (sum_{n<=9} 1/n!)^2 > 5.
- z <= 2 < q - 1 (`06-barriers.tex:100,178`): with |z - 1| <= 4/q,
  z <= 2 once q >= 4, and 2 < q - 1 iff q >= 4.
- The cylinder inclusion (`05-reaction.tex:104-109`): with t_c - t =
  -h_c^2 rho, (R_c/r_c)^2 = 1 - 2(q-1) rho/q, which lies in
  [1, 9 - 8/q] for rho in [-4, 0], so 1 <= R_c/r_c < 3. Then
  r/r_c = R_c/r_c + y/sqrt q. On the closed cylinder the lower bound
  r >= r_c/2 holds iff 1 - 2/sqrt q >= 1/2 iff q >= 16, so the paper's
  q >= 16 is sharp for this bound (q = 15 fails at y = -2, rho = 0). For
  q >= 16, r/r_c < 3 + 1/2. With r_c <= sqrt(delta_c)/8,
  r^2 <= (49/4)(delta_c/64) = (49/256) delta_c < delta_c <= delta(t), and the
  earliest time is t_c - 4 h_c^2 = t_c - 4 r_c^2/q >= t_c - delta_c/(16 q).

## 3. The exponent choice (B01, B05, B06, B10)

With L = k - 1 and sigma = k/d, L/sigma = d - d/k, so e = a - d + d/k. For
a = 5/2, 2 < d < 5/2 and even k >= 4:

- e = (a - d) + d/k > 0;
- 1 - e = (1 - 1/k)(d - 2) + (1/2 - 2/k) > 0, both terms nonnegative and the
  first positive;
- nu - 1 = (k - 4) + (5/2 - d)/2 + 7/4 > 0;
- sigma - 1/2 = (2k - d)/(2d) > 0.

At k = 2, e = 5/2 - d/2 > 5/4 > 1, so k = 4 is the least even k that works
for every q >= 12. The construction also needs k "sufficiently large", which
this ledger does not quantify. The remark "compatible because d > 2"
(`06-barriers.tex:35`) is correct: e < 1 for large k needs d > a - 1 = 3/2.

The lateral exponent is nu - 1 - (L - a/2) = (k - d/2) - 1 - (k - 1) + a/2 =
(a - d)/2, positive because d < a. For `06-barriers.tex:143-152`: a - e =
L/sigma > 0, so delta^L = theta^(a-e). If r >= theta, D_0 >= r^2 and
a > 0 give H <= theta^(a-e) r^(-a) = (theta/r)^(a-e) r^(-e) <= r^(-e). If
0 < r <= theta, D_0 >= b_0 theta^2 gives
H <= b_0^(-a/2) theta^(-e) <= b_0^(-a/2) r^(-e) because e > 0.

## 4. The reaction-matrix eigenvalue bound (R12)

Write X = z, Y = r u_r, U = r^2 u_rr, W = r z_r, E = r^2 e^(-2u). The
identities checked in R12 are, with p = 2,

    r^2 M_12 = -sqrt 2 [X (U + Y^2) + W Y / 2],
    r^2 M_13 = -sqrt q W / 2,
    r^2 M_23 = -sqrt(2q) X Y,
    r^2 M_22 = E - X Y^2,
    r^2 M_33 = (q - 1)(1 - X).

Lemma `lem:uniform` (with C_0 = 4) and Lemma `lem:largeq-derivatives` give
|X - 1| <= 4/q, |Y| <= 2, E <= (q-1)(1 + 4/q), |W| <= C_1 q^(-1/2) and
|U| <= C_1 q^(1/2), with C_1 independent of q and k. For q >= 4, X <= 2.
Then r^2 M_22 <= E <= q - 1 + 4, r^2 M_33 <= (q-1) 4/q <= 4,
|r^2 M_12| <= sqrt 2 [2 (C_1 sqrt q + 4) + C_1] <= sqrt 2 (3 C_1 + 8) sqrt q,
|r^2 M_13| <= C_1/2 and |r^2 M_23| <= 4 sqrt 2 sqrt q. By Gershgorin, every
eigenvalue of r^2 M is at most the largest row bound:

- row 1: 0 + sqrt 2 (3C_1 + 8) sqrt q + C_1/2;
- row 2: q + 3 + sqrt 2 (3C_1 + 8) sqrt q + 4 sqrt 2 sqrt q;
- row 3: 4 + C_1/2 + 4 sqrt 2 sqrt q.

So, for q >= 4, the largest eigenvalue is at most q - 1 + C sqrt q with
C = 2 + C_1/2 + sqrt 2 (3 C_1 + 12), independent of q and k. This is the
claim of `05-reaction.tex:255`; the paper's constant is not explicit, and
this ledger only confirms that such a constant exists from the stated
inputs.

## 5. Sign arguments recorded as certificates (K03, B02, B04, B08, B09)

Each inequality in these items is checked in `check.py` as an exact identity
"difference = sum of products of factors", where each factor is
nonnegative by a hypothesis that the paper states at that line:

- K03: N(rho, z) = p(p-1)/rho^2 + q(q-1) - m(m-1) z is decreasing in rho > 0
  and in z, and N(A/B + eps_1, B^2) = p(p-1)(1/(A/B + eps_1)^2 - B^2/A^2)
  = -kappa with kappa = p(p-1) eps_1 (2A/B + eps_1)/((A/B)^2 (A/B + eps_1)^2)
  > 0 for p >= 2.
- B02: the gap between the two lines of eq. inner-barrier-computation is
  a sigma b_0 theta^2/(delta D_0) + a(a+2) z (D_0 - r^2)/D_0^2, with
  a, sigma, b_0 > 0, z >= 0 and D_0 >= r^2.
- B04: the remaining gap uses 1/D_0 - L/delta >= 0, 2 - z >= 0 and the
  bound c D_0 <= 2(q-1) + C sqrt q + b_0 C_*. The numerator equals
  m_frak - b_0 C_*, positive by eq. b0-choice.
- B08: the gap is (C_2 l_0 (q-1) - 2K_R^2) r^(-2e) + C_2 l_0^2 z r^(-2e)
  + eps (q - 1 - z) r^(-3).
- B09: with w = delta/r^2 <= 1/Gamma^2 <= min(1/(2 b_1), 1/(4(q-1))), the
  gaps are 2(q-1)(1/(4(q-1)) - w) + 4 z w, b_1 (1/(2 b_1) - w), b_1 w and
  (b_1 - 2D_1 - 1)/2 + 1/2 + D_1 b_1 w.

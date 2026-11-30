# Independent checker task: family 278, the numeric margins of the Coulomb paper

You are writing an independent verification program. Work only in this
directory (`independent/`). Read only the TeX in `tex/` (the paper "A
Coulomb ground-state density without Kohn-Sham ensemble representation",
openai/math commit fd4aeeb, `build/main.tex` and `build/sections/*.tex`) and
this file. Do not look for, or read, any other checker or any file outside
this directory.

Write `independent_check.py` and `NOTES.md`. Run it with

    uv run --no-project --python 3.13 --with python-flint==0.9.0 --with sympy==1.14.0 python independent_check.py

## Rules

- Exact arithmetic only. Rationals are `fractions.Fraction` or
  `sympy.Rational`. Anything involving pi, square roots, exp, log or arctan
  is decided either exactly (squaring both sides of an inequality between
  nonnegative quantities, exact symbolic cancellation to 0) or by rigorous
  interval arithmetic with `flint.arb` (a comparison counts only if it is
  certain). No floating-point verdicts anywhere.
- Symbolic identities must reduce to exactly 0.
- No `assert` in verification logic (the program must behave identically
  under `python -O`). Use explicit `if not ...: fail(...)`.
- Exit status 0 if every item gets the verdict `holds`; otherwise print
  `RESULT: fails` and exit 1 (never a traceback).
- Support `--negative-control NAME` for the controls at the end.
- Keep the runtime under about 2 minutes.

## Method requirement (independence)

The other implementation uses sympy `Function` objects in Cartesian
coordinates for the pointwise identities and python-flint for intervals. Use
different methods where you can:

- Pointwise differential identities (A02-A05, A08, E03, O01, O03): verify
  them on explicit generic *polynomial or exponential-polynomial test
  functions with symbolic coefficients* (for example a full quadratic or
  cubic polynomial in x, y, z with symbolic coefficients for log n and for
  theta), or work in cylindrical or spherical coordinates, instead of
  abstract `Function` objects. Say which in NOTES.md. A random-rational
  evaluation is NOT enough by itself; the identity must cancel exactly.
- The series in A09: bound the infinite tail with your own exact argument.
- The finite models E01 and E02: build the antisymmetric 3-particle space
  your own way (for example by explicit antisymmetrized tensors, not
  determinants of minors), with exact rationals.

## Conventions

Line numbers are `file:line` in `tex/sections/` (01 = 01-coulomb-setup.tex,
and so on). Fixed numbers (06:12): D = 10^200, eta0 = 10^-60, L = 10,
mu = 1/10. Write x = 1/D. Section 1 bounds are needed for every D >= 100;
prove those inequalities for all D >= 100 (for example as polynomial
inequalities in x on 0 < x <= 1/100 with an exact monotonicity or
sign argument), not only at one D.

## Items (45). Check each one exactly; print `ID holds` or `ID fails`.

Section 1 (two-centre spectrum):

- S01 (01:131-152). With H_l = -(1/2) d^2/drho^2 + l(l+1)/(2 rho^2) - 1/rho,
  A_l = d/drho - (l+1)/rho + 1/(l+1) and its formal adjoint
  A_l^* = -d/drho - (l+1)/rho + 1/(l+1): (1/2) A_l^* A_l = H_l + 1/(2(l+1)^2)
  and (1/2) A_l A_l^* = H_{l+1} + 1/(2(l+1)^2) for symbolic l. Also
  A_0(rho e^-rho) = 0, H_0(rho e^-rho) = -(1/2) rho e^-rho,
  H_1(rho^2 e^(-rho/2)) = -(1/8) rho^2 e^(-rho/2), -1/(2(l+1)^2) >= -1/8 for
  l >= 1, and 2(-1/8 + 1/2) = 3/4 (the A_0 A_0^* bound), and
  (1/2)(3/4) - 1/2 = -1/8 (the bound on phi-perp).
- S02 (01:154-170, 01:205-212). The ramp tau rises from 0 to pi/2 between
  D/4 and D/2, so its slope is 2 pi/D. For cos/sin partitions,
  (1/2) tau'^2 = 2 pi^2/D^2, and 2 pi^2 < 20. The Rayleigh increment
  (1/2)(2 pi/D)^2/(1/2) = 4 pi^2/D^2 (squared norm > 1/2), and 4 pi^2 < 40.
- S03 (01:174-185, 01:192-196). On an inner ball of radius D/2 the other
  nucleus is at distance >= 3D/2, so its attraction is <= 2/(3D) < 1/D.
  Outside both D/4 balls the total attraction is <= 8/D. For D >= 100:
  -8/D >= -1/2 - 1/D (true iff D >= 14) and -8/D >= -1/8 - 1/D (true iff
  D >= 56).
- S04 (01:199-204). The hydrogenic mass outside radius R is
  int_R^inf 4 rho^2 e^(-2 rho) drho = e^(-2R)(1 + 2R + 2R^2); at R = D/4
  this is e^(-D/2)(1 + D/2 + D^2/8). It is decreasing in D, and < 1/2 at
  D = 100 (hence for all D >= 100).
- S05 (01:247-250). From eps_b >= -1/2 - x - 20x^2 and eps_e <= -1/2 + 40x^2:
  d_* <= x + 60x^2 < 100x for D >= 100.
- S06 (01:117, 01:252-253). gamma^2, k0^2 lie in
  [1 - 80x^2, 1 + 2x + 40x^2]; with |s - 1| <= |s^2 - 1| for s > 0 this gives
  |gamma - 1| + |k0 - 1| <= 4x + 80x^2 < 200x for D >= 100.
- S07 (01:120-122, 01:254-258). (-1/8 - x - 20x^2) - (-1/2 + 40x^2) =
  3/8 - x - 60x^2, and 3/8 - x - 60x^2 > 1/5 for D >= 100.
- S08 (02:176-188, 02:1032-1041). k0^2 >= 1 - 80x^2, gamma^2 <= 1 + 2x + 40x^2,
  and (10/9)k0^2 - gamma^2 >= 1/9 - 2x - 1160x^2/9 > 0 for D >= 100 (the
  factor 10/9 = 1 + (1/3)^2 comes from the cutoff |y| >= r/3).
  Also 0.98 (10/9) = 49/45, so sqrt(0.98) sqrt(10/9) = sqrt(49/45); and at
  D = 10^200, k0 > sqrt(0.98) and gamma < sqrt(49/45) (use S06).

Section 2 (channels):

- C01 (02:240, 02:256-259). On |y| <= 3r/4, |x - y_i| >= r - |y| >= r/4. On
  |y| >= r/3, rho^2 = r^2 + |y|^2 >= (10/9) r^2.
- C02 (02:354-375). Expanding 1/|r omega - y_1| + 1/|r omega - y_2| in 1/r
  gives 2/r + omega.(y_1 + y_2)/r^2 + O(r^-3). Expanding
  u = -1/|x - D e_z| - 1/|x + D e_z| gives -2/r + 0/r^2 - D^2(3 omega_z^2 - 1)/r^3
  + O(r^-4) (|omega| = 1). So U_2 = 0 and U_3 = -D^2(3 omega_z^2 - 1).
- C03 (02:430-445). With A = e^(-kr) r^beta, beta = (2 - 2 lambda)/k - 1, the
  radial operator -(1/2)(f'' + 2f'/r) + (k^2/2 - (2-2lambda)/r - C/r^2) f
  applied to f = A (1 - M/r), divided by A, has zero r^0 and r^-1
  coefficients and r^-2 coefficient kM - beta(beta+1)/2 - C.
- C04 (02:472-487). For f = A h(r, omega), with the spherical Laplacian kept
  as an abstract operator: [-(1/2) Delta f + (k^2/2 - (2-2lambda)/r) f]/A =
  -(1/2)h'' + (k - (beta+1)/r) h' + K_0 h/r^2, where
  K_j = -(1/2) Delta_S - (1/2)(beta - j)(beta - j + 1).
- C05 (02:492-520). (i) H' = 2 e^(2kr) r^(-2(beta+1)) int_r^inf e^(-2ks)
  s^(2(beta+1)) G(s) ds solves -(1/2)H'' + (k - (beta+1)/r)H' = G.
  (ii) K_1 - K_0 = beta. (iii) With h = a_0 + a_1/r + a_2/r^2,
  a_1 = (K_0 + c_2) a_0/k and a_2 = ((K_1 + c_2) a_1 + c_3 a_0)/(2k), the left
  side of eq. (projected-radial-equation) through c_3 h/r^3 has zero r^-2 and
  r^-3 coefficients.
- C06 (02:596-627). Apply the conjugated operator to the ansatz
  sum_{j=2}^4 T_j(omega) r^-j directly (do not assume the action formula):
  the r^-j term gives r^-j B_Q T - jk r^(-j-1) T + r^(-j-2) K_j T +
  sum_m r^(-j-m) C_m T. The source -Q W phi f/A, with W = sum_m W_m r^-m,
  W_1 = 2 (so Q W_1 phi = 0) and f/A = a_0 + a_1/r + a_2/r^2, has the printed
  coefficients S_2, S_3, S_4. The printed recursion
  B T_2 = S_2, B T_3 = S_3 + 2k T_2, B T_4 = S_4 + 3k T_3 - (K_2 + C_2)T_2
  makes orders 2, 3, 4 vanish. C_3 first enters at order 5.
- C07 (02:574-579, 02:629-639). On the unit sphere, for odd axisymmetric
  a_0(omega_z) and W_2 = omega.Y (Y a constant vector), at the equator
  omega_z = 0: a_0 = 0, Delta_S a_0 = 0 and Delta_S (a_0 W_2) = 2 a_0'(0) Y_z.
  Hence, with T_2 = -a_0 B^-1 Q W_2 phi, T_4|eq = (1/2) B^-1 Delta_S T_2|eq =
  -a_0'(0) B^-2 Q Y_z phi (treat B^-1 Q as a constant scalar factor b).
- C08 (02:744-786, 02:849). With c = 2^(-1/2), c(2x^2 + y^2) - 2|x| y >= 0 for
  y >= 0 (an exact square identity), so (1 - c)(2b^2 + s^2) <= |bG + S|^2 <=
  (1 + c)(2b^2 + s^2) whenever |Re<bG, S>| <= |b| s and |bG|^2 = 2b^2. Also the
  core ratios: |F| >= |M|/2 >= b/2 gives b/|F| <= 2 and
  |bG|/|F| = sqrt(2) b/|F| <= 2 sqrt(2).
- C09 (02:849-879). (d + 2k)|F|^2 = 2 Re<F, (d + k)F> and
  (d + 2k)^2 |F|^2 = 2|(d+k)F|^2 + 2 Re<F, (d+k)^2 F> (d = d/dr or d/dp;
  check for a vector of generic real functions). For m = e^(2kp) n:
  m_p/m = (d_p + 2k)n/n, m_pp/m = (d_p + 2k)^2 n/n. The constants:
  2 (2 sqrt 2) = 4 sqrt 2, 2(2 sqrt 2)^2 + 2(2 sqrt 2) = 16 + 4 sqrt 2 (for the
  delta^2 coefficient), and both 4 sqrt 2 and 16 + 4 sqrt 2 are < 100.
- C10 (02:906-915). (1 + 1/sqrt 2)/(1 - 1/sqrt 2) = 3 + 2 sqrt 2 < 6 <= 20.

Section 3 (angle and gap):

- A01 (03:138-145, 03:369-373). With delta = pi/2 - theta,
  -d sin(2 theta) = -d sin(2 delta), so L_n theta = -d sin(2 theta) gives
  L_n delta = d sin(2 delta) = q delta with q = d sin(2 delta)/delta; and
  g^2 = n cos^2 theta = n sin^2 delta. (The inequalities q in [0, 2d] and
  (4/pi^2) delta^2 <= sin^2 delta <= delta^2 on [0, pi/2] are classical; give
  a short written reason in NOTES.md, and certify sin(pi/2) = 1 and
  (2/pi)(pi/2) = 1 at the endpoint.)
- A02 (03:241-266, 03:177-187). With g = sqrt(n) cos theta, h = sqrt(n) sin theta
  and div(n grad theta) = -d n sin(2 theta):
  Delta g/(2g) = Delta sqrt(n)/(2 sqrt n) - |grad theta|^2/2 + d sin^2 theta =: V;
  Delta h/(2h) = V - d; |grad g|^2 + |grad h|^2 = |grad sqrt n|^2 + n|grad theta|^2.
- A03 (03:554-565, 04:124-137, 05:398-402). (i) For V = Delta g/(2g):
  (1/2)|grad(g phi)|^2 + V g^2 phi^2 - (1/2) g^2 |grad phi|^2 is a divergence
  (give it). (ii) div(g^2 grad(h/g)) = g Delta h - h Delta g, hence = -2 d g h
  under the orbital equations, so -(1/(2w)) div(w grad f) = d f with w = g^2,
  f = h/g. (iii) If div(w grad f) = -2 d w f then
  (1/2) w |grad xi|^2 - d w xi^2 - (1/2) w f^2 |grad(xi/f)|^2 is a divergence.
- A04 (03:458-465). With F_1 = delta xi and div(n grad delta) = n q delta:
  n delta^2 |grad xi|^2 = n|grad F_1|^2 + n q F_1^2 - div(n delta xi^2 grad delta),
  and on Omega_+ (outward normal -e_z) the boundary term is
  -int_{z=0} n(-delta_z/delta) F_1^2.
- A05 (03:466-484). If (n U_z)_z = mu^2 n U then
  n(U_z^2 + mu^2 U^2) = (n U_z U)_z, so with U(0) = 1, U(L) = 0 the energy is
  -n(0) U_z(0). The trial identity
  F'^2 + a^2 F^2 - ((cos(az) F)')^2 = (sin(az) F' + a cos(az) F)^2, and with
  a = pi/(2L), cos(aL) = 0 (so the trial function vanishes at z = L).
- A06 (03:488-505). With s = z/p in [1/4, 1/2]: r^2 |grad(z/p)|^2 =
  (1 + s^2)^2 <= (5/4)^2, (r/p)^2 = 1 + s^2 <= 5/4, (p/r)^2 >= 4/5.
  div of the horizontal radial unit vector is 1/p and of x/r is 2/r. With
  |zeta'| <= 8 and |e_r - e_p| <= 2 the bound
  |div Y| <= (sqrt5/2 + 2 + 8 (5/4) 2)/r < 100/r holds.
- A07 (03:518-531). (2/pi^2)(1/4 - mu^2 - pi^2/(4L^2)) with mu = 1/10, L = 10
  equals (2/pi^2)(1/4 - 1/100 - pi^2/400), and it is > 0.0436 > 0.03.
  (2/pi^2 = (1/2)(4/pi^2) from the Jordan comparison.)
- A08 (03:381-385, 06:206-213). For axisymmetric U(p, z) and n(p, z):
  n^-1 div(n grad U) = n^-1 d_z(n d_z U) + U_pp + (1/p + d_p log n) U_p.
- A09 (03:319-340). The l-th term bound (mu^2 C)^l (L - z)^(2l)/(2l)! is
  <= 10^(2l)/(2l)! when C <= 100, mu = 1/10, 0 <= z <= L = 10 (mu^2 C <= 1),
  and sum_{l>=0} 20 (1 + l)^2 10^(2l)/(2l)! < 10^8 (bound the tail exactly).
- A10 (03:329-344). With x = m_p/m and y = m_pp/m at the two points t and s
  and K = m(p,t)/m(p,s): K_p/K = x_t - x_s and
  K_pp/K = (y_t - x_t^2) - (y_s - x_s^2) + (x_t - x_s)^2; (1/m)_p m = -x,
  (1/m)_pp m = 2x^2 - y. Under |x| + |y| <= eta <= 1: |x| <= eta,
  |y - x^2| <= eta, |2x^2 - y| <= 3 eta, so |K_p| <= 2 eta K, |K_pp| <= 6 eta K,
  and for a product of l kernels the first two derivatives are
  <= (2l + 4l^2) eta <= 20(1 + l)^2 eta times the product.
- A11 (03:306, 03:341-348). An explicit constant C_2 < 10^30. Derive one from
  the series bound Sigma of A09, |J_p|, |J_pp| <= Sigma eta J (J >= 1), the
  1/m bounds of A10, the integral formula for U~ and the quotient
  U = U~(z)/U~(0). Write the derivation in NOTES.md and check the resulting
  number is < 10^30.
- A12 (03:505-511, 03:711-715). -2k(2/sqrt5) + eta0 + 100/r < -1 for
  k >= 0.99, eta0 = 10^-60 and r >= S = 100 M >= 10^6.
- A13 (03:693-707, 06:373-378). In the strip at p >= M >= 10^4 with
  0.99 < k < 1.01: |1/p + d_p log n| <= 10^-4 + 2(1.01) + eta0 < 3. Then
  |U_pp| + 3|U_p| <= 3 C_2 eta0 U <= 4 * 10^30 eta0 U = 4 * 10^-30 U (C_2 < 10^30),
  and mu^2 - 2d > 0.008 > 4 * 10^-30 for d < 0.001. Inner boundary:
  2/pi < 1, so |d_z((2/pi)(delta - delta_*) - (U - U_0))| <
  |d_z(theta - theta_*)| + |d_z(U - U_0)| < alpha/2, and alpha z - (alpha/2) z > 0.
- A14 (03:581-641, 03:720-758). The linear-angle partition between S and 2S
  has (1/2)(chi'^2 + rho'^2) = pi^2/(8 S^2) <= 10/S^2. Delta_ev > 0.2 gives
  Delta_ev/4 > 0.05 (the weight comparison 1/2 <= g^2/(2b^2) <= 2 used
  twice). 0.03 - 10/S^2 > 0.001 for S >= 10^6. The identity
  int w |xi - c|^2 = Var_w(xi) + (int w)(c - mean)^2. And
  Delta_ev s + 0.03 (1 - s) >= 0.03 > d_* on s in [0, 1] when d_* < 0.03 < 0.2.

Section 4 (ensemble):

- E01 (04:24-35, 04:168-177). In an exact finite model (spatial dimension 3,
  spin orbitals 6, wedge^3 of dimension 20): for a rational unit spin orbital
  f, the number operator sum_i (|f><f|)_i is an orthogonal projection of
  trace 10; for a rational ensemble Gamma (positive, trace one) the 1-RDM
  gamma defined by Tr(gamma A) = Tr(Gamma sum_i A_i) has trace 3 and
  0 <= gamma <= 1, and Tr(gamma P~) <= 2 for the rank-two P~ = P_g (x) id_C2;
  equality for the determinant (g^ up) ^ (g^ down) ^ (h up).
- E02 (04:269-291). In the same model with a real symmetric one-body form q
  and orthonormal g^, h: q_H(Phi, Xi_f) = q(g^, f) + <g^, f>(q(g^, g^) + q(h, h))
  for Phi = (g^ up)^(g^ down)^(h up), Xi_f = (g^ up)^(f down)^(h up).
- E03 (04:94-111, 07:29-32). sqrt(n) Delta sqrt(n) = Delta n/2 - |grad sqrt n|^2;
  hence n |Delta sqrt n/(2 sqrt n)| <= |Delta n|/4 + |grad sqrt n|^2/2 and
  int n d sin^2 theta = d. Lagrange identity for three orbitals:
  (sum nu psi^2)(sum nu psi'^2) - (sum nu psi psi')^2 = sum_{i<j} nu_i nu_j
  (psi_i psi_j' - psi_j psi_i')^2, giving |grad sqrt(n_Gamma)|^2 <=
  sum nu |grad psi|^2 = 2T density.

Section 5 (obstruction):

- O01 (05:162-169, 05:239-241). For a horizontal unit omega,
  Delta(z e^(-k omega.x)) = k^2 z e^(-k omega.x), so -(1/2)k^2 h + W h = d h
  forces W = d + k^2/2. For N = e^(-2k omega.x):
  N^-1 div(N grad w) = Delta w - 2k omega.grad w.
- O02 (05:243-257). rho = sqrt(1 + |x|^2) in R^3: |grad rho|^2 =
  |x|^2/(1 + |x|^2) <= 1 and Delta rho = (3 + 2|x|^2)/rho^3 <= 3 (exact
  polynomial certificate), so the maximum-point bound is eps(3 + 2k).
- O03 (05:336-352). For a quadratic partition (e.g. chi_1 = cos tau,
  chi_2 = sin tau): sum chi grad chi = 0, so
  sum |grad(chi u)|^2 = |grad u|^2 + (sum |grad chi|^2) u^2 (no cross term),
  and with eta <= eps/(1+K) the coefficients are >= 1/2 - eps and
  >= c_inf - eps.
- O04 (05:378-445). a^2/2 < c_inf = d + k^2/2 iff a^2 < k^2 + 2d; the interval
  k < a < sqrt(k^2 + 2d) is nonempty for d > 0. The plane integrand:
  e^(2ap) c^2 A(p)^2 p^-8 (2 pi p) = 2 pi c^2 e^(2(a-k)p) p^(2 beta - 7), which
  tends to infinity when a > k.

Section 6 (parameters):

- P01 (06:10-14, 06:141-150, 06:367-372, 03:655-688). At D = 10^200:
  k0 > 1 - 200x > 0.99, k0^2/2 > 0.49, gamma < 1 + 200x < 1.01, k0 < gamma
  (d_* > 0), d_* < 100x < 0.001 and < 0.03. The numbers in lem:quantitative-gap
  agree with 06:12 (eta0 = 10^-60, L = 10, mu = 1/10), eta0 <= 1,
  M > 10D >= 10^4, S = 100 M, and the vertical ratio < 100 (from H < 1)
  matches C = 100.
- P02 (06:155-178). delta0 = gamma - k0 < 200x, 100(delta0 + delta0^2) <
  10^-195 < eta0 (use the bound 200x), and for 0 <= rho < eta0 - 10^-195,
  max{(10^-195 + rho)/eta0, 20/100} < 1 (20/100 = 1/5).
- P03 (06:192-205, 03:405-411). For q > 0: q/(1+q^2) <= arctan q (derivative
  argument), |1 - q^2| <= 1 + q^2, hence both printed ratios have absolute
  value <= 1. With delta_* = arctan Q, l = log Q:
  (delta_*)_p = Q l_p/(1+Q^2), (delta_*)_pp = Q l_pp/(1+Q^2) +
  Q(1 - Q^2) l_p^2/(1+Q^2)^2.
- P04 (06:206-217). 2 d_* + 3 delta0 + delta0^2 < mu^2 at D = 10^200
  (d_* < 100x, delta0 < 200x).
- P05 (06:343-353). a = 0.98: a^2/2 = 0.4802 < 0.49; a sqrt(10/9) > 1.02 =
  sigma; sigma > 1.01 > gamma.
- P06 (06:268-330). The rule Z = 2 + ceil(C_B), C_B = sup_{t in B} 1/t
  (0 if B is empty): Z is an integer >= 2, Z > C_B, and t_* = 1/Z is not in
  B. Check this exhaustively on every subset B of a small finite set of
  rationals in (0, 1] (for example {1/q : 1 <= q <= 8} plus a few
  non-reciprocals), and give the general one-line reason in NOTES.md.

## Canonical summary (must be printed byte for byte in this form)

```
family278 canonical summary v1
source_commit fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb
S01 holds
... (one line per item, in the order S01-S08, C01-C10, A01-A14, E01-E03, O01-O04, P01-P06)
value ext_gap_floor_1e8 <floor(10^8 (2/pi^2)(1/4 - mu^2 - pi^2/(4 L^2)))>
value strip_series_floor <floor(sum_{l>=0} 20 (1+l)^2 (mu^2 C)^l L^(2l)/(2l)!) with C = 100>
value third_gap_D100 <3/8 - 1/100 - 60/100^2 as a reduced fraction p/q>
value exp_margin_D100 <(1 + c^2) - 1 - 2/100 - (80 (1 + c^2) + 40)/100^2 as p/q, c = 1/3>
value a_sq_half <a^2/2 as p/q, a = 49/50>
value weighted_div_floor_1e6 <floor(10^6 (-2 (99/100)(2/sqrt 5)))>
value spin_ratio_floor_1e6 <floor(10^6 (3 + 2 sqrt 2))>
end
```

Then print `summary_sha256 = <sha256 of the summary text above, each line
ending in a newline>`, then `# negative control: <name or None>`, any
`# ...` diagnostic lines, and finally `RESULT: holds` or `RESULT: fails`.
A verdict is `holds` or `fails`. Under a control, values are computed with
the mutated parameter. The verdict of an item is `fails` if any statement
in it fails. Note `exp_margin_D100` equals 1/9 - 2/100 - 1160/(9 * 100^2)
when c = 1/3.

## Negative controls (each must make the listed items fail and exit 1)

- `mu-fifth`: mu = 1/5 everywhere. A07 must fail (the printed 0.0436 is
  not reached).
- `strip-L5`: L = 5 in the exterior-gap constant (A07) and in the strip
  series (A09, A11). A07 must fail (the gap is then below 0.03).
- `a-099`: a = 99/100 in P05. P05 must fail (a^2/2 > 0.49).
- `eta0-1e-200`: eta0 = 10^-200 everywhere. P02 must fail.
- `cutoff-tenth`: the cutoff |y| >= r/3 becomes |y| >= r/10, so the factor
  10/9 becomes 101/100 everywhere (C01, S08, P05, exp_margin_D100). C01, S08
  and P05 must fail (each compares with the printed 10/9 or needs the margin).
- `C-1000`: the vertical-ratio bound C = 1000 in A09 and A11 (and the value
  strip_series_floor). A09 must fail.

Report which items fail under each control in NOTES.md.

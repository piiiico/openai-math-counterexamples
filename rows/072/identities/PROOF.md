# Family 072: written arguments behind the finite checks

`check.py` checks some items for a finite range of a parameter, for a
generic jet, or in a formal calculus. This note gives the short arguments that
extend the dyadic items, the jet items, the Function-calculus items and the
certificate items to every case the paper uses. It does not extend L01 (two
matrix models), L03 or E05 (finite families of test functions), whose limits
are stated in the README. The arguments are written proofs, not
kernel-checked ones.

## 1. Dyadic products for every n (D01, L02)

Write a = -1/2 + i/2 and b = 1/2 + i/2. For z = x + iy and c = c_1 + i/2,
z.c = (x + y c_1) + i y/2. Suppose the products of length n are exactly
u_j + i v with v = 2^-n and u_j = -1 + (2j+1)v, j = 0, ..., 2^n - 1. A product
of length n + 1 is p.c with p of length n, so it is
(u_j +- v/2) + i v/2. With v' = v/2 these numbers are
-1 + (4j + 2 +- 1)v' = -1 + (2j'+1)v' for j' = 2j or 2j + 1. Each j' in
0, ..., 2^(n+1) - 1 arises once. So the claim holds for n + 1, and by induction
for every n >= 1. The same recursion gives u_j as a sum of +-2^-l, which is the
abscissa statement at 01:101-102. `check.py` replays n = 1..10 exactly.

For L02, (u + iv).(2 + i) = u + 2v + iv, and u_j + 2v = u_{j+1}. So right
translation maps the grid onto itself shifted by one index. The only new point
is u_{2^n - 1} + 2v = 1 + v, and the only lost point is u_0 = -1 + v. This
holds for every n. `check.py` replays n = 1..10.

## 2. Generic jets (C01, H01, H02, K04)

The value at z0 of a derivative of order at most two of
l = k log y - log|F - xi| depends only on F(z0), F'(z0) and F''(z0). The same
holds for |Q| = exp(Re g) and g(z0), g'(z0), g''(z0). A cubic jet with
independent symbolic real and imaginary parts of each coefficient realizes
every value of these three numbers, and z0 = X0 + i Y0 is symbolic. So an
identity that holds for the generic jet holds at every point for every
holomorphic F with F' != 0 (and F(z0) != xi). The cubic term is included as a
check that it does not enter.

## 3. Formal holomorphic calculus (G02, K01, K03, E01, J01, C03, A01, P05)

`check.py` represents F, F', F'', ... by undefined functions F0, F1, F2, ...
with d/dw F_j(g(w)) = F_{j+1}(g(w)) g'(w), and real partial derivatives use
d/dx F_j(x + iy) = F_{j+1}, d/dy F_j(x + iy) = i F_{j+1}. These are the rules
for a holomorphic F, so an identity that cancels in this calculus holds for
every holomorphic F (where the denominators F' and y do not vanish).

## 4. Inequalities of prop:disk (P02, P04)

Put t = -cos(theta). The arc 3pi/4 <= theta <= 5pi/4 gives t in
[1/sqrt 2, 1], which lies in [0, 1]. Each certificate writes the target
polynomial as a sum of nonnegative rational multiples of products of factors
that are nonnegative on r in [1/2, 1], t in [0, 1]. The factors are r, t,
1 - r, 1 - t, r - 1/2, and polynomials with nonnegative coefficients. So
each target is nonnegative on the whole box, which contains the arc. Then:

- |x| <= 1 because d^2 - 4 r^2 sin^2(theta) >= 0 and d > 0;
- y >= (1 - r)/2 >= v/2 because v <= 1 - r;
- y <= 2(1 - r) < 4v because 1 - r < 2v;
- dx/dtheta - 1/16 = (16 num - d^2)/(16 d^2) >= 0, where num is the numerator
  at 01:132.

The certificate for P04 contains the constant 64 r_min^2 - 16. It is 0 at
r_min = 1/2 and negative for r_min < 1/2, so the `r-from-zero` control
rejects it. That rejection is genuine: at r = 0, dx/dtheta = 0 < 1/16.

## 5. Explicit strip constant (M03, not a paper claim)

For F = 2i f o m and rho = |m(z)| < 1, eq:koebe gives
|f'(m(z))| >= (1 - rho)/(1 + rho)^3. M02 gives
1 - rho = 4y/(|z+i|^2 (1 + rho)). Together they give
|Q_F(z)| = |z+i|^2/(4|f'(m(z))|) <= |z+i|^4 (1 + rho)^4/(16 y) < |z+i|^4/y.
On |x| <= 2, 0 < y <= 1 we have |z+i|^2 <= 8, so |Q_F(z)| < 64/y. The paper
states only that some C exists. The value 64 is ours, and it is not optimized.

## 6. The barrier circle for every k (B01)

The J02 polynomial is k(k-1) + (2k-1)a + a^2 + b^2. It equals
|q + (2k-1)/2|^2 - 1/4 for every k, because ((2k-1)/2)^2 - k(k-1) = 1/4. At
k = 3/4 the centre is -1/4. Hence J_F = 0 means |q + 1/4|^2 = 1/4, and
|q| >= 1/2 - 1/4 = 1/4. The radius 1/2 does not depend on k. The equality case
fixes only the centre.

# Family 359: why the finite checks cover the stated generality

This file holds the short written arguments that turn the exact computations
in `check.py` into statements about all parameters. Each section names the
ledger items it supports. It is a written argument, checked by AI review
only, not a kernel proof.

## 1. Truncation of the potential is exact (C03-C09, C19)

Every quantity in eq. (curv:coordinate-formula) at the centered point is a
derivative of order at most four of the potential at the origin of the
coordinates (z1, z2, V). A derivative of order at most four at the origin
depends only on the Taylor coefficients of total degree at most four. So
the following replacements change no checked quantity:

- psi = -log(1 - |z|^2) by r + r^2/2, r = |z|^2 (the higher terms have
  degree at least 6);
- F(s0 + delta) by sum_{k<=4} F_k delta^k / k!, where delta = V + Vbar +
  phit has no constant term (each further term has degree at least 5);
- phit by its jets of order at most four. The jets of order two are fixed by
  the gauge (08:34): no first derivatives, no pure second derivatives, mixed
  Hessian h. The orders three and four are free symbols (h_{i jbar,k},
  h_{i jbar,lbar}, h_{i jbar,k lbar} and pure cubic terms). The (3,1) and
  (1,3) quartic jets are left out. They change no derivative of type (2,1),
  (1,2) or (2,2) at the origin, and no other type enters the formula.

For the zero section (C19), -log(1 - T) = T + T^2/2 + O(T^3) with
T = e^{phit} |W|^2, and only e^{phit} through degree two in z matters,
because T is multiplied by |W|^2.

## 2. Generic symbols cover the Hermitian case (C03-C10, C16-C18, P16)

The jet symbols and the entries of h are independent and carry no reality
constraint. Each checked identity is an identity of rational functions in
these symbols, so it stays true after any specialization at which the
denominators do not vanish. The only denominators are powers of det G and
of lam + x d, and these are positive in the paper's setting (h >= cI,
lam > 0, x >= 0). The Hermitian, real-potential case is one such
specialization.

## 3. Generic complex vectors cover all real planes (C12-C18, P01, P04, P05, P08)

These identities are polynomial identities in the real and imaginary parts
of u1, u2 and in the real parameters of the Hermitian forms and tensors. So
they hold for every pair, including degenerate projections (08:252-253).
The tensor in C12 is the general element of the space of tensors with the
Kahler and Hermitian symmetries on C^3. It is a Hermitian 6 x 6 matrix
indexed by symmetric index pairs, so the identity holds for every such
tensor.

## 4. Inequality certificates (C10, C11, P12-P15)

Each inequality is reduced to "expr >= 0 (or > 0) on a region". After an
explicit substitution, every variable is positive on the region. For
example, lam = d + e with e > 0 encodes lam > d, c = 1 + f encodes c > 1,
c = 1/(1 + f) encodes c < 1, x = (1 + f)^2 encodes x > 1, and
sqrt(q) = x + e encodes sqrt(q) > x. Then expr is a quotient of two
polynomials with nonnegative rational coefficients. Such a quotient is
nonnegative wherever all variables are positive. The boundary cases
(equality, x = 0) follow by continuity. The substitutions are bijections
onto the open regions, so no case is lost.

- P13 gives the explicit constant c1 = min(c, 1). The lower bound
  sqrt(q) d/(lam + x d) >= x c/(lam + x c) uses sqrt(q) >= x (since
  q - x^2 = x >= 0) and monotonicity in d. Then c/(lam + x c) >= 1/(lam + x)
  when c >= 1, and c/(lam + x c) >= c/(lam + x) when c <= 1.
- P12 gives the explicit constant C1 = 1/4. The certificate is
  (2 + 1/(4x^2))^2 - (4 + 1/q) = (16x^2 + x + 1)/(16 x^4 (1 + x)).
- P14 covers the regime lam <= x^{3/2} for 0 < lam. It uses that
  x/(lam + x) decreases in lam (an exact identity in the difference), the
  value 1/(sqrt x + 1) at lam = x^{3/2}, and 1/(y+1) - 1/(2y) = (y-1)/(2y(y+1)).

## 5. The equality configuration (P08)

The constraint |y|^2 = h(u_H, u_H) is imposed by reducing modulo
y2^2 - (h(u,u) - y1^2), where y = y1 + i y2. Under it, a_h = h(u,u)^2,
which is > 0 for u_H != 0 because h > 0. The identity
b_E b_V = -2 h(u,u)^2 then gives b_E b_V < 0. With the same orientation
(y, +sigma i y), P_h(2h) reduces to a positive rational multiple of
h(u,u)^2, so it is > 0. This shows that the opposite orientation is needed
for equality, as the TeX says at 09:143.

## 6. Observation: the gauge is needed for the tables, not for the tensor (control gauge-pure-second)

This is not a claim of the paper. Adding pure second-order terms
(1/2) sum p_ik z_i z_k (and their conjugates) to phit is the holomorphic
coordinate change V' = V + (1/2) sum p_ik z_i z_k. This change is the
identity to first order at the point. So the frame at the point does not
change, and neither do the curvature components. The derivative tables
change (for example K_{11 Vbar} = q p_11), so C03 and C04 fail under this
control, while C09 keeps holding. Both implementations show this. The
paper's gauge (08:24-37) is therefore a device that simplifies the tables
at 08:126-153. The tensor identity at 08:80 does not depend on it.

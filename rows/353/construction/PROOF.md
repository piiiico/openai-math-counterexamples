# Written arguments for the family 353 ledger

This file holds the steps of `identities.json` that are argued, not computed.
The computations are in `check.py` (implementation 1) and
`independent/independent_check.py` (implementation 2). Line numbers refer to
`source/main.tex` (openai/math `fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb`).
Notation follows the ledger's `conventions` field.

Status labels: **symbolic computation** (exact, by both programs),
**written proof** (this file), **AI review** (`REVIEW.md`). Nothing here is a
formal proof or a human review.

## 1. Section 2 identities for every m (R01-R10)

`check.py` verifies R01-R03 and R06-R10 at m = 1, 2, 3 with generic jets. The
general-m statement follows because every quantity involved is built from
entries whose formulas involve only the two indices in play.

- **Hessian entries (R01).** Direct differentiation of
  u = sqrt(F^2 + t^2) gives u_tt = F^2/u^3, u_it = -t F F_i/u^3 and
  u_ij = (F/u) F_ij + t^2 F_i F_j/u^3. Each entry depends only on
  F, F_i, F_j, F_ij and t, not on m. The m = 2 and m = 3 checks cover every
  entry type: (i, i), (i, j) with i != j, (i, t) and (t, t). So eq. (hessian)
  holds for all m.
- **Block form (R02, R06, R07).** S is unit lower triangular for every m, so
  det S = 1. For any symmetric M,
  (S^T M S)_ij = M_ij + zeta F_j M_it + zeta F_i M_jt + zeta^2 F_i F_j M_tt,
  (S^T M S)_it = M_it + zeta F_i M_tt and (S^T M S)_tt = M_tt. These again
  involve only the indices i, j. The same entry-type argument applies to
  M = D^2 u (R02), M = D^2 zeta (R06) and M = D^2 w (R07).
- **Determinant (R03).** det D^2 u = det(S^T D^2 u S) =
  det((F/u) H) (F^2/u^3) = (F/u)^m det H F^2/u^3 = F^(m+2) u^(-(m+3)) det H.
- **Trace (R08).** For invertible S,
  tr(M^(-1) W) = tr((S^T M S)^(-1) S^T W S). S^T M S is block diagonal, so
  only the diagonal blocks of S^T W S enter:
  tr(M^(-1) W) = (u/F) tr(H^(-1) [h D^2 P - (P/F) zeta h' H])
  + (u^3/F^2)(P/F^2) h''. Multiplying by F/u and using
  u^2/F^2 = 1 + zeta^2 gives eq. (trace), with the term -m zeta h' coming
  from tr(H^(-1) H) = m.
- **The h identity (R09)** and the exponent algebra (R04, R05) are checked
  for symbolic m and k.
- **Affine operator (R10).** U = adj(D^2 u) = det(D^2 u)(D^2 u)^(-1), so
  sum U^ij w_ij = det(D^2 u) tr((D^2 u)^(-1) D^2 w). By R08 and R09, this is
  det(D^2 u)(u/F) h (tr(H^(-1) D^2 P) + k P/F). It vanishes when the second
  equation of eq. (reduced) holds. `check.py` also confirms this at
  m = 1, 2, 3 by differentiating the true w = P (F^2+t^2)^((m+2)/2) F^(-(m+2))
  directly.

## 2. Radial reduction for every m (Q01, Q02)

For F(x) = F(|x|), r = |x| > 0 and Pi = x x^T/r^2, direct differentiation
gives D^2 F = y' Pi + (y/r)(I - Pi). `check.py` verifies this entrywise at
m = 1, 2, 3, 9; the entry formula F_ij = (y' - y/r) x_i x_j/r^2 + (y/r) delta_ij
involves only i and j, so it holds for all m. Pi is the orthogonal projection
onto span(x), so the eigenvalues are y' (once) and y/r (m - 1 times). Then
det D^2 F = y' (y/r)^(m-1), (D^2 F)^(-1) = Pi/y' + (r/y)(I - Pi), and, with
D^2 P = P'' Pi + (P'/r)(I - Pi), tr((D^2 F)^(-1) D^2 P) = P''/y'
+ (m-1) P'/y because tr Pi = 1 and tr(I - Pi) = m - 1. Q02 is checked for
symbolic m, gamma, k. The multipliers r^(m-1) and y' y^(m-1) are positive, so
the two systems are equivalent when r, y, y' > 0.

## 3. Projection inequality (B05)

Let z be in R^3 and p = Pi z. For each coordinate i there are three cases.

- If 0 <= z_i <= u_i, then z_i - p_i = 0.
- If z_i > u_i, then p_i = u_i and the other coordinates of p lie in their
  closed intervals. So p is on the upper face i, where B03 gives
  V_i(p) <= 0, and (z_i - p_i) V_i(p) <= 0.
- If z_i < 0, then p_i = 0 and p is on the lower face i, where B04 gives
  V_i(p) >= 0 (the values 0, 0 and 11 A with A >= 0), and
  (z_i - p_i) V_i(p) <= 0.

Summing over i gives (z - Pi z) . V(Pi z) <= 0. `check.py` (B05) verifies
the two face signs directly. Each face restriction is affine in the other
two coordinates, so its extreme values on the closed face rectangle are
taken at the four vertices, where the signs are checked exactly. The face
inequalities hold on the whole closed faces, edges and corners included. This is the only input
that the Gronwall step (N02, not checked) takes from the box algebra.

## 4. Integrated bounds (G02, G03)

On the box, A, B and C = B D lie in [0, 9/2], [0, 7/2] and [0, 33/2] (G01).
With l = log r, log F(r) - log F(r_0) is the integral of A over
[log r_0, log r], so it lies in [0, (9/2) log(r/r_0)]. That interval is
contained in [0, (9/2) log(R/r_0)] for r_0 <= r < R. The same argument
gives the y bounds with 7/2 and the P bounds with -C in [-33/2, 0]. G03 is
the exact certificate recorded in the ledger. It needs C >= 0, P > 0,
P <= P(r_0) and r >= r_0.

## 5. Nonquadratic (G05)

A quadratic polynomial restricted to the line x = 0 is a polynomial of
degree at most 2 in t, so its third t-derivative vanishes. The third
derivative of sqrt(1+t^2) is -3t (1+t^2)^(-5/2). At t = 1 it is
-3/(4 sqrt 2), whose square is 9/32 != 0.

## 6. Observation X01 (not a claim of the paper)

For the general-m system of lines 350-359, with k = m + 2 and
gamma = (m+3)/(m+2), a stationary point with A != 0 and B != 0 has
A = 1 + B (from Adot = 0) and gamma B D = (m-1) B - (m+1) (from Bdot/B = 0).
Substituting into Ddot = 0 and clearing the factor B gives a quadratic in B.
Its monic form has discriminant

    disc_m = (m - 9)(m - 1)(m + 3)^2 / 64.

So for 2 <= m <= 8 there is no real stationary point with A, B != 0. At
m = 1 the double root is B = -1/2 < 0. At m = 9 the double root is B = 7/2,
which gives A = 9/2 and D = 33/7, that is a*. So for m >= 1, m = 9 is the
least dimension parameter whose system has a stationary point with
A, B, D > 0, and at m = 9 that point is unique. The paper does not state this
and does not need it: lem:box uses only V(a*) = 0 and the monotonicity. We
record it because it explains the `m-eight` control: for m = 8 there is no
real corner to compare the upper faces with. We make no claim about other
constructions or about the n <= 9 rigidity theorem.

## 7. Scope

Out of scope (ledger `not_checked`): the contraction and smoothness in
lem:local (N01), the Lipschitz and Gronwall invariance argument (N02), the
ODE continuation in prop:global (N03), smoothness and entire-ness of u and
the extension to x = 0 (N04), qualitative ODE statements (N05), the
literature claims of the introduction (N06), and the n <= 9 companion paper
(N07). The checks show that the listed algebra is exactly right. They do not
by themselves establish thm:main.

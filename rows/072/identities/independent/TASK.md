# Independent checker task: family 072, the strict inverse-first-power bound

You are writing an independent verification program. Work only in this
directory. Read only the seven section files here (the paper "A strict
inverse-first-power bound for univalent functions", openai/math commit
fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb, `build/sections/00-introduction.tex`
to `06-equality-barrier.tex`) and this file. Do not look for, or read, any
other checker or any file outside this directory.

Write `independent_check.py`. Run it with

    uv run --no-project --python 3.13 --with sympy==1.14.0 --with mpmath==1.3.0 python independent_check.py

Rules:

- Exact arithmetic only. Symbolic identities must reduce to exactly 0
  (`sympy.expand`, `cancel`, `together`, `simplify` of an exact expression,
  or polynomial reduction). Numbers are integers, `fractions.Fraction` or
  `sympy.Rational`. Inequalities need either an exact certificate or a
  rigorous interval enclosure (`mpmath.iv`, outward rounding) whose verdict
  is decided by interval endpoints. No floating-point verdicts anywhere.
- No `assert` in verification logic (the program must behave identically
  under `python -O`). Use explicit `if not ...:` tests.
- Exit 0 if every item gets the verdict `holds`; otherwise print
  `RESULT: fails` and exit 1.
- Support `--negative-control NAME` for the controls listed at the end. Each
  control mutates one hypothesis; the affected items must fail; the program
  must print `RESULT: fails` and exit 1 (never a traceback).
- Keep the runtime under about 2 minutes.

## Method requirement (independence)

The other implementation uses sympy `Function` objects for F and formal
complex chain-rule differentiation, structured nonnegativity certificates
for the inequalities in the proof of `prop:disk`, and Gaussian-rational
tuples for the dyadic products. Use different methods:

- Do not use sympy `Function`. Represent a holomorphic map near a point by a
  generic polynomial (degree at least 3) in (z - z0) with symbolic complex
  coefficients c_j = p_j + i s_j (p_j, s_j real symbols), work in real
  coordinates (x, y), and take real partial derivatives. For identities that
  compare F at two different points (the rebasing T_z), use a generic
  polynomial F(z) = sum c_j z^j of degree at least 4 with symbolic complex
  coefficients and expand.
- For the inequalities of `prop:disk` (P02, P04) use rigorous interval
  arithmetic (`mpmath.iv`) with a subdivision of the (r, theta) region, not
  an algebraic certificate.
- For the dyadic items (D01, L02) use `fractions.Fraction` pairs or sympy
  Rationals, your choice, and your own multiset comparison.

## Conventions

Line numbers below are `file:line` with the section number as the file
(`01` = `01-compact-model.tex`, and so on). H is the upper half-plane,
z = x + i y, the affine product is z.w = x + y w, z^# = (-x + i)/y,
(T_z F)(w) = (F(z.w) - F(z))/(y F'(z)), Q_F = 1/F', m(z) = (z - i)/(z + i),
F = 2 i f o m. k = (beta + 2)/3 (02:102). q_F = i y Q_F'/Q_F = a_F + i b_F.
G_F = F - i y F'/k, J_F = det DG_F / |F'|^2 (04:12-13),
l = log V with V = y^k / |F - xi| (03:8, 04:24). beta ranges over
[1/4, 1] under eq:contrary (02:7) and eq:rho (01:109). "Holds" means the
statement is true exactly as printed, under these conventions.

## Items

Verify each. "Printed" values must be computed from the definitions and then
compared with the printed form; do not hard-code the printed answer as the
computed one.

- **M01** (01:35-36) For f with f(0)=0, f'(0)=1, F = 2 i f o m has F(i) = 0
  and F'(i) = 1, i.e. m(i) = 0 and 2 i m'(i) = 1.
- **M02** (01:61-62) 1 - |m(z)|^2 = 4y/|z+i|^2 and |Q_F(z)| =
  |z+i|^2/(4|f'(m(z))|) (equivalently |2 i m'(z)|^2 = 16/|z+i|^4).
- **M03** (01:43-45, 01:63-67) Derive explicit constants. From the lower
  bound |f'(zeta)| >= (1-rho)/(1+rho)^3, rho = |zeta| (eq:koebe, 01:13-16),
  M02 gives
  |Q_F(x+iy)| <= |z+i|^4 (1+rho)^4/(16 y); on |x| <= 2, 0 < y <= 1 this is
  <= C/y with C = 64 (the value `strip_C`). The local quarter theorem with
  s = 1/2, |f'(0)| = 1 gives radius 1/8, so c = 2 * 1/8 = 1/4 (`omitted_radius`).
  Check the identity and the bound |z+i|^4 (1+rho)^4/16 <= 64 on that strip
  (rho < 1).
- **G01** (01:72-76) The product is a group on H: closure (Im(z.w) = y Im w),
  associativity, identity i (both sides), inverse z^# (both sides).
- **G02** (01:79-84) T_z F lies in K ((T_zF)(i) = 0, (T_zF)'(i) = 1);
  eq:action: T_w(T_z F) = T_{z.w} F and Q_{T_zF}(w) = Q_F(z.w)/Q_F(z).
- **D01** (01:94-104) For n = 1..10: the 2^n products a_1.a_2....a_n with
  a_l in {-1/2 + i/2, 1/2 + i/2} are, as a multiset, exactly
  {u_j + i v : j = 0..2^n - 1}, v = 2^-n, u_j = -1 + (2j+1)v; each u_j is a
  sum sum_{l=1}^n (+-)2^-l; the weight 2^-n equals v. For F(z) = z - i,
  Q_F = 1 identically, so (L^n 1)(F) = v 2^n = 1.
- **P01** (01:123-129) m^{-1}(r e^{i theta}) = x + i y with
  x = -2 r sin(theta)/d, y = (1 - r^2)/d, d = 1 - 2 r cos(theta) + r^2.
- **P02** (01:130) For 1/2 <= r < 1, 3pi/4 <= theta <= 5pi/4 and
  v <= 1 - r < 2v: |x| <= 1 and 1/2 <= y/v <= 4.
- **P03** (01:131-133) dx/dtheta = (4r^2 - 2r(1+r^2) cos theta)/d^2.
- **P04** (01:133) dx/dtheta >= 1/16 on 1/2 <= r < 1, 3pi/4 <= theta <= 5pi/4.
  Also compute the exact value at r = 1/2, theta = pi (`dxdtheta_r_half_theta_pi`).
- **P05** (01:135-143) w = (u+iv)^#.(x+iy) = (x-u)/v + i y/v; if |x - u| <= v
  and 1/2 <= y/v <= 4, w is in [-1,1] x [1/2,4]; Q_F(x+iy) =
  Q_F(u+iv) Q_{T_{u+iv}F}(w); and |f'(r e^{i theta})|^{-1} =
  4 |Q_F(x+iy)| / |x + i(y+1)|^2 at x + iy = m^{-1}(r e^{i theta}).
- **L01** (02:32-50) In an exact finite positive model (a 2x2 positive
  rational matrix L with rational Perron root rho, tau > rho rational,
  R_tau = (I - L/tau)^{-1}): L g = tau (g - 1), g <= M (componentwise),
  L g <= tau(1 - 1/M) g, rho <= tau(1 - 1/M), M >= tau/(tau - rho), and
  mu_tau L = tau mu_tau - (tau/M) delta_{F_tau} with mu_tau = delta R/M.
  Use at least two matrices with non-constant row sums and two values of tau.
- **L02** (02:53-60) (u + iv).(2 + i) = u + 2v + iv; for n = 1..10 the
  translated grid {u_j + 2v} minus {u_j} is exactly {1 + v} minus {-1 + v}
  (as multisets), so mu A_{2+i} - mu = rho^-n v (mu A_{1+v+iv} - mu A_{-1+v+iv}).
- **L03** (02:71-89) a.(x+i) = -1/2 + x/2 + i/2 and b.(x+i) = 1/2 + x/2 + i/2
  for a, b the two points of L; (x+i).(i/2) = x + i/2; for a polynomial test
  g with symbolic coefficients (degree >= 3),
  (1/2) int_0^2 (1/2)[g(-1/2+x/2) + g(1/2+x/2)] dx = (1/2) int_{-1/2}^{3/2} g;
  (i/2).(ih) = ih/2 and 2^-beta rho = 1 for rho = 2^beta (multiplicative
  2-periodicity of h^beta mubar A_{ih}); (ih).(s+i) = (hs+i).(ih);
  for a log-periodic test phi(u) = g(log_2 u) with g 1-periodic (a
  trigonometric polynomial with symbolic coefficients),
  int_y^{2y} phi(u) du/u does not depend on y, and (ih).(iy) = ihy.
- **K01** (02:99-101) i y Q'/Q = -i y F''/F' for Q = 1/F'.
- **K02** (02:102-104) 3(k-1) = beta - 1, and 3/4 <= k <= 1 for 1/4 <= beta <= 1.
- **K03** (02:105-106) q_{T_zF}(w) = q_F(z.w).
- **K04** (02:118-122) With Q holomorphic and nonvanishing, a = Re q:
  d|Q|/dy = |Q| a / y and Laplacian |Q| = |Q| |Q'/Q|^2.
- **K05** (02:110-123) From E|Q_F(x+iy)| = y^-beta, Q_F(i) = 1 and K04
  (differentiation at y = 1, x = 0 under E): E a_F(i) = -beta and
  E |q_F(i)|^2 = beta(beta+1). Report the coefficient lists in beta, ascending
  (`Ea_coeffs`, `Eq2_coeffs`).
- **E01** (03:36-37) (T_zF)(z^#) = -F(z) Q_F(z)/y (with F(i) = 0).
- **E02** (03:34-40) Substituting E01 into eq:law with
  Phi(F) = |F(z^#)|^-3 gives E[|F'(z)|^2 |F(z)|^-3] = y^(-beta-3) E|F(z^#)|^-3
  (check the exponent bookkeeping of |Q|, |F|, y).
- **E03** (03:45-47) z -> z^# is an involution, preserves |m(z)|, has
  Im z^# = 1/y and absolute Jacobian y^-3; the weight y^(-beta-3) times
  the Jacobian of the inverse becomes Y^beta in the new height Y
  (`involution_jacobian_exponent` = the exponent of y).
- **E04** (03:70-74) With 3k = beta + 2: (y^k/|F(z)|)^3 = y^(beta+2) |F|^-3,
  and on B(z, y/2), (Im w)^beta >= (y/2)^beta for 0 <= beta <= 1, area
  pi y^2/4, so the submean bound holds with C_beta = 2^(beta+2)/pi.
- **E05** (03:85-90) H(s) = int_s^inf (y - s) H''(y) dy for H decaying
  with its derivatives (test H = (a0 + a1 y + a2 y^2) e^-y symbolically), and
  Laplacian(psi o F) = |F'|^2 (Laplacian psi) o F for holomorphic F and a
  generic smooth psi.
- **E06** (03:112-130) (local quarter on B(z, y)) an omitted xi has
  |F(z) - xi| >= y|F'(z)|/4; for x, x' in one cell [jh, (j+1)h) and
  h <= y <= 2h, (x' - x)/y + i h/y lies in [-1,1] + i[1/2,1]; the covering
  area (C/h)(h^k)^2 = h^(2k-1), and sum_l 2^(-l(2k-1)) converges iff
  k > 1/2, which holds for k >= 3/4.
- **J01** (04:15-16) The real derivative columns of G_F are
  d_x G = (F'/k)(k + q_F) and d_y G = (i F'/k)(k - 1 + q_F).
- **J02** (04:19) k^2 J_F = k(k-1) + (2k-1) a_F + |q_F|^2.
- **J03** (04:20) k^2 E J_F(i) = (4 beta - 1)(beta + 2)/9, using K05 and
  k = (beta+2)/3. Report the coefficients in beta, ascending (`kkEJ`).
- **J04** (00:135-136, 04:20) k^2 E J_F(i) > 0 for 1/4 < beta <= 1 and = 0 at
  beta = 1/4.
- **C01** (04:24-28) Laplacian l = -k/y^2 and (l_x, l_y) = (-Re r_0, k/y + Im r_0),
  r_0 = F'/(F - xi).
- **C02** (04:30-31) grad l = 0 iff G_F(z) = xi (F' != 0, y > 0).
- **C03** (04:32-39, 05:22-24) At a critical point: V = k y^(k-1) |Q_F|,
  r_0' = k(k + q_F)/y^2, V^3 = k^3 y^(beta-1) |Q_F|^3, i.e.
  y^(beta-1)|Q_F|^3 = (V/k)^3.
- **H01** (04:41-44) At a critical point,
  Hess l = (k/y^2) [[-(k + a), b], [b, k - 1 + a]].
- **H02** (04:46-49) det Hess l = -(k^4/y^4) J_F (`hess_det_factor` = -1),
  trace Hess l = -k/y^2 < 0, so J > 0 gives a saddle and J < 0 a local maximum.
- **A01** (04:107-114) With Y = Im t, eta = (xi - F(t))/(Y F'(t)):
  G_{T_tF}(w) = (G_F(t.w) - F(t))/(Y F'(t)), J_{T_tF}(w) = J_F(t.w),
  V_eta^{T_tF}(w) = Y^(1-k) |F'(t)| V_xi^F(t.w).
- **A02** (04:79-81) d_xi [log V_xi(z)](v) = Re(v/(F(z) - xi)) at fixed z.
- **T01** (05:12-21) omega_F |J_F| / (|J_F| |F'|^2) = y^(beta-1) |Q_F|^3 with
  omega_F = y^(beta-1) |Q_F|.
- **T02** (05:38-46) eq:law gives E[omega_F(z) Phi(T_zF)] = y^-1 E Phi(F)
  (density dx dy/y), and int_{|x|<=1, 1<=y<=2} dx dy / y = 2 log 2
  (`base_box_log2_coeff` = 2).
- **T03** (05:49) G_F(i) = -i/k for every F in K (`kG_i` = real and
  imaginary parts of k G_F(i)).
- **T04** (05:62-104) If z in B and 1/N <= y'/y <= N, |x' - x| <= N y, then
  z' in B'; int_B dx dy/y = 2 S log Y; int_{B'} dx dy / y =
  2(S + NY)(log Y + 2 log N); the ratio of the two right sides tends to 1
  as S -> inf and then Y -> inf.
- **B01** (06:12-17) At k = 3/4, J_F = 0 iff |q_F + 1/4|^2 = 1/4
  (`barrier_center_radius2` = center and radius^2), hence |q_F| >= 1/4 and
  |F''/F'| >= 1/(4y).
- **B02** (06:21-24) b_eps is harmonic.
- **B03** (06:26-32) On the boundary of [-1,1] x [eps, 1] (0 < eps < 1/2),
  b_eps <= -log 4 - log y (sides and top: added term 0; bottom: factor in
  [0,1]); at i/2 the coefficient of log(1/eps) is positive (exact form or a
  rigorous enclosure).
- **F01** (06:46-52, 00:31-37, 00:44-52) With 2^-n <= 1 - r < 2^(1-n) and
  0 <= beta < b < 1/4: 2^(bn) < 2^b (1-r)^-b, epsilon = 1/4 - b lies in
  (0, 1/4); Kraetzer's prediction at p = -1 is 1/4 (`kraetzer_m1`).

## Canonical output

Print exactly this canonical summary to stdout (one line each, this order,
`\n` endings; stdout may also contain lines starting with `# `, which are
not part of the canonical text, and must end with the two lines shown after
`end`):

    family072 canonical summary v1
    source_commit fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb
    <ID> <verdict>          (one per item, in the order listed above)
    value strip_C <C>
    value omitted_radius <c>
    value dyadic_n3 <the 8 abscissae u_j for n = 3, increasing>
    value dxdtheta_r_half_theta_pi <value>
    value Ea_coeffs <c0> <c1>
    value Eq2_coeffs <c0> <c1> <c2>
    value kkEJ <c0> <c1> <c2>
    value involution_jacobian_exponent <e>
    value hess_det_factor <f>
    value base_box_log2_coeff <c>
    value kG_i <re> <im>
    value barrier_center_radius2 <c> <R2>
    value kraetzer_m1 <v>
    end

then `summary_sha256 = <hex>` (SHA-256 of the canonical text: the lines from
`family072 canonical summary v1` through `end`, each followed by `\n`) and
`RESULT: holds` or `RESULT: fails`. Verdicts are `holds` or `fails`. Numbers
are printed as Python `str(fractions.Fraction(...))` (so `-2/9`, `4`, `0`),
separated by single spaces. Values are computed, under the active control,
from the (possibly mutated) hypotheses, never copied from this file.

## Negative controls

Each must exit 1 under `python3` and `python3 -O`.

- `k-unshifted`: k = (beta + 1)/3 in place of (beta + 2)/3 (02:102), used
  everywhere k appears (at the equality case beta = 1/4, k is then 5/12).
- `moment-sign`: d|Q|/dy = -|Q| a/y in place of +|Q| a/y (02:120), and every
  consequence derived from it.
- `r-from-zero`: r ranges over [0, 1) in place of [1/2, 1) in prop:disk.
- `G-plus`: G_F = F + i y F'/k in place of F - i y F'/k (04:12), with J_F
  its normalized Jacobian.
- `cell-shift-one`: right translation by 1 + i in place of 2 + i (02:54).
- `barrier-cos-pi`: cos(pi x) in place of cos(pi x/2) in b_eps (06:23).

Write `NOTES.md` describing your methods, anything ambiguous in the TeX,
which items fail under each control, and anything you think is wrong in the
paper (check carefully before calling something an error). Record
`output.txt` (the stdout of a normal run) and each control's stdout as
`control-<name>.txt` in this directory.

## UPDATE 1 (after an AI review of the other implementation)

1. **Line numbers.** The section-03 and section-06 line numbers in the first
   version of this file were wrong (offset by 126 and 118). They are now
   corrected above. No statement changed.
2. **Three new items**, in this order in the canonical summary: D02 directly
   after D01, E07 directly after E06, C04 directly after C03.
   - **D02** (01:149-150) If v = 2^-n <= 1 - r < 2v, then
     (n - 1) log 2 < log(1/(1-r)) <= n log 2, so n/log(1/(1-r)) -> 1/log 2
     as r -> 1 (n -> infinity).
   - **E07** (03:43-44) int_{|omega| >= c} |omega|^-3 dA(omega) = 2 pi/c
     (finite) for c > 0.
   - **C04** (04:180-185) The angle form (X1 dX2 - X2 dX1)/|X|^2 is closed
     wherever X != 0, for a generic smooth X = (X1, X2) of (x, y) (for
     example generic polynomials with symbolic coefficients).
3. **Stricter checks.** B01: compare the whole J polynomial at k = k(1/4)
   with the completed square. B03: evaluate b_eps itself on each boundary
   piece (do not only inspect its factor), derive the bottom factor and the
   coefficient at i/2 from b_eps, and justify the cosine range by
   |omega| <= pi/2. Each item function must return an explicit boolean; a
   non-boolean result or an exception is a failure, and an exception must
   be reported distinctly (a line starting `# ` naming the exception).
4. Control `barrier-cos-pi` tests harmonicity and the printed vanishing of
   the added term on the sides; it is not a counterexample to b_eps <= u.

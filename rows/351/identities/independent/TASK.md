# Independent checker task: family 351 Ricci-flow identities

You are writing an independent verification program. Work only in this
directory. Read only the five `.tex` files here (sections 02-06 of the paper
"A closed Ricci flow with bounded scalar curvature and finite-time curvature
blowup", openai/math commit fd4aeeb) and this file. Do not look for, or read,
any other checker or any file outside this directory.

Write `independent_check.py`. Run it with

    uv run --no-project --python 3.13 --with sympy==1.14.0 python independent_check.py

(you may add `--with symengine==0.14.1` and use symengine as a second CAS for
part or all of the work; say so in NOTES.md). Rules:

- Exact arithmetic only: symbolic identities must reduce to exactly 0
  (`sympy.cancel`/`together`/`expand`, trig simplification only where angular
  coordinates force it); numbers are integers or `fractions.Fraction`; no
  floating-point verdicts anywhere. Irrational comparisons (square roots, e)
  must be done by exact integer/rational reasoning (squaring with sign checks,
  rational series bounds with remainder).
- No `assert` in verification logic (must behave identically under
  `python -O`). Use explicit `if not ...: fail(...)`.
- Exit status 0 if every item gets its expected verdict and prints the
  canonical summary; exit 1 on any failure (print `RESULT: fails`).
- Support `--negative-control NAME` for the controls listed at the end: each
  control mutates one hypothesis, the affected check must fail, the program
  must print `RESULT: fails` and exit 1 (not a traceback).

## Method requirement (independence)

The other implementation uses explicit coordinate Christoffel symbols at
sample (p,q) and an x-coordinate jet calculus. Use different methods:

- Curvature of g = ds^2 + phi(s)^2 g_{S^p} + r(s)^2 g_{S^q} (sphere metrics of
  curvature 1): Cartan structure equations in an orthonormal coframe
  e^0 = ds, e^i = phi * theta^i, e^alpha = r * theta^alpha, done for general
  symbolic p, q (e.g. with representative indices i != j in S^p and
  alpha != beta in S^q, and multiplicities p, q counted symbolically). Derive
  the sectional curvatures, show the curvature operator is diagonal on the
  wedge basis ("pure"), and get Ricci, scalar curvature and |Rm|^2 from that.
  Also confirm, for at least two explicit (p,q) with p,q >= 2, by any second
  route you like (e.g. Koszul formula on the frame).
- Downstream identities: work with arclength derivatives (s-jets) or directly
  with functions u(r,t), v(r,t), z = v^2 of the radius r, and the chain rule
  you derive yourself. Use the flow d/dt g = -2 Ric with the Ricci eigenvalues
  YOU derived.

## Items and canonical output

Verify each item below and print exactly this canonical summary to stdout
(one line each, in this order, `\n` line endings, nothing else on stdout
except optional lines starting with `# `, which are excluded from the
canonical text):

    family351 canonical summary v1
    source_commit fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb
    <ID> <verdict>          (one line per ID below, in the listed order)
    value q_min_real_d <int>
    value q_min_d_lt_5_2 <int>
    value q_min_B_one_plus_B <int>
    value q_min_exp_bound <int>
    value q_min_z_le_2_lt_q_minus_1 <int>
    value q_min_cylinder <int>
    value k_min_even_exponents <int>
    value q_min_margin_C0 <int>
    value heat_iteration_series <fraction p/q in lowest terms>
    end

then a final line `summary_sha256 = <sha256 hex of the canonical text>`
where the canonical text is all the lines above from `family351 canonical
summary v1` through `end`, each followed by `\n`; then `RESULT: holds`.

`<verdict>` is `holds` if the statement as printed in the tex (with the
reading given below) is exactly true, `corrected` if it is true only after a
change you must describe in NOTES.md, `fails` if false. Decide it yourself.

Conventions: p = 2 is fixed in the paper (02:7) but use symbolic p wherever
the statement makes sense for general p; m = p + q; A^2 = (p-1)/(m-1),
B^2 = (q-1)/(m-1); d, nu, sigma as in 02:8-14; delta = T - t,
theta = delta^sigma; z = r_s^2, v = r_s, u = log phi; D F := F_t|_r - z F_rr
- (q-1+z)/r F_r (03:93-95). Sectional curvatures h, h_q, j, l, mu as 03:14-21.

- C01 (02:22) nu/d = sigma - 1/2.
- C02 (02:23, 02:135) sqrt(delta) delta^(nu/d) = theta; with alpha_k = nu/d and
  tau = -log delta, sqrt(delta) Y e^(-alpha_k tau) = Y theta.
- C03 (02:11, 06:24-25) with p = 2: d is real iff q >= 7 (q >= 1 integer);
  d > 2 for all integer q >= 7; d is strictly decreasing in q and tends to 2;
  2 < d < 5/2 holds for integer q exactly when q >= 12.
- C04 (06:286) d_q = (q+1 - sqrt((q+1)(q-7)))/2 equals d at m = q+2, and d
  is a root of d^2 - (m-1) d + 2(m-1) = 0.
- C05 (02:136-141) with Ut = log(phi/((A/B) r)), gamma = r/sqrt(delta),
  f = r u_r: f = 1 + gamma Ut_gamma and f_r = (gamma/sqrt delta)(Ut_gg + Ut_g/gamma).
- G01 (03:14-24) the five sectional curvatures, and the curvature operator is
  pure (no other nonzero components in the adapted orthonormal frame).
- G02 (03:26-30) Ricci eigenvalues lambda_0, lambda_p, lambda_q.
- G03 (03:32-38) the warping flow equations for d/dt|_x r and d/dt|_x phi
  follow from d/dt g = -2 Ric, and [d/dt|_x, d/ds] = lambda_0 d/ds
  (with ds = chi dx, d/dt chi = -lambda_0 chi).
- G04 (03:56-63) the evolution equation of r_s.
- G05 (03:86) the u equation of eq. sideways.
- G06 (03:87-88) the v equation of eq. sideways.
- G07 (03:93-98) Delta r = r_ss + q r_s^2/r + p phi_s r_s/phi;
  r_t - Delta r = -(q-1+z)/r; (d/dt - Delta) F(r,t) = D F.
- G08 (03:103-105) eq. ratio-heat.
- G09 (03:126-137) delta^nu gamma_1^(-d) = Y_1^(-d) for
  gamma_1 = Y_1 delta^(nu/d); d/d(log r) log(phi/r) = f - 1; if
  Ut >= c_1 Y_1^(-d)/2 then phi/r >= A/B + (A/B)(exp(c_1 Y_1^(-d)/2) - 1).
- G10 (03:163-168) with p = 2: 1 - B^2 = 2/(q+1); r u_r = 1 + gamma Ut_gamma;
  (p-1) r^2 e^(-2u) = (q-1) e^(-2 Ut) (general p); if |z - B^2| <= 1/q or
  B^2 <= z <= 1 then |z-1| <= 3/q (q >= 1); if |gamma Ut_gamma| <= 1/q or
  0 <= f <= 1 then r|u_r| <= 1 + 1/q; e^(2/q) <= 1 + 4/q; C_0 = 4 suffices
  for the three bounds of eq. uniform.
- G11 (03:208-216) the pulled-back metric delta^(-1) g in gamma is as printed;
  at z = B^2, Ut = 0 it is the cone over A^2 g_Sp + B^2 g_Sq; that cone is
  Ricci-flat (general p, q >= 2).
- K01 (04:88-91) eq. curvature-norm.
- K02 (04:121-130) eq. scalar-f, and phi_ss/phi = z(u_rr + u_r^2) + z_r u_r/2,
  r_ss = z_r/2.
- K03 (04:151-166) at f = 1 the non-differentiated terms equal
  p(p-1)/(phi/r)^2 + q(q-1) - m(m-1) z, vanish at phi/r = A/B, z = B^2, and
  are <= -kappa < 0 when phi/r >= A/B + eps_1 (eps_1 > 0) and z >= B^2;
  p f + q <= m for f <= 1.
- K04 (04:181-188) eq. w-operator identity for w = 1 - v (the equality), and
  u_r = phi_s/(phi v).
- K05 (04:189-192) the operator of 04:183-184 applied to r/theta.
- K06 (04:194) with p = 2: B(1+B) > 1 exactly for integer q >= 3.
- R01 (05:50-56) eq. cutoff-heat expansion for V = zeta H when
  H_rho = a H_yy + b H_y + F.
- R02 (05:74-78) with R_j = 7/4 - 2^(-j)/4 and d_j = R_(j+1) - R_j, the series
  sum_{j>=0} 16^(-j) d_j^(-2) converges; report its exact value as
  heat_iteration_series.
- R03 (05:98-113) on P_2 = (-2,2) x [-4,0]: 1 <= R_c/r_c <= 3; for q >= 16:
  r_c/2 <= r <= 7 r_c/2; with r_c <= sqrt(delta_c)/8: r^2 <= (49/256) delta_c
  < delta(t); earliest time >= t_c - delta_c/(16 q).
- R04 (05:126, 05:131) R_c'(t) = -(q-1)/R_c(t).
- R05 (05:133-139) eq. H-coefficients for H = q(v-1) pulled back.
- R06 (05:140-148) q|v-1| = q|z-1|/(v+1); the drift identity
  h_c(q-1)(1/r - 1/R_c) = -(q-1) h_c^2 y/(r R_c) and its bound on P_2 by a
  numerical constant; q h_c^2 = r_c^2.
- R07 (05:152-155) z_r = 2 v H_y/(q h_c).
- R08 (05:157-162) eq. ur-equation.
- R09 (05:163-178) b_W, c_W for W = r_c u_r pulled back, and
  W_y(0,0) = r_c h_c u_rr(r_c, t_c).
- R10 (05:227-240) the 3x3 matrix represents sum_{i != j} K_ij D_i D_j in the
  coordinates (alpha, sqrt p beta, sqrt q chi), with the stated mixed terms.
- R11 (05:242-249) eq. curv-sideways.
- R12 (05:250-255) after multiplication by r^2 the entries are the stated
  expressions in z, r u_r, r^2 u_rr, r z_r, r^2 e^(-2u); with eq. uniform and
  eq. largeq-derivatives the diagonal upper bounds 0, q-1+C_0, C_0 hold; the
  off-diagonal sizes are O(sqrt q), O(1), O(sqrt q); Gershgorin gives
  lambda_max <= q - 1 + C sqrt q with C independent of q.
- B01 (06:23-35) e = a - L/sigma = a - d + d/k for L = k-1; with a = 5/2 and
  2 < d < 5/2, every even k >= 4 gives 0 < e < 1, nu > 1, sigma > 1/2;
  m_frak = (q-28)/2 - C sqrt q at a = 5/2.
- B02 (06:88-95) eq. inner-barrier-computation, both the equality and the
  inequality (given z >= 0, a, sigma, b_0 > 0, r^2 <= D_0).
- B03 (06:100-103) L D_0/delta <= L xi^2 + L b_0 delta^(2 sigma - 1), and
  L xi^2 <= 1/4 for xi = min(1/8, 1/(2 sqrt L)).
- B04 (06:105-117) c D_0 bound and the numerator of eq. strict-ricci-super
  equals m_frak - b_0 C_* (given L D_0/delta <= 1, z <= 2).
- B05 (06:119-129) H at r = xi sqrt(delta), and the exponent
  nu - 1 - (L - a/2) = (a-d)/2.
- B06 (06:143-152) delta^L = theta^(a-e); H <= r^(-e) for r >= theta;
  H <= b_0^(-a/2) r^(-e) for 0 < r <= theta.
- B07 (06:163-172) eq. power-operator and eq. scalar-powers.
- B08 (06:173-184) D S_eps >= 2 K_R^2 r^(-2e) >= 2|Ric|^2 given
  0 <= z <= 2 < q - 1 and C_2 >= 2 K_R^2/(l_0 (q-1)), l_0 = 2 - 2e in (0,2).
- B09 (06:230-243) eq. outer-barrier equality, 1/2 <= H_o <= 1, and the two
  inequalities, given z >= 0, Gamma^2 >= max(2 b_1, 4(q-1)), r >= Gamma sqrt delta,
  b_1 > 2 D_1 + 1, D_1 > 0.
- B10 (06:268-280, 06:310-318) j = phi^(-2) where phi_s = 0;
  theta = (T-t)^(k/d); 2k/d > 1 for even k >= 4 and q >= 12; dim q+3 >= 4.

Value definitions (p = 2, a = 5/2):
- q_min_real_d: least integer q >= 1 with (m-1)(m-9) >= 0 for it and all larger q.
- q_min_d_lt_5_2: least integer q with 2 < d < 5/2 for it and all larger q.
- q_min_B_one_plus_B: least integer q >= 1 with B(1+B) > 1 for it and all larger q.
- q_min_exp_bound: least integer q >= 1 with e^(2/q') <= 1 + 4/q' for all q' >= q.
- q_min_z_le_2_lt_q_minus_1: least integer q with 2 < q - 1.
- q_min_cylinder: least integer q >= 1 such that r_c/2 <= r <= 7 r_c/2 holds on
  the closed cylinder y in [-2,2], rho in [-4,0], for every r_c > 0.
- k_min_even_exponents: least even k >= 2 such that 0 < e < 1, nu > 1,
  sigma > 1/2 hold for every integer q >= 12.
- q_min_margin_C0: least integer q with m_frak > 0 when C = 0.

## Negative controls (each must make the program exit 1 with RESULT: fails)

- `drift-sign`: in R05 use R_c'(t) = +(q-1)/R_c (the claimed b must then fail).
- `q-plus-z`: in the operator D use q + z in place of q - 1 + z (G07 fails).
- `drop-pv3`: drop the -p v^3 u_r^2 term from the v equation (G06 fails).
- `L-equals-k`: take L = k in B01/B05 (the exponent identity fails).
- `a-equals-2`: take a = 2 in B01/B04 (the margin no longer contains the
  required leading (a-2)(q-1) > 0 term; the k_min/e range check fails).
- `q-eleven`: claim 2 < d < 5/2 at q = 11 (C03 fails).

## Output files

- `independent_check.py`, `NOTES.md` (method, what is and is not covered,
  anything you found that disagrees with the tex, runtime), and the program's
  stdout from a normal run saved as `output.txt`.
- Keep the runtime under about 5 minutes.

When done, report: the summary hash, the verdict of every item, the eight
values, runtime, and any item where the tex looked wrong to you (file:line,
your exact corrected statement, minimal reproducer).

## UPDATE 1 (sent after the first run)

Add one item, G12, placed right after G11 in the canonical order (so the ID
list is ... G10 G11 G12 K01 ...):

- G12 (03-geometry.tex:74, used again at 06-barriers.tex:183)
  (d/dt - Delta) R = 2|Ric|^2 for the doubly warped flow, where
  R = lambda_0 + p lambda_p + q lambda_q,
  |Ric|^2 = lambda_0^2 + p lambda_p^2 + q lambda_q^2, d/dt at fixed manifold
  point under d/dt g = -2 Ric (your own derived flow), Delta the Laplacian of
  the warped product on functions of (s,t), symbolic p, q.

Also remove the runtime from the "# runtime ..." comment line (it makes
output.txt non-deterministic; print just "# negative control: <name or None>").

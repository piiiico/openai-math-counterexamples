# Independent checker for family 351: notes

Scope: sections 02-06 of "A closed Ricci flow with bounded scalar curvature
and finite-time curvature blowup" (openai/math commit fd4aeeb), as excerpted in
the five `.tex` files in this directory. I read only those files and
`TASK.md`. I did not read any other checker. I wrote the program with
Anthropic Claude (Claude Code). It is AI work and has had no human review.

Run:

    uv run --no-project --python 3.13 --with sympy==1.14.0 python independent_check.py

Interpreter 3.13.15, sympy 1.14.0. I used sympy as the only CAS; I did not use
symengine. A normal run takes about 2.2 s of wall time on this machine,
including uv start-up. The runtime is no longer printed, so `output.txt` is
deterministic. The normal run exits 0 and prints `RESULT: holds`. The output
under `python -O` is byte-identical.

Summary hash (canonical text from `family351 canonical summary v1` through
`end`):

    summary_sha256 = f399d886b3f6e7a0d70a8c9260d16a8a5788bb99ecba895e7d27c5f2157b3682

## Verdicts

All 45 items: `holds` (including G12, added in a later update to the task). I found no statement in the tex that is false under the
readings in `TASK.md`. So the program has no `corrected` or `fails`
verdicts and no `unchecked` items.

Values: q_min_real_d 7, q_min_d_lt_5_2 12, q_min_B_one_plus_B 3,
q_min_exp_bound 2, q_min_z_le_2_lt_q_minus_1 4, q_min_cylinder 16,
k_min_even_exponents 4, q_min_margin_C0 29, heat_iteration_series 256/3.

## Method

### Curvature (G01, G02, K01, R10, G11)

* **Cartan, general symbolic p, q.** I use a formal exterior algebra over
  the functions of s. Its generators are `ds`, the sphere coframes `theta^x`
  and the sphere connection forms `wbar^x_y`. The frame indices are
  representatives: `i, j` in S^p, `a, b` in S^q, and generic summation
  indices `k` (S^p) and `g` (S^q). A sum over a sphere index is kept as one
  of two formal 2-forms:
  `S(x) = sum_k wbar^x_k ^ theta^k` and `T(x,y) = sum_k wbar^x_k ^ wbar^k_y`.
  The unit-sphere structure equations are `d theta^x = -S(x)` and
  `d wbar^x_y = theta^x ^ theta^y - T(x,y)`.
  - The ansatz connection is `omega^x_0 = F_x' theta^x`,
    `omega^x_y = wbar^x_y` for the same factor, and 0 across factors. The
    program checks that it is antisymmetric and that it satisfies
    `de^a = -omega^a_c ^ e^c`, summed over all c. Together these identify it
    as the Levi-Civita connection.
  - The program computes `Omega^a_b = d omega^a_b + omega^a_c ^ omega^c_b`
    for the five type pairs. Each one equals exactly `K_ab e^a ^ e^b`, and
    every formal S and T term cancels. This shows the curvature operator is
    pure (diagonal on the wedge basis).
  - The five K_ab agree with 03:14-21.
  - Ricci, scalar curvature, |Rm|^2 and the reaction form come from these
    K_ab, with the multiplicities `dim(T1) * (dim(T2) - [T1 == T2])` for
    ordered pairs counted symbolically in p and q.
  - A formal zero implies an actual zero, so the check cannot pass falsely.
* **Second route: Koszul formula, (p,q) = (2,2), (2,3), (3,2).** I use the
  explicit orthonormal frame in hyperspherical coordinates
  (`E_0 = d_s`, `E_x = (phi * prod sin)^-1 d_x`, ...). The program computes
  the structure constants from Lie brackets, then the Koszul coefficients
  `Gamma_abc = (C_ab^c - C_bc^a + C_ca^b)/2`. It then checks every component
  R_abcd against `K_ab (delta_bc delta_ad - delta_ac delta_bd)`, with the
  K_ab from 03:14-21. The trigonometric identities are applied exactly: the
  numerator is reduced modulo `C_x^2 + S_x^2 - 1`.
* **Mutation tests** (run during development, not shipped). Each of these
  makes the curvature checks fail:
  - flipping the sign of the connection (caught by antisymmetry or by the
    first structure equation);
  - giving the sphere curvature 2;
  - dropping T;
  - changing the printed j;
  - changing h_q (caught by the Koszul route);
  - changing the factor 4 in |Rm|^2;
  - changing A^2 in the cone.

### Downstream identities (G03-G08, G12, K02, K04, R05, R08, R09, R11)

* **s-jets.** `P_n` and `R_n` stand for the s-derivatives of phi and r at
  fixed t.
  - The flow comes from `d/dt g = -2 Ric`, using the Ricci eigenvalues
    derived above: `phi_t = -lambda_p phi` and `r_t = -lambda_q r`.
  - Higher jets use the commutator `[d_t, d_s] = lambda_0 d_s`:
    `Dt(P_n) = Ds(Dt(P_{n-1})) + lambda_0 P_n`. The program checks the
    commutator separately from `ds = chi dx` and `chi_t = -lambda_0 chi`.
  - The Laplacian of a radial function is built from the connection forms
    (`omega^x_0(E_x)`). The program cross-checks it against the divergence
    form `(phi^p r^q f_s)_s / (phi^p r^q)`.
* **Conversion to the radius coordinate.**
  - Space: `d/ds = v d/dr`. Here `phi = e^u` (the symbol `EU`, with
    `d_r EU = EU u_r`), `r` is the coordinate and `r_s = v`.
  - Time: `G_t|_r = G_t|_x - G_r r_t|_x`.
  - The u- and v-equations below are derived this way and then compared
    with the printed formulas. They are never taken from the tex. R05, R08,
    R09 and K04 use these derived equations.
* **Pulled-back cylinder (R05, R09).** The program differentiates the map
  `t = t_c + h^2 rho`, `r = R_c(t) + h y` exactly. It gets `dr/dy = h` and
  `dr/drho = R_c'(t) h^2`, with `R_c' = -(q-1)/R_c` (R04). Then
  `G_y = h G_r`, `G_yy = h^2 G_rr` and `G_rho = h^2 (G_t + R_c' G_r)`.

* **G12** (03:74, used again at 06:183). The program checks that
  `(d/dt - Delta) R = 2|Ric|^2` holds as an exact identity in the s-jets.
  - It takes `R = lambda_0 + p lambda_p + q lambda_q` and
    `|Ric|^2 = lambda_0^2 + p lambda_p^2 + q lambda_q^2`, with the Ricci
    eigenvalues derived by the Cartan route. p and q are symbolic.
  - d/dt is the derived flow at a fixed manifold point. Delta is the
    radial Laplacian from the connection forms. The jets go up to order 4.
  - Mutation test: factor 1 or 3 in place of 2 gives a nonzero residual.
  - Verdict: `holds`.

### Inequalities and values

* **Quadratic irrationals.** The sign of `a + b sqrt(N)`, with a, b, N
  Fractions, is decided by squaring with sign checks. This is used for d(q),
  for B, and for the cylinder bounds.
* **Polynomial claims "for all q >= q0".** Each one has a certificate: after
  the Taylor shift `q = q0 + t`, every coefficient is nonnegative and the
  constant term is positive.
* **The exponential.** I use rational bounds for e (a partial sum, plus a
  remainder of at most `2/(N+1)!`).
  - For every integer q >= 2, `x = 2/q` lies in (0, 1]. Then
    `e^x <= 1 + x + x^2 (e-2) <= 1 + 2x`, because `e - 2 < 1`.
  - At q = 1, `e^2 > 5` (checked with the lower bound for e).
* **R12.** The program bounds each entry of r^2 M monomial by monomial from
  these hypotheses:
  - `0 <= z <= 1 + 4/q` and `|r u_r| <= 2`;
  - `|r z_r| <= C_L/sqrt q` and `r^2 |u_rr| <= C_L sqrt q`;
  - `(p-1) r^2 e^-2u <= (q-1)(1 + 4/q)`;
  - `sqrt 2 <= 3/2`.

  It then checks that each size bound, divided by the claimed order, is a
  Laurent polynomial in `sqrt q` with nonnegative coefficients and
  nonpositive exponents. So for q >= 1 it is at most the sum of its
  coefficients, a constant independent of q. The Gershgorin constants are
  `19 C_L/2 + 30`, `9 C_L + 49` and `C_L/2 + 19` (rows 0, 1, 2). So
  `lambda_max <= q - 1 + (9 C_L + 49) sqrt q`, where C_L is the constant of
  eq. largeq-derivatives.

## Readings and conventions I used

* **K01.** `|Rm|^2 = sum_{abcd} R_abcd^2` over all ordered index
  quadruples. With that convention the factor 4 in 04:89-91 is exact. With
  the convention that sums over a<b, c<d, the factor would be 1.
* **R10.** The convention is `<Rm(D),D> = sum_{i != j} K_ij D_i D_j`, with
  K_ij the sectional curvature, as stated at 05:205-207.
* **G10.** `e^(2/q) <= 1 + 4/q` is false at q = 1 (e^2 > 5) and true for
  every q >= 2. The tex says "for large q" (03:168), so the verdict is
  `holds`.
* **R03 / q_min_cylinder.**
  - On the closed cylinder at q = 16, the lower bound `r >= r_c/2` holds
    with equality at (y, rho) = (-2, 0).
  - For q <= 15, `1 - 2/sqrt q < 1/2`, so the lower bound fails.
  - The tex uses the open interval y in (-2, 2), where the inequality is
    strict for q >= 16.
  - The upper bound `sqrt(9 - 8/q) + 2/sqrt q <= 7/2` holds for all
    q >= 16. (It also holds for some smaller q, for example q = 1, but not
    for q = 4.)
* **C03 / 02:15.** The tex states `q >= 10` in Proposition `prop:input`.
  But `2 < d < 5/2` needs q >= 12. This is not a contradiction: 06:23-25
  separately chooses q large.
* **B01 / k_min_even_exponents.**
  - The task asks for "every integer q >= 12". The checks use the range
    `2 < d <= d(12) = (13 - sqrt 65)/2` (by C03, the infimum 2 is not
    attained).
  - At k = 2, `e < 1` fails (it needs d > 3) and `nu > 1` fails (it needs
    d < 2). At k = 4, all four conditions hold for every q >= 12. So the
    value is 4.
  - At a = 2 (the negative control), k = 4 still gives `0 < e < 1`. The
    claim "every even k >= 4" fails at k = 6, q = 12.
* **B04.** The `a-equals-2` control fails because m_frak has no positive
  leading `(a-2)(q-1)` term. The numerator identity in eq.
  strict-ricci-super holds for any a, so I added this extra check: the final
  `> 0` in 06:113-117 needs it.

## What this does not cover

* The analytic arguments: maximum principles and first-contact arguments,
  Shi's estimates, the Calderon-Zygmund and Sobolev estimates of Lemma
  heat-perturbation, the blow-up contradiction arguments, and every input
  from Stolarski's construction (the profile bounds, inner inputs and
  tolerances).
* The program checks the identities and the elementary inequalities those
  arguments use, given the stated hypotheses.
* Monotonicity of `exp`, `sqrt` and positive real powers is used as an
  elementary fact in G09, G10, B06 and R03. It is not machine-checked.
* Hypotheses such as `z >= 0`, `|z - 1| <= C_0/q`, the reaction bounds and
  `|Ric| <= K_R r^-e` are taken as given, exactly as in the item list.
* The Koszul second route is done only for (p,q) = (2,2), (2,3) and (3,2).
* No novelty or statement-fidelity claim is made beyond the items listed in
  `TASK.md`.

## Negative controls

Each control was run normally and under `python -O`. Every run exits 1 and
prints `RESULT: fails`, with no traceback.

| control | failing item(s) | message |
| --- | --- | --- |
| drift-sign | R05 | H-coefficients residual nonzero |
| q-plus-z | G07 | r_t - Delta r residual nonzero |
| drop-pv3 | G06 | v equation residual nonzero |
| L-equals-k | B01, B05 | e != a - d + d/k; nu - 1 - (L - a/2) != (a-d)/2 |
| a-equals-2 | B01, B04 | 0 < e < 1 fails (witness k = 6, q = 12); no positive (a-2)(q-1) term |
| q-eleven | C03 | 2 < d < 5/2 is false at q = 11 |

Exit statuses: 1 for every control, with `python` and with `python -O`. The
normal run exits 0 with `python` and with `python -O`.

## Disagreements with the tex

None found.

# Independent checker task: family 359, metric, curvature and pinching algebra

You are writing an independent verification program. Work only in this
directory. Read only the three TeX files in `tex/` (sections 07, 08, 09 of
"A negatively pinched Kahler threefold without bounded holomorphic
coordinates", openai/math commit fd4aeeb, `build/sections/`) and this file.
Do not look for, or read, any other checker or any file outside this
directory.

Write `independent_check.py`. Run it with

    uv run --no-project --python 3.13 --with sympy==1.14.0 python independent_check.py

Rules:

- Exact arithmetic only. Identities must reduce to exactly 0 (`expand`,
  `cancel`, `together`, polynomial reduction). Numbers are integers or
  rationals. Inequalities need an exact certificate: an identity
  "difference = expression whose sign is evident on the stated region" (a
  sum of squares, or a product/quotient of factors with known signs, which
  you then check factor by factor). No floating-point verdicts.
- No `assert` in verification logic (python -O must behave the same). Use
  explicit `if not ...: fail(...)`.
- Exit 0 only if every item holds and the summary hash is printed; exit 1
  otherwise (print `RESULT: fails`).
- Support `--negative-control NAME` for the controls at the end. Under a
  control the program must print `RESULT: fails` and exit 1 (no traceback).
- Keep the runtime under about 2 minutes.

## Method requirement (independence)

The other implementation computes the derivatives of the Kahler potential
by expanding a truncated Taylor series F(s0 + delta) = sum F_k delta^k / k!
with the table values F_k substituted, uses Wirtinger symbols (z, zbar
treated as independent) and complex sympy expressions with real symbols
for the Gram and Xi items. Use different methods:

- Tensor items (C02-C06, C09): do NOT substitute the F_k table. Write the
  potential as K = lam * psi(z) - log(1 - t0 * exp(V + Vbar + phit(z, zbar)))
  with t0 a positive symbol (t0 = e^{s0}, so x = t0/(1 - t0)), differentiate
  it directly (Wirtinger symbols are fine here) and evaluate at the origin;
  only afterwards express the results in x (t0 = x/(1+x)). Here V = v - v0 is
  the shifted log-fiber coordinate.
- Gram, Xi, S-contraction and model items (C10-C16, P01, P03, P04, P07):
  represent each complex vector by its real and imaginary parts as real
  vectors and each Hermitian form P by real matrices (P = S + i W, S real
  symmetric, W real antisymmetric), and compute Re/Im parts by hand in real
  arithmetic, not with sympy `re`, `im`, `conjugate`.
- One-variable inequalities: certify by exact factorization with sign
  analysis, using your own reasoning.

## Conventions (from the TeX)

- Base dimension two; frame indices 1, 2 (horizontal) and 0 (normalized
  vertical). x = t/(1-t), q = x(1+x), G = lam I + x h, D = (1+2x) h - q h G^{-1} h
  (08:77), V the Hermitian form with only V_{0 0bar} = 1.
- P(u, v) = sum_{a,b} P_{a bbar} u^a conj(v^b) (linear in the first slot).
  a_P = P(u1,u1) P(u2,u2) - (Re P(u1,u2))^2, b_P = Im P(u1,u2),
  m_P = a_{P+V} - a_P - a_V (08:233-240).
- (S_P)_{a bbar c dbar} = P_{a bbar} P_{c dbar} + P_{a dbar} P_{c bbar} (08:54).
- H_T = T_{u1 u1bar u2 u2bar} - Re T_{u1 u2bar u1 u2bar}, where
  T_{u vbar w ybar} = sum T_{a bbar c dbar} u^a conj(v^b) w^c conj(y^d)
  (08:247-249). Xi^{a bbar} = u1^a conj(u2^b) - u2^a conj(u1^b) (08:264).
- Curvature: R_{a bbar c dbar} = -K_{a c bbar dbar} + g^{p ebar} K_{a c ebar} K_{p bbar dbar}
  (08:60-63) with sum_p g^{p ebar} g_{p jbar} = delta_{ej} (08:67-70);
  g_{a bbar} = K_{a bbar}.
- Gauge (08:24-37): in centered coordinates s = V + Vbar + const + phit,
  phit(0) = 0, phit has no first derivatives and no pure (2,0) or (0,2)
  second derivatives at 0, phit_{i jbar}(0) = h_{i jbar}. Its (2,1), (1,2)
  and (2,2) jets are A_{ik jbar} = h_{i jbar,k}, Abar_{i jbar lbar} =
  h_{i jbar, lbar} and B_{ik jbar lbar} = h_{i jbar,k lbar} (08:121-122).
  Include also generic pure third-order terms (z^3 and zbar^3) in phit,
  since the TeX says their vanishing is not needed (08:154). Treat all jet
  coefficients and h entries as independent symbols (no reality
  constraint), with only the symmetries that partial derivatives have.
  psi = -log(1 - |z|^2) at the center (08:14, 08:114-117).

## Items (ID, file:line, what to verify)

Metric (section 07):

- M01 (07:44-48) The complex Hessian of K = lam psi - log(1 - e^phi |w|^2),
  phi a generic function of (z, zbar), equals G + e^phi/(1-t)^2 theta (x) thetabar with
  t = e^phi |w|^2, theta = dw + w dphi (the (1,0) part), G = lam I + x h,
  h = complex Hessian of phi. (Wirtinger symbols allowed; phi generic.)
- M02 (07:67-73) q = x(1+x) = t/(1-t)^2, ds = theta/w, and the log form
  hatg = lam I + x h + q ds (x) dsbar agrees with M01.
- M03 (07:59-62) at w = 0 the metric is lam I + e^phi dw (x) dwbar, mixed blocks 0.
- M04 (07:89-99) d[-log(1-t)] = e^phi wbar/(1-t) theta, and its squared
  hatg^{-1} norm is t.
- M05 (07:101-103) |dpsi|^2 in the inverse of the complex Hessian I of
  psi = -log(1-|z|^2) on C^2 equals |z|^2.
- M06 (07:79-87) For g = 2 Re hatg on C^n and real f,
  |grad f|_g^2 = 2 |df^{(1,0)}|^2_{hatg^{-1}}; check for n = 1 and n = 2 with
  a generic Hermitian hatg (symbolic entries) and generic real gradient.

Curvature (section 08):

- C01 (08:109-112) F(s) = -log(1 - e^s): F' = x, F'' = q, F''' = q(1+2x),
  F'''' = q(1+6x+6x^2).
- C02 (08:114-117) at z = 0, psi has Hessian I, vanishing (2,1) derivatives
  and (2,2) derivatives (S_I).
- C03 (08:126-132, 08:149-151) third derivatives of K = lam psi + F(s) at
  the point (unnormalized coordinates z1, z2, V): K_{ik jbar} = x A_{ik jbar},
  K_{iV jbar} = q h_{i jbar}, K_{VV Vbar} = q(1+2x), and K_{ik Vbar} =
  K_{VV jbar} = 0 (all other (2,1) types are images under symmetry).
- C04 (08:133-144, 08:151-153) fourth (2,2) derivatives:
  K_{ik jbar lbar} = lam (S_I) + x B + q (S_h), K_{ik jbar Vbar} = q A,
  K_{iV jbar Vbar} = q(1+2x) h, K_{VV Vbar Vbar} = q(1+6x+6x^2),
  K_{ik Vbar Vbar} = 0, and the four-index derivatives with one horizontal
  and three vertical indices vanish.
- C05 (08:170-174) -q(1+6x+6x^2) + q(1+2x)^2 = -2 q^2.
- C06 (08:160-169) normalized frame (vertical normalized by q^{-1/2}):
  R_{i jbar 0 0bar} = -(1+2x) h + q (h G^{-1} h) = -D, R_{i 0bar k 0bar} = 0,
  R_{i 0bar 0 0bar} = 0, R_{0 0bar 0 0bar} = -2 (computed from the
  curvature formula, not from the tensor identity).
- C07 (08:86-90) the four-horizontal components equal
  -lam S_I - q S_h + T_4 with (T_4)_{i jbar k lbar} = -x B_{ik jbar lbar}
  + x^2 G^{p ebar} A_{ik ebar} Abar_{p jbar lbar}.
- C08 (08:91-94) the components with three horizontal indices: the type
  i jbar k 0bar equals (T_3) = sqrt(q) (-A_{ik jbar} + x G^{p ebar} A_{ik ebar} h_{p jbar}),
  and the conjugate type a bbar 0 dbar equals
  sqrt(q)(-Abar_{a bbar dbar} + x G^{p ebar} h_{a ebar} Abar_{p bbar dbar}).
  (Use a symbol for sqrt(q) with its square reduced to q.)
- C09 (08:80) all 81 normalized components of R equal those of
  -lam S_I - q S_h - S_V - (S_{D+V} - S_D - S_V) + T_4 + T_3.
- C10 (08:192-199, 08:103) on an eigendirection of h with eigenvalue d,
  D/h = 1 + 2x - x(1+x) d/(lam + x d); the subtracted fraction is >= 0 and
  x minus it equals x (lam - d)/(lam + x d), so (1+x) h <= D <= (1+2x) h when
  lam >= d >= 0, x >= 0. Also the matrix identities (generic 2x2 h)
  D - (1+x) h = x h G^{-1} (lam I - h) and (1+2x) h - D = q h G^{-1} h.
- C11 (08:181-184) x/c - x^2/(lam + c x) = lam x / (c (lam + c x)) >= 0, and
  1/(lam + c x) is the largest eigenvalue of G^{-1} when h >= c I (state the
  identity check; the norm statement follows).
- C12 (08:269-272) H_T = -(1/2) T_{a bbar c dbar} Xi^{a bbar} Xi^{c dbar} for every tensor on
  C^3 with T_{a bbar c dbar} = T_{c bbar a dbar} = T_{a dbar c bbar} and
  conj(T_{a bbar c dbar}) = T_{b abar d cbar} (generic such tensor, generic u1, u2).
- C13 (08:274-275, 08:297-303) for generic Hermitian P on C^3,
  H_{S_P} = P(u1,u1)P(u2,u2) + |c_P|^2 - 2 Re(c_P^2) = a_P + 3 b_P^2,
  c_P = P(u1,u2).
- C14 (08:313-314, 08:326-329) a_V = b_V^2, and a_P - b_P^2 =
  P(u1,u1)P(u2,u2) - |P(u1,u2)|^2 (so a_P >= b_P^2 by Cauchy-Schwarz).
- C15 (08:330-346) with A, B the real Gram matrices of Re P and Re V:
  a_P = det A, a_V = det B, m_P = tr(adj(A) B) for horizontal P; and for
  real symmetric 2x2 C, (tr C)^2 - 4 det C = (C11 - C22)^2 + 4 C12^2, and
  det(A) tr(A^{-1} B) = tr(adj(A) B).
- C16 (08:359-372) ||Xi_HH||^2 = 2(a_I + b_I^2), ||Xi_{H 0bar}||^2 =
  m_I + 2 b_I b_V, ||Xi_mix||^2 = 2(m_I + 2 b_I b_V) (Xi_mix = both mixed
  blocks), and a_I - b_I^2 equals the Lagrange sum of squares
  |u1_1 u2_2 - u1_2 u2_1|^2 of the horizontal parts.
- C17 (08:400-403) H_{S_V} = 4 a_V and H_{S_{D+V} - S_D - S_V} = m_D + 6 b_D b_V
  for generic horizontal Hermitian D.
- C18 (08:405-412) H of -lam S_I - q S_h - S_V - (S_{D+V} - S_D - S_V) equals
  -(lam(a_I + 3b_I^2) + q(a_h + 3b_h^2) + 4a_V + m_D + 6 b_D b_V)
  (generic horizontal h, D).
- C19 (08:202-226) zero section: with W = e^{P(z)+a} w and the gauged
  weight, the potential is lam psi - log(1 - e^{phit} |W|^2), phit as in the
  gauge with all its jets (h, A, Abar, B, pure cubic terms). At the origin
  the metric is diag(lam I, 1) and R_{i jbar k lbar} = -lam (S_I),
  R_{i jbar 0 0bar} = -h_{i jbar}, R_{0 0bar 0 0bar} = -2, all other types 0.
- C20 (08:306-310) the disk metric g = 2 Re(dw dwbar/(1-|w|^2)^2) has
  Gaussian curvature -2 (compute it from the real conformal factor), and the
  normalized complex component -2 with u2 = i u1 in H_R/(2 a) also gives -2.

Pinching (section 09):

- P01 (09:20-27) h = I, E = 2I, u1 = (e1, 1), u2 = (i e1, -i): the four terms
  a_h + 3b_h^2, 4 a_V, m_E, 6 b_E b_V equal 4, 4, 4, -12, their sum is 0, and
  Xi_mix = 0.
- P02 (09:82-86) ((2-beta)(1+tau) - (1-tau))/2 = (1+3tau)/2 - beta(1+tau)/2.
- P03 (09:91-95) 1 + 3tau^2 - ((1+3tau)/2)^2 = (3/4)(1-tau)^2, zero on
  0 <= tau <= 1 only at tau = 1.
- P04 (09:73-80) for u, v with Re h(u,u) = Re h(v,v) = 1 and
  Re h(u,v) = 0 (h generic Hermitian on C^2; impose the constraints by
  exact elimination or by a parametrization), |u + i v|_h^2 = 2 + 2 b_h and
  |u - i v|_h^2 = 2 - 2 b_h; for every u, v and Hermitian E,
  |u + i v|_E^2 - |u - i v|_E^2 = 4 b_E(u, v).
- P05 (09:75-76, 09:154-156) under a real change of basis (u1, u2) ->
  (p u1 + r u2, s u1 + w u2): a_P scales by (p w - r s)^2, b_P and Xi by
  (p w - r s).
- P06 (09:98-113) the square completion: with A, U > 0, 0 <= tau,
  s = sqrt(A) sqrt(1+3tau^2), B <= sqrt(A)(sqrt(1+3tau^2) - beta(1+tau)/2):
  A + 3tau^2 A + 4U - 4 sqrt(U) sqrt(A)(sqrt(1+3tau^2) - beta(1+tau)/2)
  = (s - 2 sqrt(U))^2 + 2 beta (1+tau) sqrt(A U) (exact identity in
  symbols for the square roots), and the step m_E + 6 b_E b_V >=
  2|b_E| sqrt(U) - 6|b_E| sqrt(U) = -4|b_E| sqrt(U) (using |b_V| = sqrt(U)).
- P07 (09:115-121) A + 3b_h^2 + 4U - 4 B sqrt(U) = (s - 2 sqrt(U))^2 + 4 sqrt(U)(s - B)
  with s^2 = A + 3 b_h^2.
- P08 (09:135-153) equality configuration: h generic Hermitian positive on
  C^2, E = 2h, horizontal projections u_H, sigma i u_H, vertical
  projections y, -sigma i y with |y|^2 = h(u_H, u_H) (sigma = 1 and -1):
  P_h(E) = 0, a_h = a_V > 0, |b_h| = sqrt(a_h), b_E b_V < 0, both mixed
  blocks of Xi vanish. Also: with the same orientation (y, +sigma i y)
  P_h(E) > 0 and Xi_mix != 0.
- P09 (09:216-224) the absorption certificates: for K >= 0,
  2 a_V + (K^2/8) a_I - K sqrt(a_I a_V) = 2 (sqrt(a_V) - (K/4) sqrt(a_I))^2,
  and (c/2)(1+x) m_I + K^2 x a_I/(2c) - K sqrt(q) sqrt(a_I m_I) is a square
  divided by 2c(1+x) (using q/(1+x) = x).
- P10 (09:261-266) E/h = (1+2x)/sqrt(q) - sqrt(q) d/(lam + x d) for E = D/sqrt(q).
- P11 (09:268-270) (1+2x)/sqrt(q) = sqrt(4 + 1/q), i.e. (1+2x)^2 = 4q + 1.
- P12 (09:269) sqrt(4 + 1/q) <= 2 + C1/x^2 with the explicit C1 = 1/4 for
  x > 0 (the TeX does not name C1; check (2 + 1/(4x^2))^2 - (4 + 1/q) >= 0).
- P13 (09:269-273) for c <= d, lam > 0, x >= 0:
  sqrt(q) d/(lam + x d) >= c1 x/(lam + x) with the explicit c1 = min(c, 1)
  (use sqrt(q) >= x and monotonicity in d).
- P14 (09:333-342) for x >= 1 (write x = y^2, y >= 1): if lam >= y^3 then
  lam/q >= y^3/(2 y^4) = 1/(2y); if lam <= y^3 then
  x/(lam + x) >= 1/(y + 1) >= 1/(2y).
- P15 (09:398-403) G/sqrt(q) - h = (lam/sqrt q) I + (x/sqrt(q) - 1) h, and
  |x/sqrt(q) - 1| <= 1/(2x) for x > 0; also x/q = 1/(1+x) (09:255).
- P16 (09:405-415) D = x h + lam (1+x) h G^{-1} (generic 2x2 h) and the
  D-limit identity D/sqrt(q) - h = (x/sqrt q - 1) h + lam(1+x)/sqrt(q) h G^{-1}.
- P17 (09:426-430) for the limit metric P = h + V and tensor -S_P,
  H/(2 a_P) = -(1/2)(1 + 3 b_P^2/a_P); with 0 <= b_P^2 <= a_P this lies in
  [-2, -1/2], both endpoints attained (give attaining pairs for h = I).
- P18 (09:439-442) [-2, -1/2] lies inside [-3, -1/4] with margins
  -2 - (-3) = 1 and -1/4 - (-1/2) = 1/4, both > 0.

## Canonical summary

Print exactly these lines, each followed by `\n`:

    family359 canonical summary v1
    source_commit fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb
    M01 <verdict>
    ... (one line per item, in the order M01-M06, C01-C20, P01-P18)
    value F3_over_q <coefficients of F'''/q in x, ascending>
    value F4_over_q <coefficients of F''''/q in x, ascending>
    value R0000 <normalized R_{0 0bar 0 0bar} from C06>
    value zero_section_R0000 <from C19>
    value disk_curvature <C20>
    value model_terms <the four P01 terms>
    value tensor_components <number of components compared in C09>
    value C1 <P12>
    value limit_K_range <low> <high>
    value pinch_margins <m1> <m2>
    end

Verdicts are `holds` or `fails`. Rationals are printed as `p/q` or `p`,
separated by single spaces (for example `value F4_over_q 1 6 6`). Then
print `summary_sha256 = <sha256 hex of those lines>`, then
`# negative control: <name or None>`, then `RESULT: holds` or
`RESULT: fails`. Under a control, also print `# not holding: <IDs>` before
the RESULT line. Values that cannot be computed print as `missing`. No
timestamps or runtimes on stdout.

## Negative controls

- `fourth-derivative-5x`: use F'''' = q(1+5x+6x^2) wherever the table value
  enters (C01 must fail; in C04, C05, C06, C09 compare the computed values
  against the mutated table where they use it).
  For your direct-differentiation method this means: the printed claims
  are replaced by the mutated ones and compared with what you compute.
- `gauge-pure-second`: give phit generic pure second-order terms
  (1/2) sum p_{ik} z_i z_k + conjugate type (1/2) sum pbar_{jl} zbar_j zbar_l
  at the point (violating 08:34). C09 must fail.
- `D-coefficient-x`: define D = (1+2x) h - x h G^{-1} h (x instead of q)
  everywhere D enters. C09 must fail.
- `E-equals-3h`: use E = 3I in P01 and E = 3h in P08. P01 and P08 must fail.
- `vertical-same-orientation`: use u2 = (i e1, +i) in P01 and the vertical
  projections y, +sigma i y as the claimed equality configuration in P08.
  P01 and P08 must fail.

## Output files

`independent_check.py`, `NOTES.md` (method per item, what is and is not
covered, anything that disagrees with the TeX, runtime), and the normal
run's stdout saved as `output.txt`.

When done, report: the summary hash, every verdict, the values, the
runtime, which items each control makes fail (under python and python -O),
and any item where the TeX looked wrong to you (file:line, the exact
corrected statement, a minimal reproducer). If an item as stated here
disagrees with the TeX, follow the TeX, record a `fails` only for a real
discrepancy with the TeX, and explain it in NOTES.md.

## UPDATE 1 (after the first run)

(1) Keep `gauge-pure-second` as is; its required failures are C03 and C04,
and C09 is expected to keep holding (record that in NOTES.md as the
gauge-invariance observation). (2) Add a sixth control `S-contraction-2b`:
replace the printed coefficient 3 in H_{S_P} = a_P + 3 b_P^2 (08:275) by 2 in
every claim that states or uses that formula: C13 (claim a_P + 2 b_P^2), C17
(claim H_{S_V} = 4 a_V unchanged since a_V = b_V^2 gives a_V + 2 a_V = 3 a_V,
so claim 3 a_V; and the mixed term m_D + 4 b_D b_V), C18 (rhs with 2 b^2 in
the lambda and q terms and 3 a_V, 4 b_D b_V), and P17 (K = -(1/2)(1 + 2
b^2/a), range [-3/2, -1/2]; the endpoint and range values are then whatever
you compute from the actual tensor, which will disagree with the mutated
claim). Do NOT change the definition of P_h(E) at 09:39. Required failure:
C13. Rerun normal plus all six controls under python and python -O, update
output.txt and NOTES.md, and report the summary hash and each control's
failing items. Same rules as before: stay inside independent/, do not read
other files, do not commit.

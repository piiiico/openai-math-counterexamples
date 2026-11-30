# Independent checker task: family 053 scalar chain

You are writing an independent verification program. Work only in this
directory. Read only the two `.tex` files here (sections 05 and 06 of the
paper "A high-arity counterexample to Pixton completeness in Chow",
openai/math commit fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb) and this file.
Do not look for, or read, any other checker or any file outside this
directory.

Write `independent_check.py` and a short `NOTES.md` (method, and any item
where your verdict is not `holds`, with the exact reason). Run it with

    uv run --no-project --python 3.13 --with sympy==1.14.0 python independent_check.py

Rules:

- Exact arithmetic only: symbolic identities must reduce to exactly 0 with
  sympy (`expand`, `cancel`, `together`, series coefficients); numbers are
  Python integers or `fractions.Fraction`; no floating-point verdicts.
- No `assert` in verification logic (the program must behave identically
  under `python -O`). Use explicit `if not ...: fail(...)`.
- Exit status 0 if every item gets its expected verdict and the canonical
  summary is printed; exit 1 on any failure (print `RESULT: fails`).
- Support `--negative-control NAME` for the controls listed at the end. Each
  control mutates one input; the affected check must then fail, and the
  program must print the canonical lines it reaches, then `RESULT: fails`,
  and exit 1 (never a traceback).
- Keep the run under about a minute. Sympy power series are far too slow at
  the sizes in items H13-H14; use exact integer or Fraction power series
  there.

## Method requirement (independence)

The other implementation works with exact Fraction/integer power series:
truncated series products, the J. C. P. Miller recurrence for powers of a
series, a first-order recurrence for (1+2q)^t (1+4q)^E, expansion of the
residue at v = 1 in the local variable v - 1, monomial-basis checks of the
linear identities, and grid evaluation for the polynomial identities. Use
different routes wherever you can, for example:

- sympy with fully symbolic parameters (symbolic d, s_K, t, h, d_1, I, and
  a generic F with symbolic coefficients) for the general identities;
- Lagrange inversion done by sympy series reversion or by solving
  w(1+w) = Q symbolically, rather than a coefficient recurrence;
- closed binomial sums (generalized binomial coefficients) for the
  residues, and the residue at v = 1 computed from the v = 0 side or by
  partial fractions only as a cross-check, not as the primary value.

## Conventions

Parameters: chi = (b-1)^2, s_K = 8 chi, d = 3,
t = t_0 = chi + d(d-1) s_K/2 - 1, nu = t_0 - 1, N = nu + d s_K (05:21-22,
05:93, 05:736-737, 06:9-11). A_0 = K, D = dK, B = -A_0 - D, K^2 = s_K.
w_0(1+w_0) = q with w_0(0) = 0; script D = q d/dq.
E = d(d+1) s_K/4 - 3t/2. Where the paper's formulas make sense for general
d, s_K, chi, treat them as functions of those integers (chi need not be a
square for the residue items).

The scalar a(chi) is defined, for this task, by the pre-change-of-variables
form that 06:491-498 derives from eq:scalar-coefficient,
eq:first-c-coefficient and eq:unmarked-theta:

    a(chi) = (1/(6^t t!)) [q^N] (script-D^2 w_0)^t (1+w_0)^(d s_K) (1+2 w_0)^(d(d+1) s_K/2).

Compute it from the series of w_0 directly (not from the closed form of
script-D^2 w_0, and not from the residue).

Res_0(chi) = [v^(27chi-5)] (1+v^2)^(25chi-1) (1-v)^(-24chi) (06:529-530).
Res_1(chi) = Res_{v=1} (1+v^2)^t v^(2E+1) (v-1)^(-d s_K) dv (06:514), and
Res_inf(chi) = -(Res_0 + Res_1).

Chi sets: SERIES = {1,...,30} union {36, 49} (H13, H14, a(chi));
SIGN = {1,...,200} (H16-H19).

## Items

`<verdict>` is `holds` if the statement as printed in the tex (with the
reading given here) is exactly true, `corrected` if it is true only after a
change you describe in NOTES.md, `fails` if false. Decide it yourself.

- P01 (05:21-22) with s_K = 8chi, d = 3: t_0 = chi + d(d-1)s_K/2 - 1 = 25chi - 1.
- P02 (05:93, 05:736, 06:9) N = nu + d s_K with nu = t_0 - 1 equals
  t - 1 + d s_K, so N - t = d s_K - 1.
- P03 (05:737) Riemann-Roch arithmetic only: chi + D(D-K)/2 - 1 with D = dK,
  K^2 = s_K equals chi + d(d-1)s_K/2 - 1 = t_0.
- H01 (06:326-331) literal reading: at position i of the ordered cover, with
  tautological roots M_i - delta_i (06:321-324), e_a(E) = product of
  (root + a), and all products of two line classes at the same position
  zero, the position-i factor of the low ratio
  e_1(((K+A_0)^[r])^v) / ( e_1(((K-B)^[r])^v) e_{-1}((-B)^[r]) ) (the x = 0
  r-side of eq:moving-ratio, 06:56-66, WITHOUT the restriction sign of
  06:296) equals 1/(1 + delta_i - (A_0+2D)_i) as printed at 06:330.
- H02 (06:296, 06:313-318) eq:curve-one-body including signs: the restriction
  sign (-1)^(r+s) of 06:296 times the x = 0 one-body factors of
  eq:moving-ratio equals c_{-1}((A_0+2D)^[r])^(-1) (-1)^s c_{+1}(B^[s])^(-1),
  with c_a(E) = sum_j a^j c_j(E).
- H03 (06:339-346) the weight-one Euler class of the K-class
  e^{x'}(1-e^{-x'})(1-e^{-y'}) is (1+x')(1-y')/(1+x'-y').
- H04 (06:363-366, 06:373-381) the Chern character
  d_1+1-h+(r-d_1-1+h+theta) exp(-x') (theta a degree-one class) has rank r
  and total Chern class c_a = (1-a x')^(r-d_1-1+h) exp(a theta/(1-a x')).
- H05 (06:387-398) eq:curve-integration: using the rule of 06:368, the
  integral over the r-th symmetric power of a genus-h_1 curve of
  f(x') c_{-1}(line^[r])^(-1), line of degree d_1, equals
  [(x')^r] f(x') (1+x')^(d_1+1-2h_1-r) (1+2x')^(h_1) for every power series f.
- H06 (06:399-406) the high-curve analogue: the integral over the s-th
  symmetric power of a genus-h_2 curve of g(y') (-1)^s c_{+1}(line^[s])^(-1),
  line of degree d_2, equals [y^s] g(-y) (1+y)^(d_2+1-2h_2-s) (1+2y)^(h_2);
  hence the cross factor and incidence exponential take the forms printed at
  06:403 and 06:406.
- H07 (06:408-419) eq:lagrange-hilbert for a generic power series F, and the
  geometric-series step of its proof.
- H08 (06:420-430) eq:theta-curves: with Q = q exp(pu), the double sum over
  r, s of Q^(r+s) times the two curve integrations (H05, H06) of the cross
  factor ((1+x')(1+y')/(1+x'+y'))^(2I) and exp(p tau (ZL x' - ZH y')) equals
  the exponential of the right side of 06:424-428.
- H09 (06:444-446) [u^2 tau] M_3(H) = 3 ZH for z = u + tau Z on a surface.
- H10 (06:453-458) the coefficient of p^3 u^2 tau (ZH) in the last term of
  eq:theta-curves is -script-D^2 w_0/2, and comparing with c_H M_3(H) p^3/3!
  gives c_H = -script-D^2 w_0.
- H11 (06:459-467) eq:first-c-coefficient: script-D^2 w_0 =
  q(1+2q)/(1+4q)^(3/2), and [x]c(q,x,x) = -c_H given eq:shift-derivative and
  eq:zero-unshifted-c (treat those two as inputs).
- H12 (06:469-486) eq:unmarked-theta: the p = 0 part of eq:theta-curves at
  L = K, H = K - D has exponents d s_K and d(d+1)s_K/2, for general d, s_K.
- H13 (06:491-507) eq:scalar-final-series: [p^(3t)] exp(c p^3/3!) =
  c^t/(6^t t!); with c = x c_1 + O(x^2), [x^t] c^t G(x) = c_1^t G(0); and
  a(chi) equals (1/(6^t t!)) [q^(d s_K - 1)] (1+w_0)^(d s_K) (1+2q)^t (1+4q)^E
  with E as printed (symbolically, and exactly for chi in SERIES).
- H14 (06:509-515) eq:scalar-residue: with v = 1 + 2 w_0,
  q = (v^2-1)/4, the coefficient in H13 equals 2^(d s_K - t - 1) Res_1(chi)
  (symbolically, and exactly for chi in SERIES).
- H15 (06:516-521) d s_K = 24chi, t = 25chi - 1, E = (3-27chi)/2, and
  chi = (b-1)^2 >= 16 under b >= 5 (05:31).
- H16 (06:523-526) for chi >= 16 the differential has finite poles only at
  0 and 1, its rational coefficient has degree 2 - chi <= -14 at infinity,
  and Res_inf = 0 (check Res_inf = 0 exactly for every chi in SIGN with
  chi >= 16).
- H17 (06:527-531) Res_{v=0} of the differential of 06:514 equals Res_0(chi)
  (exactly for chi in SIGN).
- H18 (06:532-534) Res_0(chi) > 0 (exactly for chi in SIGN; and give the
  all-chi argument in NOTES.md).
- H19 (06:535-538) Res_1 = -Res_0 != 0 and both prefactors are nonzero, so
  a(chi) != 0 (exactly for chi in SERIES with chi >= 16, using H13-H14).
- H20 (06:540-545) a T^(t_0) = 0 with a a nonzero rational implies
  T^(t_0) = 0 (logic only).

## Canonical output

Print exactly this canonical summary to stdout (one line each, in this
order, `\n` line endings, nothing else on stdout except optional lines
starting with `# `, which are excluded from the canonical text):

    family053 canonical summary v1
    source_commit fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb
    <ID> <verdict>          (one line per ID above, in the listed order)
    value res0_sha256 <hex>
    value a_sha256 <hex>
    value res_inf_nonzero_chi <comma-separated chi in SIGN with Res_inf != 0, increasing, or none>
    value a_negative_count <number of chi in SERIES with a(chi) < 0>
    value a_positive_count <number of chi in SERIES with a(chi) > 0>
    value two_power_exponent_chi16 <the integer d s_K - t - 1 at chi = 16>
    end

then a final line `summary_sha256 = <sha256 hex of the canonical text>`
where the canonical text is all the lines from `family053 canonical summary
v1` through `end`, each followed by `\n`; then `RESULT: holds`.

`res0_sha256` is the SHA-256 of the UTF-8 text made of the decimal integers
Res_0(chi) for chi = 1, ..., 200, each followed by `\n`. `a_sha256` is the
SHA-256 of the UTF-8 text made of the lines `<chi> <a(chi)>` for chi in
SERIES in increasing order, with a(chi) written as `p/q` in lowest terms
(q > 0, and `p/1` for integers), each line followed by `\n`.

## Negative controls

Each must make at least one item fail, print `RESULT: fails` and exit 1:

- `d-two`: use d = 2 in the parameter formulas of 05:21-22 (P01 compares
  with the printed 25chi - 1).
- `E-sign`: replace E by -E in eq:scalar-final-series.
- `drop-1p2q`: drop the factor (1+2q)^t in eq:scalar-final-series.
- `N-plus-one`: use N = t + d s_K.
- `lagrange-no-jacobian`: replace the right side of eq:lagrange-hilbert by
  F(w).
- `genus-exponent`: replace (1+x')^(d_1+1-2h_1-r) by (1+x')^(d_1+1-h_1-r)
  in eq:curve-integration.

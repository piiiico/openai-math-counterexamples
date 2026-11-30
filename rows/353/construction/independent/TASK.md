# Independent checker task: family 353, the dimension-ten construction core

You are writing an independent verification program. Work only in this
directory. Read only `main.tex` here (the paper "A Smooth Nonquadratic Entire
Affine Maximal Graph in Dimension Ten", openai/math commit fd4aeeb, file
`build/source/main.tex`, 481 lines) and this file. Do not look for, or read,
any other checker or any file outside this directory.

Write `independent_check.py`. Run it with

    uv run --no-project --python 3.13 --with sympy==1.14.0 python independent_check.py

(you may add `--with symengine==0.14.1` and use it as a second CAS for part
of the work; say so in NOTES.md). Rules:

- Exact arithmetic only. Symbolic identities must reduce to exactly 0
  (`sympy.cancel`, `together`, `expand`, `powsimp` on positive symbols, or
  polynomial reduction). Numbers are integers or `fractions.Fraction` /
  `sympy.Rational`. Inequalities need an exact certificate (an identity
  "expression = nonnegative combination of factors whose signs are known on
  the region", exact real-root isolation or a Sturm count). No floating-point
  verdicts anywhere.
- No `assert` in verification logic (the program must behave identically
  under `python -O`). Use explicit `if not ...: fail(...)`.
- Exit status 0 if every item gets the verdict `holds` and the canonical
  summary is printed; exit 1 otherwise (print `RESULT: fails`).
- Support `--negative-control NAME` for the controls listed at the end. Each
  control mutates one hypothesis; the affected item must fail; the program
  must print `RESULT: fails` and exit 1 (not a traceback).
- Keep the runtime under about 2 minutes.

## Method requirement (independence)

The other implementation differentiates sympy `Function` objects in standard
coordinates and substitutes jets afterwards. Use different methods:

- Section 2 identities (R01-R10): represent F and P near a base point by
  their generic second-order Taylor polynomials with symbolic coefficients
  (F0, F_i, F_ij symmetric; P0, P_i, P_ij), differentiate those, and evaluate
  at the base point. Treat t as a symbol. Deal with the square root
  u = sqrt(F^2 + t^2) by an exact device of your choice (for example the
  rational parametrization t = F0 (s^2 - 1)/(2 s), u = F0 (s^2 + 1)/(2 s) for
  s > 0, applied after differentiation), and say which in NOTES.md. Do this
  for m = 1, 2, 3.
- Radial and autonomous identities (Q, T items): treat the state
  (r, F, y, P, Z) with Z = P' as independent positive symbols (Z negative or
  symbolic), define the vector field X = d/dr from the radial system
  eq. (radial) for symbolic m, gamma, k, and apply the derivation r X to the
  ratios A, B, C, D. Do not use sympy `Function`.
- Box items (B, G, X): use `fractions.Fraction` and your own small exact
  polynomial representation (dicts of monomials, or sympy `Poly` over QQ),
  not the symbolic-expression simplifier.

## Conventions

Line numbers refer to `main.tex`. In section 2, m >= 1 is general,
k = m + 2, gamma = (m+3)/(m+2) (lines 117-118), n = m + 1, H = D_x^2 F,
zeta = t/F, h(zeta) = (1 + zeta^2)^(k/2), w = (det D^2 u)^(-(n+1)/(n+2))
(line 42). From line 211 on, m = 9, k = 11, gamma = 12/11. The vector field
is V = (V1, V2, V3) = right-hand side of eq. (autonomous) (lines 331-337) in
the coordinates (A, B, D). The box is [0, 9/2] x [0, 7/2] x [0, 33/7] and
a* = (9/2, 7/2, 33/7). A "general-m system" means the three equations at
line 350-351 for A, B and line 359 for D, with k = m + 2 and
gamma = (m+3)/(m+2).

## Items and canonical output

Verify each item and print exactly this canonical summary to stdout (one
line each, in this order, `\n` line endings, nothing else on stdout except
optional lines starting with `# `, which are excluded from the canonical
text):

    family353 canonical summary v1
    source_commit fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb
    <ID> <verdict>          (one line per ID below, in the listed order)
    value corner <a1> <a2> <a3>
    value corner_C <c>
    value face_A <c>
    value face_B <c1> <c2>
    value face_D <c1> <c2>
    value lower_face_D <c>
    value local <q0> <j0> <f_s0> <p_s0>
    value singular_exponents <alpha> <beta>
    value disc_m8 <d>
    value disc_m9 <d>
    value m_min_interior_stationary <int>
    value corner_multiplicity <int>
    end

then a final line `summary_sha256 = <sha256 hex of the canonical text>`,
where the canonical text is all lines above from
`family353 canonical summary v1` through `end`, each followed by `\n`; then
`RESULT: holds` (or `RESULT: fails`).

Rational numbers are printed as `p/q` in lowest terms with q > 0, or as `p`
when q = 1 (so `-11/9`, `33/2`, `0`, `9`).

`<verdict>` is `holds` if the statement as printed (with the reading below)
is exactly true, `corrected` if it is true only after a change you describe
in NOTES.md, `fails` if false. Decide it yourself.

### Section 2: reduction (general m, check m = 1, 2, 3)

- R01 (141-143) eq. (hessian): D^2 u = (F/u) H + (F^2/u^3) (dt - (t/F) dF)^2
  as quadratic forms on R^m x R, for u = sqrt(F^2 + t^2).
- R02 (145-153) with S the matrix whose columns are X_i = e_i + zeta F_i e_t
  (1 <= i <= m) and e_t: det S = 1, and S^T (D^2 u) S is block diagonal with
  blocks (F/u) H and F^2/u^3. (Hence D^2 u > 0 when F > 0 and H > 0.)
- R03 (154-156) eq. (det): det D^2 u = F^(m+2) u^(-(m+3)) det H.
- R04 (157-158) for F, P, det H > 0: det H = F P^(-gamma) iff
  P = (F/det H)^((m+2)/(m+3)) (symbolic m).
- R05 (159-161) eq. (w): if det H = F P^(-gamma) then
  w = (det D^2 u)^(-(m+2)/(m+3)) = P h(zeta), and -(m+2)/(m+3) is the
  exponent -(n+1)/(n+2) of line 42 at n = m+1 (symbolic m).
- R06 (165-167) d zeta(X_i) = 0 and D^2 zeta(X_i, X_j) = -(zeta/F) F_ij.
- R07 (169-172) for w = P(x) h(zeta) with h an arbitrary smooth function:
  D^2 w(X_i, X_j) = h P_ij - (P/F) zeta h' F_ij and w_tt = (P/F^2) h''.
- R08 (174-179) eq. (trace): for w = P h(zeta), h arbitrary,
  (F/u) tr((D^2 u)^(-1) D^2 w) = h tr(H^(-1) D_x^2 P)
  + (P/F)((1 + zeta^2) h'' - m zeta h').
- R09 (180-186) for h = (1+zeta^2)^(k/2) with k, m symbolic:
  (1+zeta^2) h'' - m zeta h' = k (1+zeta^2)^(k/2-1) (1 + (k-1-m) zeta^2), and
  this equals k h identically in zeta iff k = m + 2 (for k != 0).
- R10 (40-42, 57-60, 186-188) with U = adj(D^2 u) = det(D^2 u)(D^2 u)^(-1),
  w = P h(zeta), h = (1+zeta^2)^((m+2)/2): sum_ij U^ij w_ij =
  det(D^2 u) (u/F) h (tr(H^(-1) D_x^2 P) + k P/F); hence the second equation
  of eq. (reduced) gives eq. (affine). Also (n+1)/(n+2) = 11/12 at n = 10
  (line 58).

### Radial reduction and constants

- Q01 (191-200) for radial F(|x|), P(|x|) with y = F', r > 0: D_x^2 F has
  eigenvalue y' on x and y/r on x-perp; det D_x^2 F = y' (y/r)^(m-1);
  tr((D_x^2 F)^(-1) D_x^2 P) = P''/y' + (m-1) P'/y. Check m = 1, 2, 3 and
  m = 9.
- Q02 (201-206) for r, y, y' > 0 and F, P > 0, eq. (reduced) is equivalent to
  eq. (radial) (symbolic m, gamma, k).
- Q03 (211-214) m = 9 gives k = m + 2 = 11 and gamma = (m+3)/(m+2) = 12/11.
- Q04 (307-315) eq. (regular), with G as printed at line 309, is eq. (radial)
  at m = 9 solved for y' and Z' = P''.

### Local solution (values only)

- L01 (232-234, 281-290) with F(r) = f(s), P(r) = p(s), s = r^2/2,
  q = y/r, j = -y^(m-1) P'/(k r^m): the second components of
  eq. (fixed-point), f_s = q and p_s = -k j q^(1-m), agree with these
  definitions; the substitution rho = r v turns eq. (q), eq. (j) into
  eq. (integral); differentiating eq. (integral) gives eq. (radial)
  (symbolic m, gamma, k).
- L02 (291-295, 226-227) at f = p = 1 at s = 0: q(0) = 1, j(0) = 1/m,
  f_s(0) = 1, p_s(0) = -k/m = -11/9; and the Hessian at 0 of x -> g(|x|^2/2)
  is g'(0) I, so D^2 F(0) = I, D^2 P(0) = -(11/9) I (check m = 1, 2, 3, 9).

### Lemma autonomous

- T01 (342-346) A = r y/F > 0, B = r y'/y > 0 when F, y, y' > 0, r > 0, and
  B = r^m F P^(-gamma)/y^m under eq. (radial).
- T02 (347-351) Adot = A(1 + B - A) and Bdot = B(m + A + gamma C - m B),
  dot = d/d log r, symbolic m, gamma, k.
- T03 (352-356) Cdot = C + C^2 - r^2 P''/P, AB = r^(m+1) P^(-gamma)/y^(m-1),
  and Cdot = C(1 + C - (m-1) B) + k A B under eq. (radial).
- T04 (357-359) Ddot = (k - D) A - (m-1) D + B D (1 + (1-gamma) D) for
  D = C/B.
- T05 (331-337, 361) substituting m = 9, k = 11, gamma = 12/11 into T02, T04
  gives eq. (autonomous) exactly (polynomial identity in A, B, D).
- T06 (338-339, 363-368) if f, p are smooth with f(0) = p(0) = 1,
  f_s(0) = 1, p_s(0) = -11/9 (f_ss(0), p_ss(0) arbitrary), then
  F = 1 + O(r^2), y = r + O(r^3), y' = 1 + O(r^2), P' = -(11/9) r + O(r^3),
  and A = r^2 + O(r^4), B = 1 + O(r^2), D = (11/9) r^2 + O(r^4); hence
  (A, B, D) -> (0, 1, 0) and A, D > 0 for small r > 0.

### Profile constants

- S01 (97-98, 371-375) F = r^(9/2) (so F^2 = |x|^9 as in eq. (singular)) has
  A = 9/2, B = 7/2; P = (F/det D_x^2 F)^(11/12) (m = 9) equals a positive
  constant times r^(-33/2), so C = 33/2, D = 33/7; moreover this (F, P)
  satisfies both equations of eq. (radial) (m = 9).

### Lemma box

- B01 (389-390) V(a*) = 0.
- B02 (391-399) the off-diagonal Jacobian entries of V are exactly
  dV1/dB = A, dV1/dD = 0, dV2/dA = B, dV2/dD = (12/11) B^2, dV3/dA = 11 - D,
  dV3/dB = D(1 - D/11), each is >= 0 on the whole box, and 33/7 < 11.
- B03 (400-401) on each upper face the restricted component is <= 0. Show
  the exact affine forms V1|_{A=9/2} = -c (7/2 - B),
  V2|_{B=7/2} = -c1 (9/2 - A) - c2 (33/7 - D),
  V3|_{D=33/7} = -c1 (9/2 - A) - c2 (7/2 - B) with nonnegative rationals c
  (report them as face_A, face_B, face_D).
- B04 (402-403) V1|_{A=0} = 0, V2|_{B=0} = 0, V3|_{D=0} = c A with c >= 0
  (report c as lower_face_D).
- B05 (406-409) for every z in R^3, with Pi the coordinatewise projection
  onto the box, (z - Pi z) . V(Pi z) <= 0 (prove it coordinate by coordinate
  from B03, B04 over the 27 position patterns below / inside / above).
- B06 (423-426) (0, 1, 0) lies in the box and strictly below each upper
  bound, so points with positive coordinates near it lie in the box.

### Proposition global and theorem

- G01 (437-439) on the box, 0 <= C = B D <= 33/2, with equality at a*.
- G02 (441-448) d log F/d log r = A, d log y/d log r = B,
  d log P/d log r = -C; and for 0 <= A <= 9/2, 0 <= B <= 7/2, 0 <= C <= 33/2,
  integrating from r_0 to r < R gives the three printed two-sided bounds
  (check the exponent bookkeeping exactly: e.g. for 0 < r_0 <= r < R,
  1 <= (r/r_0)^(9/2) <= (R/r_0)^(9/2) and (r_0/R)^(33/2) <= (r_0/r)^(33/2) <= 1,
  using the log-derivative bounds).
- G03 (449) |P'(r)| = C P/r <= (33/2) P(r_0)/r_0 for r_0 <= r < R, given
  0 <= C <= 33/2 and P(r) <= P(r_0).
- G04 (458-459) Hessian eigenvalues y' and y/r for r > 0 (from Q01), and
  D^2 F(0) = I (from L02).
- G05 (473-474) u(0, t) = sqrt(1 + t^2) is not the restriction of a
  quadratic polynomial (exhibit a nonzero third t-derivative at a rational
  point, exactly).

### Observation (not a claim of the paper)

- X01 for the general-m system, the stationary points with A != 0 and
  B != 0 have A = 1 + B, and their B-coordinates are the roots of a monic
  quadratic Q_m(B) = B^2 + b_m B + c_m. Compute disc_m = b_m^2 - 4 c_m as a
  rational function of m. Report disc_m8 (m = 8) and disc_m9 (m = 9);
  m_min_interior_stationary = the least integer m >= 1 for which the system
  has a real stationary point with A, B, D all > 0; corner_multiplicity = the
  multiplicity of B = 7/2 as a root of Q_9, and check that the resulting
  point at m = 9 is a*. The verdict of X01 is `holds` if a* is the only
  stationary point of the m = 9 system with A, B, D > 0.

### Values

- corner: a* as found in B01 (a1 a2 a3).
- corner_C: B D at a*.
- face_A, face_B, face_D, lower_face_D: the coefficients of B03, B04.
- local: q(0) j(0) f_s(0) p_s(0) at m = 9, k = 11.
- singular_exponents: alpha, beta with F = r^alpha, P = const r^beta in S01.
- disc_m8, disc_m9, m_min_interior_stationary, corner_multiplicity: X01.

## Negative controls (each must make the program exit 1 with RESULT: fails)

- `k-m-plus-1`: use k = m + 1 instead of m + 2 everywhere k enters (the
  exponent of h, eq. (reduced), eq. (radial), the autonomous system, and
  k = 10 at m = 9). R09 must fail.
- `gamma-inverse`: use gamma = (m+2)/(m+3) instead of (m+3)/(m+2) everywhere.
  R05 must fail.
- `corner-perturbed`: replace the D bound 33/7 of the box and of a* by 34/7.
  B01 and B03 must fail.
- `d-bound-12`: replace the D bound 33/7 of the box by 12 (> 11), keeping the
  A and B bounds; a* = (9/2, 7/2, 12). B02 must fail.
- `m-eight`: take m = 8 (so k = 10, gamma = 11/10) from line 211 on (Q, L,
  T, S, B, G items), keeping the printed box and a*. B01 must fail, and the
  m = 8 system has no real stationary point with A, B, D > 0.

Under a control, print the canonical lines with whatever verdicts result
(values that cannot be computed print as `missing`), then
`# not holding: <IDs>` and `RESULT: fails`.

## Output files

- `independent_check.py`, `NOTES.md` (method, what is and is not covered,
  anything you found that disagrees with the tex, runtime), and the
  program's stdout from a normal run saved as `output.txt`. Print a line
  `# negative control: <name or None>` but no runtime or timestamps on
  stdout (output must be deterministic).

When done, report: the summary hash, the verdict of every item, the values,
runtime, which items each control makes fail, and any item where the tex
looked wrong to you (file:line, your exact corrected statement, minimal
reproducer).

## UPDATE 1 (sent after the first run, following an AI review)

Change two items; the canonical output format is unchanged.

- L01: carry the actual averaging kernels end to end for both averages.
  With f, p arbitrary and s = r^2/2, show that
  r^m q(s)^m = m r^m int_0^1 v^(m-1) f(v^2 s) p(v^2 s)^(-gamma) dv equals
  m int_0^r rho^(m-1) F(rho) P(rho)^(-gamma) d rho, and that
  k r^m j(s) = k r^m int_0^1 v^(m-1) p(v^2 s)^(1-gamma) dv equals
  k int_0^r rho^(m-1) P(rho)^(1-gamma) d rho, where F(rho) = f(rho^2/2),
  P(rho) = p(rho^2/2). Your check must reject the transcription error
  f(s) in place of f(v^2 s) in the first average. Also check that
  differentiating BOTH integral equations gives both equations of
  eq. (radial), and do not derive f_s = q from a q you defined as y/r: take
  f_s = q from eq. (fixed-point) and deduce y = r q.
- B04: the verdict must require the printed value, V3|_{D=0} = 11 A (line
  403), not just c A with c >= 0.

Rerun the normal run and all controls under python and python -O, update
`output.txt` and NOTES.md (method, and the new control lists).

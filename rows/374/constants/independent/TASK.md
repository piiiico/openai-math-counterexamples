# Independent checker task: row 374, constants of "Sharp One-Third Stability of Brenier Maps"

You are writing an independent verification program. Work only in this
directory. Read only the five TeX files here (`sharpness.tex`,
`finite_stability.tex`, `moments.tex`, `gradient.tex`, `cells.tex`; openai/math
commit fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb, directory
`preprints/Sharp-One-Third-Stability-of-Brenier-Maps-September-25-2026/build/source/sections/`)
and this file. Do not look for, or read, any other checker or any file
outside this directory.

Write `independent_check.py` and `NOTES.md` (method, any deviations, any
place you think the TeX is wrong or ambiguous). Run it with

    uv run --no-project --python 3.13 --with-requirements ../requirements.txt python independent_check.py

(`../requirements.txt` pins sympy==1.14.0 and mpmath==1.3.0; you may use
only the standard library and those two).

## Rules

- Exact arithmetic only: integers, `fractions.Fraction`, exact polynomial
  identities, sums of squares, exact algebraic numbers. No floating point
  in any verdict.
- No `assert` in verification logic (must behave the same under
  `python -O`). Use explicit `if not ...: fail(...)`.
- Exit 0 only if every item holds and the printed summary hash equals the
  pinned hash (see "Hash pinning"); otherwise print `RESULT: fails`, exit 1.
  Never a traceback.
- Support `--negative-control NAME` for the controls listed below. Each one
  must make at least one item fail, print `RESULT: fails` and exit 1.
- Runtime under about 1 minute.

## Method requirement (independence)

The other implementation uses sympy symbolic integration and simplification
throughout. Use different methods wherever practical:

- Represent polynomials yourself (dicts from exponent tuples to `Fraction`)
  for the polynomial identities and integrals; integrate polynomials
  termwise with your own antiderivative code. Use sympy, if at all, only
  for a separate cross-check or for algebraic numbers (say which in NOTES.md).
- For the cube family, compute the slice integrals by your own case
  analysis of the maxima (state it in NOTES.md), and confirm each closed
  form also at exact rational sample points by an independent exact
  evaluation (for example exact integration of piecewise-linear functions
  at rational a, t).
- For the 2x2 generalized eigenvalue problem (item E02) use the
  characteristic polynomial computed with your polynomial code.

## Conventions

K = Y = [-1,1]^d, rho uniform, so x1, x2 are independent uniform on [-1,1]
(density 1/2). 0 < a < 1/2, b = a/2 (sharpness.tex:64).
u_a = max{-x1, x1, a}, u~_a = max{-x1, x1, a + b x2}. For the cube,
R = L = sqrt(d) in gradient.tex:101-105 and P_K/|K| = d/2. C_0 = 162.

## Items (in this order; verdict "holds" or "fails")

S01 sharpness.tex:76: a/2 <= a+b x2 <= 3a/2 < 1 for |x2| <= 1, 0<a<1/2, and a+b x2 > 0.
S02 sharpness.tex:124-132: slice probabilities a+bt and (1-a-bt)/2; target masses a and (1-a)/2 (for both mu_a, nu_a), summing to 1; three distinct atoms of positive mass.
S03 sharpness.tex:134-145: matching cost and second-coordinate lower bound both equal a b^2.
S04 sharpness.tex:146-150: W1 = ab = a^2/2.
S05 sharpness.tex:153-158: conditional probability of the symmetric difference is b|t|; rho(A delta B) = b/2.
S06 sharpness.tex:159-166: pointwise |T_mu - T_nu|^2 = 1_{A delta B} + b^2 1_B on every region.
S07 sharpness.tex:167-170: ||T_mu - T_nu||^2 = b/2 + a b^2, computed by direct integration of the pointwise values (not via the formula).
S08 sharpness.tex:174-181: W2 = a^(3/2)/2 and map distance sqrt(a) sqrt(1+a^2)/2.
S09 sharpness.tex:182-188: the ratio equals 2^(alpha-1) sqrt(1+a^2) a^((1-3 alpha)/2) for symbolic alpha > 0.
S10 sharpness.tex:187: the ratio tends to +infinity as a -> 0 for every alpha > 1/3 (exponent (1-3alpha)/2 < 0 exactly when alpha > 1/3, positive prefactor).
S11 (added) At alpha = 1/3, (map / W2^(1/3))^6 = (1+a^2)^3/16, increasing in a, between 1/16 and 125/1024 on (0,1/2]; for alpha < 1/3 the ratio tends to 0. So the family attains exactly the exponent 1/3.
S12 (added) The family satisfies gradient:finite: map^6 <= C_*^6 W2^2 on the cube for every d >= 2; C_*^2 = d^2 (p + q sqrt 2) with rationals p, q.
P01 finite_stability.tex:169: weighted intercept mean a^2 for both potentials.
P02 finite_stability.tex:171-173: max{-x1,x1,a+s b x2} has central mass a and outer masses (1-a)/2 for every s in [0,1].
P03 finite_stability.tex:175-183: E[f^2 | x2=t] = a q^2 + q^3/3 (t >= 0), a q^2 - 2q^3/3 (t < 0), q = b|t|, f = u~_a - u_a.
P04 finite_stability.tex:188-193: the average is a b^2/3 - b^3/24 = 5a^3/64 = (5/16) W2^2.
P05 (added) the potential bound of finite:potentials holds on the family: 5/16 <= (1+sqrt 162)^2 d for d >= 2.
P06 finite_stability.tex:52-57: |(1-t)a+tb|^2 = (1-t)^2|a|^2 + t^2|b|^2 + 2t(1-t) a.b (vectors).
P07 finite_stability.tex:50-51: swapping two coupling pairs changes the cost by 2 (y_i^0-y_j^0).(y_i^1-y_j^1).
P08 finite_stability.tex:76-88 with cells.tex:46-55: for symmetric g_ij and b_ij, sum_i q_i DM_i[r,v] = sum_{i<j} g_ij (q_i-q_j)(r_i-r_j) + sum_{i<j} (q_i-q_j) b_ij.(v_i-v_j), the site part equals sum_i v_i . DB_i[q,0], and sum_i r_i DM_i[q,0] + sum_i v_i . DB_i[q,0] = sum_i q_i DM_i[r,v]. Check for N = 4 sites in dimension 2.
P09 cells.tex:163-166: q.Gq = sum_{i<j} g_ij (q_i-q_j)^2 (N = 4).
P10 finite_stability.tex:95-131: sqrt(162) = 9 sqrt 2; E <= k sqrt(E), E >= 0 gives sqrt(E) <= k; R w + sqrt(C0) R w = (1+sqrt C0) R w.
M01 moments.tex:170-172: Phi((X+Z)/2) = (Phi X + Phi Z)/2 + |X-Z|^2/4, Phi = R^2 - |x|^2.
M02 moments.tex:188-197: the subtraction identity behind the displayed bound for A/4.
M03 moments.tex:199-203: (alpha+beta)/2 - gamma = delta^2/(2(sqrt alpha + sqrt beta)^2) <= delta^2/(8 gamma), with an exact certificate.
M04 moments.tex:204-208: Phi X - Phi Z = (Z-X).(Z+X), giving the constant 2R.
M05 moments.tex:209-214: the Cauchy-Schwarz step (Lagrange identity for N = 4) and the coefficients R^2/8 and R/2.
M06 moments.tex:215-221: (R/2) sqrt(AB) <= A/8 + R^2 B/2 with an SOS certificate, and the rearranged constant 5.
M07 (added) Solving the quadratic inequality A/4 <= R^2B/8 + (R/2)sqrt(AB) directly gives A <= (5/2 + sqrt 6) R^2 B, and 5/2 + sqrt 6 < 5.
M08 moments.tex:224-233: alpha X - beta Z = delta Z + alpha(X - Z).
M09 moments.tex:234-238: with alpha, beta, gamma in [M/2, 2M], alpha^2/M <= 8 gamma and B <= 2E.
M10 moments.tex:240-245: (u+v)^2 <= 2u^2+2v^2 and 2 + 2*8*5*2 = 162.
E01 cells.tex:27-55 and moments.tex:246-249 on the cube family (sites -e1, e1, 0; intercepts 0, 0, a): the face coefficients are g = 1/2 and b = (1/2)(face position) e1 on the faces x1 = -a and x1 = a, there is no face between the outer cells, and for every intercept direction q, (M_i(c-sq) - M_i(c+sq))/(2s) -> -DM_i[q,0] and (B_i(c-sq) - B_i(c+sq))/(2s) -> -DB_i[q,0] as s -> 0, using the exact cell masses and moments.
E02 (added) On that configuration, the best constant lambda in sum |DB_i[q,0]|^2/M_i <= lambda sum |DM_i[q,0]|^2/M_i: the generalized eigenvalues are a and a^3, so lambda = a < 162 R^2.
G01 gradient.tex:44-52: the telescoping identity (generic polynomial g) and the bound 2Lh.
G02 gradient.tex:55-60: delta^2 <= 2L delta on [0, 2L]; per slice 4 L^2 h.
G03 gradient.tex:61-65: excluded strip constant (2L)^2 = 4L^2.
G04 gradient.tex:67-72: (a-b)^2 <= 2a^2 + 2b^2, giving 4/h^2.
G05 gradient.tex:73-81: (a+b+c)^2 <= 3(a^2+b^2+c^2) by SOS; 3*4 = 12, 3*(4+4) = 24, 24 + 4 = 28.
G06 gradient.tex:17-22, 82: summing over j = 1..d gives 12d/h^2 and 28 L^2 P_K h/|K| (check d = 2..5).
G07 (added) The slice bound holds on the cube family (L = 1, P_K/|K| = d/2, ||f||^2 = 5a^3/64) for every h > 0; with A = 12d(5a^3/64) and B = 28 d/2, min_h (A/h^2 + B h) = 3 (A B^2/4)^(1/3), and (map^2)^3 / (min)^3 tends to a constant c/d^3 as a -> 0, with c < 1.
C01 gradient.tex:99-124: with ||f|| <= (1+sqrt C0) R w and h = w^(2/3), the right side of the slice bound equals C_*^2 w^(2/3).
C02 (added) With h = w^theta the bound has order w^min(2-2theta, theta), maximal exactly at theta = 2/3.

## Canonical summary (exact bytes)

```
family374 canonical summary v1
source_commit fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb
<ID> <verdict>            (one line per item, in the order above)
value map_sq <c0 c1 c2 c3>             ascending coefficients in a of ||T-T~||^2
value w2_sq <c0 c1 c2 c3>              of W2^2
value w1 <c0 c1 c2>                    of W1
value symdiff_over_b <r>               rho(A delta B) / b
value pot_sq <c0 c1 c2 c3>             of ||u - u~||^2
value pot_over_w2sq <r>                ||u-u~||^2 / W2^2
value ratio6_at_third <c0 ... c6>      of (map / W2^(1/3))^6
value moment_A_const <r>               the constant in A <= r R^2 B
value moment_sharp_const <p q>         M07 constant written p + q sqrt 6
value C0 <n>                           the constant computed by the chain M10
value cube_moment_eigs a a^3           the literal string if E02 holds
value slice_consts <12 24 4>           allowed-set, quotient-error and excluded-strip coefficients in G05, as computed
value slice_saturation_cubed <c>       the constant c of G07
value cstar_sq_cube <p q>              C_*^2/d^2 = p + q sqrt 2 on the cube
value h_exponent <r>                   the optimal theta of C02
end
```

Rationals are printed as `p/q` in lowest terms (or `n` when integral),
separated by single spaces, with no trailing spaces. A value whose item
fails is printed as `missing`. After the block print
`summary_sha256 = <sha256 of the block bytes, each line ending in \n>`, then
`RESULT: holds` or `RESULT: fails`.

## Hash pinning

Pin the hash your program computes in a constant `PINNED_SUMMARY_SHA256`
only after every item holds. Report the hash in NOTES.md.

## Negative controls

- `b-equals-a`: use b = a instead of b = a/2.
- `lebesgue-slice`: use density 1 instead of 1/2 for x1 and x2.
- `C0-160`: use the printed constant 160 in place of 162.
- `slice-24`: use 24 in place of 28 in the slice bound.
- `h-exponent-half`: use h = w^(1/2) in C01.

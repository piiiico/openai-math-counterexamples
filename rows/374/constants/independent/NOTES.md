# Independent checker notes (row 374)

Written with Anthropic Claude (Claude Code), from `TASK.md`, the five TeX
sections in this directory and `../requirements.txt` only. I did not read
`check.py`, `identities.json` or any other file. This is a finite exact
computation plus an AI reading of the TeX. It is not a human review.

## Result

- All 43 items hold.
- `summary_sha256 = 40ae32877c663c494fd9e18b7393ca881358648fe4f32e269f202523b0658090`
  (pinned in `PINNED_SUMMARY_SHA256`). The hash is the same under `python -O`.
- Runtime: about 0.4 s wall time (uv startup included), Python 3.13 via
  `uv run --no-project --python 3.13 --with-requirements ../requirements.txt python independent_check.py`.
- Negative controls, each run under plain `python` and `python -O`: all exit 1
  with `RESULT: fails` and no traceback.

| control | failing items |
| --- | --- |
| `b-equals-a` | S01, S04, S08, S09, S10, S11, S12, P02, P04, G07, C02 |
| `lebesgue-slice` | S02-S05, S07-S12, P01-P04, E01, E02, G07, C02 |
| `C0-160` | S12, P10, M10, E02 |
| `slice-24` | G05, G06, C01 |
| `h-exponent-half` | C01 |

Some items in this table fail only because an item they depend on failed.
They read shared state that is then missing, and the KeyError is caught and
recorded as `fails`.

## Methods

The verdicts use no sympy and no mpmath. The two packages are installed
only because the run command needs them. All arithmetic is exact
(`int`/`Fraction`). The verification logic uses no `assert`.

- **Polynomials.** `P` is a dictionary-based multivariate polynomial over
  `Fraction`, written for this checker. It supports ring operations,
  substitution, termwise antiderivatives (`integrate(var, lo, hi)` with
  polynomial limits), derivatives, exact division by a variable power, and
  coefficient extraction. Every identity is checked by testing that a
  difference is exactly zero.
- **Signs on intervals.** `positive_open` decides p > 0 on an open interval
  for a univariate polynomial with Fraction coefficients. It first divides
  out the roots at the endpoints, then checks that a Sturm sequence shows no
  roots inside, then checks the sign at the midpoint. It is used for every
  claim of the form "for 0 < a < 1/2". I tested it on cases with interior
  roots and with double roots.
- **Q(sqrt k).** `QS` gives exact arithmetic in p + q sqrt k, with exact
  sign tests. `sqrt_decompose` writes n as m^2 k. It is used for
  sqrt(162) = 9 sqrt 2, for C_*^2 = d^2 (1970 + 216 sqrt 2), and for the M07
  root 1 + sqrt(6)/2 and lambda = 5/2 + sqrt 6.
- **Cube family, slice case analysis (S07, P03).** On the slice x2 = t, put
  c = a + b t. For t >= 0, c >= a. The x1-intervals are
  [-1,-c] (both maps outer), [-c,-a] (only B central), [-a,a] (both central),
  [a,c] and [c,1]. In each interval the active pieces are, for u:
  -x1 / -x1 / a / x1 / x1, and for u~: -x1 / c / c / c / x1. For t < 0,
  c < a. The intervals are [-1,-a], [-a,-c] (only A central), [-c,c], [c,a]
  and [a,1]. The u pieces are -x1 / a / a / a / x1 and the u~ pieces are
  -x1 / -x1 / c / x1 / x1. The map integrand on each region is computed
  directly from the two gradient vectors, not from the formula
  1_{AΔB} + b^2 1_B. The checker integrates each region over x1 with density
  `den` = 1/2, then over t with density 1/2.
- **Independent sample evaluation.** `envelope` computes the exact upper
  envelope of affine functions on an interval. It takes all pairwise
  intersection points and finds the argmax at each midpoint. At
  a in {1/7, 1/3, 9/20} and 7 values of t from -1 to 1, the checker
  evaluates the following directly from the definitions
  u = max{-x1, x1, a} and u~ = max{-x1, x1, a + b t}: the map slice integral
  (constant on each subinterval), the slice integral of f^2 (Simpson's rule,
  exact for a quadratic on each subinterval), and the symmetric difference.
  Each value equals the closed form. The full t-integrals at these a values
  use Simpson's rule on [-1,0] and on [0,1]. This is exact because the slice
  functions are cubic in t on each half. That cubic form is the form the
  case analysis produces, and the slice matches at 7 points on each half.
  These integrals agree with b/2 + a b^2, b/2 and 5a^3/64.
- **E01.** Sites -e1, e1, 0 with intercepts (eps q1, eps q2, a + eps q3).
  For small |eps| the cells in x1 are [-1, x02], [x02, x21] and [x21, 1],
  where x02 = eps q1 - a - eps q3 and x21 = a + eps q3 - eps q2. The checker
  verifies this case analysis exactly with `envelope` at three rational
  (a, q, s) samples. The masses (linear in s) and the moments (quadratic in
  s) are symbolic in a, s, q. The checker divides the difference quotient
  exactly by s and sets s = 0. Face coefficients:
  g = (face area)/(|K| |y_i - y_j|) = den/1 = 1/2, and
  b = den (face position) e1. There is no face 0-1: on the tie plane x1 = 0
  the central piece has value a > 0.
- **E02.** Constants lie in the kernel, so the checker reduces to
  q = (u, w, 0). Both quadratic forms are multiplied by M_0 M_1 M_2. The
  2x2 coefficient matrices P and Q are read off. The checker verifies the
  polynomial identity det(P - lam Q) = det(Q) (lam - a)(lam - a^3), shows Q
  is positive definite on (0, 1/2) by Sturm, and shows a^3 < a there.
- **G07.** The bound "map^2 <= A/h^2 + B h for every h > 0" is the
  statement that the cubic B h^3 - m h^2 + A is >= 0 for h > 0. Its interior
  critical point is h = 2m/(3B). So the bound is equivalent to the rational
  condition 27 A B^2 / 4 - m^3 >= 0, and 27 A B^2 / 4 equals (min_h)^3. The
  checker writes min^3 as d^3 X(a). It checks 8X - m^3 > 0 on (0, 1/2) and
  at a = 1/2, and X >= 0, which covers every d >= 2. The constant is
  c = [a^3](m^3) / [a^3]X = (1/64)/(19845/16) = 1/79380.
- **C01/C02.** The checker tracks exponents of w as exact rationals and
  coefficients as polynomials in symbols d, R^2, L^2, P_K/|K| and
  S = sqrt C0. The theta that maximizes min(2 - 2 theta, theta) is the
  intersection 2/3, and half of it equals the sharp exponent 1/3 from
  S10.
- **Value gating.** `map_sq`←S07, `w2_sq`←S03, `w1`←S04,
  `symdiff_over_b`←S05, `pot_sq`/`pot_over_w2sq`←P04, `ratio6_at_third`←S11,
  `moment_A_const`←M06, `moment_sharp_const`←M07, `C0`←M10,
  `cube_moment_eigs`←E02, `slice_consts`←G05, `slice_saturation_cubed`←G07,
  `cstar_sq_cube`←S12, `h_exponent`←C02. The other implementation may gate
  values differently. That would change only the hashes of failing runs.

## Deviations and interpretation choices

- S12 and P05 are checked at d = 2, the worst case. Both bounds increase
  with d, because C_*^2 = d^2 (p + q sqrt 2) and (1 + sqrt C0)^2 d both grow.
  The map-side maximum of (map/W2^(1/3))^6 on (0, 1/2] is 125/1024 at
  a = 1/2. That value is the supremum, since the TeX requires a < 1/2.
- S11: 1/16 is the infimum as a -> 0. It is not attained.
- G07 uses L = 1, the actual Lipschitz constant of u_a and u~_a, as
  TASK.md specifies. In gradient:finite, L is instead the enclosing radius
  of Y (sqrt d for the cube). S12 uses R = L = sqrt d.
- The checker runs E01 in one effective dimension (x1). The transverse
  moment components are zero by symmetry, and the checker verifies
  int_{-1}^{1} x2 dx2 = 0. The face area over |K| is 2^(d-1)/2^d = 1/2 for
  every d.
- P10 ("E <= k sqrt E gives sqrt E <= k") is checked through the
  factorization s^2 - k s = s (s - k) and the case split s = 0 / s > 0. Only
  the factorization is machine-checked. The case split is a one-line
  argument.

## Observations on the TeX (no errors found)

I found no wrong statement in the checked ranges. Some points are loose or
worth recording:

1. **moments.tex:215-221: the constant 5 is not sharp for its inequality.**
   Solving A/4 <= R^2 B/8 + (R/2) sqrt(AB) directly gives
   A <= (5/2 + sqrt 6) R^2 B, about 4.949 R^2 B (item M07). With that
   constant the chain in moments.tex:240-245 would give
   2 + 2*8*(5/2 + sqrt 6)*2 = 82 + 32 sqrt 6, about 160.38, in place of 162.
   Reproducer: `value moment_sharp_const 5/2 1` in the summary. So 162 is
   valid but not optimal for this proof. Note also that the `C0-160`
   control value 160 is **below** 82 + 32 sqrt 6. With this proof, 160
   cannot be reached even by the sharp quadratic step.
2. **moments.tex:236-238: the bound alpha_i^2/M_i <= 8 gamma_i is loose.**
   It combines alpha <= 2M with gamma >= M/2 as if these were independent.
   But gamma = sqrt(alpha beta) with beta >= M/2, so alpha = 2M forces
   gamma >= M. The stated bound holds. It is just not tight. Reproducer:
   M09 normalizes M = 1, and then max alpha^2 = 4 = min 8 gamma.
3. **sharpness.tex:76: equality at x2 = -1.** The left inequality
   a/2 <= a + b x2 is an equality at x2 = -1, since b = a/2 exactly. The
   `b-equals-a` control shows that b <= a/2 is needed for the stated lower
   bound. Positivity a + b x2 > 0 needs only b < a.
4. **sharpness.tex:76-81 and finite_stability.tex:171-173: the claim "3a/2 < 1".**
   This needs only a < 2/3. The stronger hypothesis a < 1/2 is not used
   anywhere in the computations I checked. (The checker verifies P02 at the
   corners of (s, t) in [0,1] x [-1,1].)
5. **gradient.tex:99-124 versus the family: the general constant is very loose.**
   On the cube family the slice bound is far from saturated.
   (map^2)^3 / (min_h RHS)^3 -> 1/(79380 d^3) as a -> 0 (G07). Also
   (map/W2^(1/3))^6 <= 125/1024, while
   C_*^6 >= (4 (1970 + 216 sqrt 2))^3 at d = 2 (S12). This affects only
   constants, not the exponent 1/3.
6. **finite_stability.tex:160-162: the normalization remark.** The remark
   says subtracting a^2 realizes the normalization. That is correct with
   the cell masses as weights: (1-a)/2 * 0 * 2 + a * a = a^2 (P01). The TeX
   does not say explicitly that the weights are the cell masses m_i.
7. **TASK.md wording.** S11 says "between 1/16 and 125/1024 on (0,1/2]".
   The TeX family uses 0 < a < 1/2. The checker treats 125/1024 as the value
   at a = 1/2 and as the supremum on the open interval.

## Later edit by the packet author (disclosed)

After the AI review (REVIEW.md, finding 11), the coordinating agent changed
one handler in `run()` of `independent_check.py`: a `KeyError` (an item's
prerequisite value was not recorded because an earlier item failed) is now
reported as `skipped`, with a `SKIP <item>: prerequisite value ... missing`
line, instead of `fails`. Other exceptions are still `fails`. No
computation changed. The normal run is byte-identical (same summary hash);
only the negative-control logs change, and the control tables above
predate this edit, so items they list as failing through a missing
prerequisite now show `skipped`. The same edit replaced the em-dashes in the headings of the
"Observations" list with colons (workspace style); the text is otherwise as
the independent agent wrote it.

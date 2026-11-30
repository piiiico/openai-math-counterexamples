# Independent checker notes: family 053 scalar chain

Written by Anthropic Claude (Claude Code), working only from `TASK.md`,
`05-quot.tex` and `06-coefficient.tex` in this directory. This is a machine
computation and an AI reading of the text. It is not human review.

Run: `uv run --no-project --python 3.13 --with sympy==1.14.0 python independent_check.py`
(about 24 s). `output.txt` is the stdout of that run.

## Verdicts

Every item `holds`. (As first written, H01 was `corrected`; see the
relabel note below.)

### H01 (06:326-331): sign of the position factor

Printed at 06:330: the factor at position i of the low ratio is
`1/(1 + delta_i - (A_0+2D)_i)`.

Under the reading in TASK.md, without the restriction sign of 06:296, the
true factor is `-1/(1 + delta_i - (A_0+2D)_i)`.

Reason: the r-side ratio at x = 0 is
`e_1(((K+A_0)^[r])^v) / (e_1(((K-B)^[r])^v) e_{-1}((-B)^[r]))`.
The roots of `M^[r]` are `M_i - delta_i`, and dual roots are their negatives.
So the position-i factor is

    (1 + delta - (K+A_0)_i) / ((1 + delta - (K-B)_i) * ((-B)_i - delta - 1)).

The last factor is `-(1 + delta - (-B)_i)`. Modulo products of two line
classes at position i, `(u-a)/((u-b)(u-c)) = 1/(u-(b+c-a))` with
`u = 1 + delta`, and `b + c - a = (K-B) + (-B) - (K+A_0) = A_0 + 2D`. This
gives `-1/(1 + delta - (A_0+2D)_i)`.

Minimal reproducer: set delta_i and all line classes to 0, which is the
degree-zero part. The literal factor is `1/(1 * (-1)) = -1`. Line 06:330
gives `+1`. The program checks the full statement with sympy: a symbolic
delta, independent K_i, A0_i, D_i scaled by epsilon, and truncation at
epsilon^2. `factor - printed` is `-2/(1+delta) + O(epsilon)`, and
`factor + printed` is exactly 0.

Effect: the error is local to the displayed factor. The extra `(-1)^r`
cancels the low half of the restriction sign `(-1)^(r+s)` of 06:296. So
eq:curve-one-body (06:315-318), including its signs, is correct (H02
`holds`, checked for all r, s <= 2 with per-position delta_i and line
classes). The printed 06:330 is right only if the restriction sign is
already folded in, which the sentence does not say.

## Method, by item

- **P01-P03, H12, H15:** sympy with symbolic chi, d, s_K, t0. Intersection
  numbers are coefficients of K with K^2 = s_K. H15's bound uses
  `(b-1)^2 - 16 = c^2 + 8c` with `b = 5 + c`.
- **H02:** up to 4 ordered-cover positions. Each position has its own
  delta and line-class symbols. The program truncates in each position's
  epsilon separately.
- **H03, H04:** Euler and Chern classes come from the Chern character
  through `log e_a = rk log a + sum (-1)^(k-1) (k-1)! ch_k / a^k` and
  `log c_a = sum (-1)^(k-1) (k-1)! a^k ch_k`. These are compared with
  sympy series of the logs of the printed closed forms to degree 8 and 7.
  No root decomposition is used.
- **H05, H06:** the program builds `c_{-/+1}(line^[r])^(-1)` from the Chern
  character of 06:373-375, using an exp recurrence on sympy series. It then
  integrates with `int x^(r-j) theta^j = j! C(h,j)` (06:368), for r, s <= 5
  with symbolic d, h and a generic f or g. The result is compared with
  generalized-binomial coefficient extraction. The general case follows
  from `sum_j C(h,j) (x/(1+x))^j = ((1+2x)/(1+x))^h`.
- **H06 "hence":** the y' -> -y substitution checks of 06:403 and 06:406.
- **H07:** generic F with 9 symbolic coefficients. The left side uses
  generalized binomials. The right side uses w from `sympy.solve` of
  `w(1+w) = Q`, small root selected, to Q^8. The geometric-series step is
  an exact telescoping identity. The small-root residue uses an undefined
  sympy function F.
- **H08:** the double sum over r, s of the two coefficient extractions of
  the substituted cross factor and incidence exponential. It is built from
  generalized binomials, including the bivariate `(1+x+y)^(-2I)`, and
  compared with `exp(06:424-428)` composed with w. This is fully symbolic to
  Q^3 and holds at one rational parameter point to Q^7.
- **H09-H11:** sympy with an explicit degree marker. `Q = q e^(pu)` is
  differentiated in p. The c_H equation is solved. The closed form of
  D^2 w0 is checked by `simplify` and also against `n^2 W_n` from the
  integer w0 series to q^200. `[x]c(q,x,x)` uses a generic c of degree
  <= 3 with the two inputs as constraints.
- **H13, exact a(chi):** from the w0 series directly. W_n comes from the
  binomial series of the sympy-solved root, and `W(1+W) = q` is verified
  exactly to the needed degree. Script-D is applied termwise (`n^2 W_n`).
  The product `g^t (1+w0)^(ds) (1+2w0)^(d(d+1)s_K/2)`, with
  `g = D^2 w0 / q`, is assembled from the affine dependence of the
  exponents on chi as `C * B0^(chi-1)`. The powers use repeated squaring
  with schoolbook truncated products, and the index is `N - t` from the
  parameter formulas. There is no Miller recurrence and no closed form of
  D^2 w0.
- **H13, right side of eq:scalar-final-series:** the Lagrange closed form
  `[q^i](1+w0)^a = (a/i) C(a-i-1, i-1)`, plus `C(t,j) 2^j` and
  `C(E,k) 4^k` combined by one convolution. There is no first-order
  recurrence.
- **H13, symbolic part:** the two integrands agree as functions of q > 0
  for symbolic d, s_K, t, by comparing expanded logs.
- **H14:** symbolic change of variables `q = (v^2-1)/4` with symbolic
  exponents, plus `[q^m]F = Res_{v=1}` for generic F and m <= 4. The exact
  part uses Res_1 from the single closed sum
  `Res_1 = sum_k C(t,k) C(2k+2E+1, ds-1)`, from `(1+v^2)^t = sum C(t,k) v^(2k)`
  with `v = 1+u`. Ratio recurrences make this fast.
- **Res_1 cross-check, all chi in SIGN:** `Res_{v=0} + Res_1 + Res_inf = 0`,
  with Res_inf expanded directly at infinity.
- **H16-H19:** exact integers over SIGN (chi = 1..200) and SERIES.
- **H17:** Res_{v=0} comes from the generalized binomial series of
  `(v-1)^(-ds)`, using `C(-ds,m)` straight from its definition and the sign
  `(-1)^(ds+m)`. The printed Res_0 uses `C(24chi-1+m, m)`. There is also a
  sympy `residue` cross-check at chi = 1.

The negative controls each change one input, and the first affected item
fails:

| Control | First failing item |
| --- | --- |
| `d-two` | P01 |
| `N-plus-one` | P02 |
| `lagrange-no-jacobian` | H07 |
| `genus-exponent` | H05 |
| `E-sign` | H13 |
| `drop-1p2q` | H13 |

All six exit 1 with `RESULT: fails` under `python` and `python -O`.

## H18: the all-chi argument

For every integer chi >= 1:

- `(1-v)^(-24chi) = sum_m C(24chi-1+m, m) v^m` has strictly positive
  coefficients.
- `(1+v^2)^(25chi-1) = sum_k C(25chi-1, k) v^(2k)` has nonnegative
  coefficients and constant term 1.
- So `Res_0(chi) = sum_k C(25chi-1,k) C(51chi-6-2k, 27chi-5-2k)` is a sum
  of nonnegative terms. The k = 0 term is `C(51chi-6, 27chi-5) > 0`, since
  `27chi - 5 >= 0`.

The program also checks this lower bound exactly on SIGN.

## Observations (not verdict changes)

- `Res_inf != 0` exactly for chi = 1, 2, 3, where `Res_inf = -324, -48, -1`.
  For chi >= 4 the degree `2 - chi` is at most -2, so Res_inf = 0.
- The paper only needs chi >= 16, and there `a(chi) = -2^(-chi) Res_0 / (6^t t!) < 0`.
- All 32 SERIES values of a(chi) are negative.
- `d s_K - t - 1 = -chi`, which is -16 at chi = 16.

## Scope and limits

- **Not machine-checked:**
  - the geometric inputs that the items take as given: eq:theta-exponential,
    eq:shift-derivative, eq:zero-unshifted-c, the support and codimension
    arguments of section 05, and the Euler-class sign conventions of
    06:100-108;
  - the logical step "only degree-one decorations contribute to u^2 tau"
    (06:449-451);
  - the residue invariance under the analytic change of variables. It is
    checked for generic F at low order and exactly for chi in SERIES, but
    not proved in general.
- **Finite checks:** H02 uses r, s <= 2, H05 and H06 use r, s <= 5, H07 goes
  to Q^8, and H08 goes to Q^3 symbolically and Q^7 numerically. The general
  statements rest on the per-position or binomial arguments above.
- **Readings:** 05:31 (b >= 5) is read as giving chi >= 16. chi is not
  required to be a square in any residue or series item.

## Coordinator-requested relabel of H01 (later edit, not by the independent implementer)

After the separate Codex review, the coordinator asked for H01 to be
relabelled from `corrected` to `holds`. The reason is that 06:313-314
("After the Euler restrictions, the one-body factors ..., including their
signs") makes 330 the per-position factor of the signed first term of
eq:curve-one-body. Only a literal reading of "the low ratio" at 327-328
needs the extra -1, which the restriction sign of 06:296 absorbs. The
coordinating agent (Anthropic Claude), not the independent implementer,
made this edit to `independent_check.py`:

- `EXPECTED["H01"]` is now `holds`.
- `item_H01` now returns `holds` when the raw factor times the
  per-position restriction sign -1 equals the printed factor, and the raw
  factor is minus the printed one. It prints this as a `# H01: reading
  note` line.
- The main loop prints that reading note.

The computation itself is unchanged. The H01 analysis above records the
original verdict and reasoning.

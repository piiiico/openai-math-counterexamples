# Independent checker notes: family 359 (sections 07-09)

Written from `TASK.md` and `tex/07-hartogs-metric.tex`, `tex/08-curvature.tex`,
`tex/09-pinching.tex` only (openai/math commit fd4aeeb). No other checker or
repository file was read. This is finite exact computation with AI
assistance (Anthropic Claude, Claude Code). It is not human review and not a
formal proof.

Run:

    uv run --no-project --python 3.13 --with sympy==1.14.0 python independent_check.py

Normal run: all 44 items hold, exit 0, runtime about 28 s (Python 3.13.15,
sympy 1.14.0).
`summary_sha256 = 1d1f07cd1ad0b218b58e338254ecb324aa0060243437f3be1df5ce0fe92e3061`.

## General method

- Exactness: every identity is tested by putting the difference over a common
  denominator and expanding the numerator to the zero polynomial. The symbol
  `rq` stands for sqrt(q) (and `r`, `s`, `yr` for other square roots). Each
  numerator is reduced modulo `rq^2 - q`, and both coefficients of the
  remainder `a + b rq` must vanish.
- Inequalities are certified by exact identities of the form
  "difference = product/quotient (or sum) of factors whose sign is evident
  on the stated region". The factors are listed in the code
  (`quotient_certificate`).
- No `assert` statements and no floating point. Each item runs inside
  `try`. A failed check or an exception marks the item `fails`, writes one
  line to stderr and never prints a traceback.

## Tensor items (C02-C09, C19)

The checker does not use the F_k table. It differentiates
K = lam*psi - log(1 - t0*exp(V + Vbar + phit)) directly with sympy, with
Wirtinger symbols z1, z2, V, zb1, zb2, Vb. Derivatives are cached by sorted
variable-index tuples, evaluated at the origin with `xreplace`, and only then
is t0 replaced by x/(1+x). In phit, every coefficient equals the partial
derivative it names:

- h_ij: four independent symbols, with no Hermitian constraint.
- A (symmetric in i, k), Abar (symmetric in j, l) and B (symmetric in both
  pairs).
- Generic pure cubic terms in z and in zbar.

psi = -log(1 - |z|^2). Curvature uses
R_{a bbar c dbar} = -K_{ac bbar dbar} + g^{p ebar} K_{ac ebar} K_{p bbar dbar},
with g^{p ebar} = (g^{-1})_{e p}. Normalized components are compared as
R_coord = q^{k/2} * RHS, where k is the number of vertical indices.

- C03 compares all 18 (2,1) and all 18 (1,2) derivatives with the TeX list
  (unlisted types are claimed 0).
- C04 compares all 36 (2,2) derivatives.
- C09 builds the full 81-component RHS of 08:80. The T3 components with the
  vertical index in any slot come from 08:91-94 via the Kahler symmetries.
- C19 repeats the computation for lam*psi - log(1 - exp(phit)|W|^2) at
  W = 0. It checks all 81 components against the stated values, and also
  against the x = 0 specialization of 08:80.

The claimed derivative values are built from the table F' = x, F'' = q,
F''' = q(1+2x), F'''' = q(1+6x+6x^2). In C09 the S_V coefficient is taken as
-(-F'''' + F'''^2/F'')/(2 q^2) from the table, which is how the TeX derives
it (08:170-174). This is how `fourth-derivative-5x` reaches C06 and C09.

## Gram, Xi, S-contraction and model items

A small class `Cx` holds pairs (re, im) of real sympy expressions, with
hand-coded +, *, conj and |.|^2. No sympy `re`, `im`, `conjugate` or `I` is
used. A Hermitian form is P = S + iW, with S real symmetric and W real
antisymmetric symbols. P(u, v) = sum P_ab u^a conj(v^b). Tensors are dicts of
`Cx` values, and contractions are done by hand.

- C12 uses a generic tensor on C^3. Its real/imaginary parameters come from
  orbits under (a<->c), (b<->d) and conjugation (a,b,c,d) -> (b,a,d,c).
  An orbit is forced real when it contains a tuple at both conjugation
  parities.
- C13, C17, C18 and P17 contract the actual S tensors over all 81 components.
- C14 adds the complex Lagrange identity in C^3, which is Cauchy-Schwarz for
  PSD forms written as sums of rank-one forms.
- C16 adds the SOS m_I - 2 b_I b_V = sum_i |u1_i u2_0 - u2_i u1_0|^2. This
  gives the inequality <= 4 m_I.
- P04 imposes the constraints by ideal membership:
  |u+iv|^2 - (2+2b) = (Re h(u,u) - 1) + (Re h(v,v) - 1).
- P08 uses a Cholesky parametrization h = L L^*, so that h(u_H, u_H) = N is
  an explicit sum of squares. It imposes |y|^2 = N by reducing modulo
  yr^2 - (N - yi^2), for sigma = +1 and -1. Sign claims are certified as
  (rational constant) * N^2, or as * |u_H|^2 N.

## Metric items (M01-M06)

phi and psi are undefined sympy functions of (z, zbar), and the Hessians are
taken directly.

- M04 checks that y = (0, 0, kappabar/c) solves H^T y = dbar f. The dual
  norm alpha^T (H^T)^{-1} alphabar is then alpha . y = t. Invertibility of H
  is shown by an exact rational sample.
- M06 builds the real 2n x 2n metric from 2 Re hatg(u,u). It inverts
  H = S + iW through the real block matrix [[S, -W], [W, S]], for n = 1 and
  n = 2.

## Scalar items

- C10, C11, P13 and P14 are quotient certificates.
- P12 uses C1 = 1/4:
  (2 + 1/(4x^2))^2 - (4 + 1/q) = 1/(x^2(1+x)) + 1/(16x^4).
  C1 = 1/4 is the smallest constant that works, because 4 C1 >= x/(1+x) is
  needed as x -> infinity.
- P13 uses c1 = min(c, 1), with one case for c <= 1 and one for c >= 1.
- P15 uses 1 - x/sqrt q = x/(sqrt q (sqrt q + x)) and
  1/(2x) - x/(sqrt q(sqrt q + x)) = (x + x(sqrt q - x))/(2x sqrt q(sqrt q + x)).

## Negative controls (python and python -O give identical output)

| control | items not holding |
| --- | --- |
| fourth-derivative-5x | C01 C04 C05 C06 C09 |
| gauge-pure-second | C03 C04 |
| D-coefficient-x | C06 C09 C10 P10 P16 |
| E-equals-3h | P01 P08 |
| vertical-same-orientation | P01 P08 |
| S-contraction-2b | C13 C17 C18 P17 |

Every control exits 1 with `RESULT: fails` and no traceback.

**gauge-pure-second: gauge-invariance observation.** Its required failures
are C03 and C04, and C09 keeps holding (UPDATE 1 of TASK.md confirms this). Pure (2,0) and (0,2) terms in phit are the
change V' = V + (1/2) sum p_ik z_i z_k plus its conjugate, which is a
holomorphic coordinate change. Its differential at the origin is the
identity, because d(p z z)(0) = 0. The curvature tensor at the origin, in
the same frame, is therefore unchanged. A separate probe compared all 81
components of R with and without the p terms, and all 81 differences are
exactly 0. Meanwhile K_{11 Vbar} = q p_11 is nonzero, so the derivative
tables C03 and C04 fail, as they should. The extra terms in K_{(2,2)} cancel
against g^{-1} K_{(2,1)} K_{(1,2)}. An implementation for which C09 fails
under this control must be using the gauge-dependent derivative tables
rather than the full curvature formula. That is a fact about the control,
not an error in the TeX. 08:34 is needed for the tables 08:126-153, not for
the tensor identity 08:80.

S-contraction-2b (UPDATE 1) replaces the coefficient 3 of
H_{S_P} = a_P + 3 b_P^2 (08:275) by 2 in each claim that states or uses it:
- C13 claims a_P + 2 b_P^2.
- C17 claims 3 a_V and m_D + 4 b_D b_V.
- C18 claims lam(a_I + 2b_I^2) + q(a_h + 2b_h^2) + 3a_V + m_D + 4 b_D b_V.
- P17 claims K = -(1/2)(1 + 2 b^2/a) on [-3/2, -1/2].
The tensor side is always computed from the actual S tensors, so these claims
disagree with it. The printed limit_K_range is the computed one (-2 -1/2).
The definition of P_h(E) at 09:39 is not changed.

D-coefficient-x and fourth-derivative-5x also change other items that use D
or the table (C06, C10, P10, P16), because the control is applied wherever
D enters.

## Disagreements with the TeX

None found. Every item holds as stated in the TeX.

## Not covered

- The analytic and limiting arguments are not checked: completeness,
  compactness, the contradiction sequences of 09:195-349, the O(.) and o(.)
  estimates, and the component bounds 08:99.
- Only the algebraic identities and the certificates for the one-variable
  inequalities were checked.
- The inequality m_P >= 2 sqrt(a_P a_V) (08:318) is covered only through
  the identities of C15, namely (tr C)^2 - 4 det C as a sum of squares, and
  not for a general PSD P.
- In M04, the uniqueness of the solution y relies on H being invertible.
  This is shown generically by a rational sample, and positivity on the
  domain is the TeX's argument (07:56-58).

## Edits by the packet author after the AI review (disclosed)

The packet author (not the independent agent) made two small edits to
`independent_check.py` after the OpenAI Codex review (`../REVIEW.md`,
findings 6 and 12). Neither changes a verdict, a value or the summary hash.

- An unexpected exception inside an item is now an implementation error:
  the program prints `# implementation error: ...` and `RESULT: error` and
  exits 2, so a crash can no longer pass as a rejecting negative control.
- `fmt` uses `sympy.cancel` instead of `sympy.nsimplify` before its
  rationality test, so an irrational value close to a rational one cannot be
  printed as that rational.

Not changed: `is_zero_mod` reduces the numerator modulo the square relation
without checking the denominator (review finding 5). The review found no
current verdict that depends on this.

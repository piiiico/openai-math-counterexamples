# Independent checker notes: family 072

Paper: "A strict inverse-first-power bound for univalent functions"
(openai/math `fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb`, sections 00-06).
Author of this checker: Anthropic Claude (Claude Code), working for
Alexander Richard Towell. I read only `TASK.md` and the seven `.tex` files
in this directory. I did not read the other implementation.

Run:

    uv run --no-project --python 3.13 --with sympy==1.14.0 --with mpmath==1.3.0 python independent_check.py

Normal run: all 47 items `holds`, exit 0, about 18 s.
`summary_sha256 = 9941cead9e9d022fbac542abbf99a227b29cd160336c85df5d324e609dcbba15`.
The `-O` run gives byte-identical stdout.

## UPDATE 1 applied

After the coordinator's UPDATE 1 to TASK.md I made these changes:

- I added D02 (after D01), E07 (after E06) and C04 (after C03). The summary now has 47 item lines.
- B01 and B03 are stricter (see below).
- Each item must return a Python `bool`. Any other result type is a failure and prints `# NAME returned a non-boolean result`.
- An exception prints `# EXCEPTION in NAME: <type>: <message>` and the item fails.

The strict-boolean rule caught one real defect in my code: J04 returned a sympy
`BooleanTrue`. I fixed it with an explicit `bool(...)`. The section-03/06 line
numbers in TASK.md changed, but no statement changed, so the checks did not change.

## Methods

- **Holomorphic maps.** I never use sympy `Function`.
  - Local identities use a generic degree-3 jet
    `F = sum_{j<=3} (p_j + i s_j) (z - z0)^j` in real coordinates (x, y).
    I take the complex derivative as `d/dx`, and I evaluate at `z0 = x0 + i y0`
    with symbolic `x0` and `y0 > 0`. This gives arbitrary 3-jets at an
    arbitrary point, which is enough for identities of order at most 3.
  - Rebasing identities (G02, K03, P05, E01, A01) use a global degree-4
    `F(z) = sum_{j<=4} (p_j + i s_j) z^j`, evaluated at the affine images
    `z.w = x + y w`.
  - All symbols are real, so conjugation is the substitution `I -> -I`.
- **Rebasings as numerator/denominator.** `T_zF = Tn/Td`, where `Td = y F'(z)`
  does not depend on w. I compare numerators and cross-products as exact
  polynomials.
  - A01: I prove `J_{T_tF}(w) = J_F(t.w)` from three exact chain-rule
    identities: `d_u GTn = Y G_X(t.w)`, `d_v GTn = Y G_Y(t.w)` and
    `d_u Tn = Y F'(t.w)`. The Y^2 factors then cancel in det/|F'|^2. I do not
    expand the full determinant.
- **Derivatives of sqrt and log.** For K04, C01, C02, C03 and H01, I compute
  the exact 2-jet of `P = |Q|^2` or `P = |F - xi|^2` at z0. Sympy then
  differentiates `sqrt` or `log` of that jet polynomial, so sympy does the
  chain rule.
- **Jacobian structure.**
  - For J02, J03, J04 and B01 I use a jet with `F'' = i q F'/y0` and symbolic
    `q = a + i b`. J02 checks that this jet really has `q_F(z0) = q`.
  - `k^2 J` comes from the real Jacobian of `G`, computed as
    `Im(conj(G_x) G_y)`. I check that it is `c0 + ca a + cq (a^2 + b^2)` with
    nothing else, then use linearity for the expectation.
- **K05 moments.** I derive them from `E|Q| = y^-beta`: I take `d/dy` and the
  Laplacian of `y^-beta` at `(0, 1)`, and match them against the K04 formulas
  at `|Q| = 1`, `y = 1`. This step uses the K04 formula as mutated by the
  active control.
- **prop:disk (P02, P04).** These use `mpmath.iv` boxes over
  `r in [r_lo, 1]` and `theta in [3pi/4, 5pi/4]`. The grid is 8x8, with
  adaptive bisection to depth 10. Interval endpoints are converted to exact
  `Fraction`s before comparison. Two inequalities touch equality at
  `r = 1, theta = pi`, so I rewrite them first and check each rewriting
  symbolically:
  - `y/(1-r) >= 1/2` becomes `(1-r)(1+r) + 4 r sin^2((theta-pi)/2) >= 0`;
  - `2y/(1-r) <= 4` becomes `2d - (1+r) >= 0`;
  - `dx/dtheta >= 1/16` becomes `16 N - d^2 >= 0`, where N is the numerator
    of the computed derivative.
- **Other interval values.** B03's positive constants use a small recursive
  sympy-to-`iv` evaluator, with sinh written through `iv.exp`.
  `lambdify` silently used point `mpf` constants, so I do not use it.
- **Dyadic items (D01, L02).** These use `Fraction` pairs with the product
  `(x, y).(u, v) = (x + y u, y v)` and `collections.Counter` signed multisets,
  for n = 1..10.
- **L01.** The two positive matrices are `[[1,2],[3,2]]` (rho = 4) and
  `[[1,1],[4,1]]` (rho = 3). Their row sums are not constant. I use
  `tau = rho + 1` and `tau = 2 rho`. The check also covers
  `||L^n|| <= M [tau (1 - 1/M)]^n` for n <= 10.
- **B03.**
  - It evaluates `b_eps` itself on the sides, the top and the bottom.
  - It derives the bottom factor as `(b_eps + log 4)/log(1/eps)` and checks
    `b_eps - (-log 4 - log eps) = log(1/eps)(factor - 1)`.
  - The cosine range uses `|omega| = |freq * x| <= freq <= pi/2`.
  - The sinh factor is monotone, with derivative `-(pi/2) cosh(.)/sinh(pi/2)`.
    Its endpoint values are 1 and a positive enclosure.
  - It derives the coefficient at i/2 from `b_eps`, checks that it does not
    depend on eps, and encloses it as > 0.
- **B01.** It compares the whole `k^2 J` polynomial at `k = k(1/4)` with
  `|q + 1/4|^2 - 1/4`. It also derives the center and radius^2 by completing
  the square.

## Negative controls

Each control exits 1 under both `python` and `python -O` and prints `RESULT: fails`.
No control raised an exception.

| control | failing items |
| --- | --- |
| k-unshifted | K02 E04 E06 J03 J04 C03 B01 |
| moment-sign | K04 K05 J03 J04 |
| r-from-zero | P04 |
| G-plus | J01 J02 J03 J04 C02 C03 H01 H02 T03 B01 |
| cell-shift-one | L02 |
| barrier-cos-pi | B02 B03 |

Values that change under a control:

- k-unshifted: `kkEJ` is -2/9 11/9 4/9; `barrier_center_radius2` is 1/12 1/4.
- moment-sign: `Ea_coeffs` is 0 1; `kkEJ` is -2/9 13/9 16/9.
- G-plus: `kkEJ` is 10/9 37/9 16/9; `kG_i` is 0 1; `barrier_center_radius2` is 5/4 1/4.

In the other controls these values match the normal run.

Remarks on the controls:

- **r-from-zero.** Only P04 fails. P02 still holds for r in [0, 1/2): I
  checked |x| <= 1 and 1/2 <= y/v <= 4 there by interval, and it agrees with
  the hand bound (1+r)/d in [1/(1+r), 1]. The interval search ends
  "undecided" near the small-r crossing of 1/16. Separately, the exact
  witness dx/dtheta = 0 < 1/16 at r = 0, theta = pi settles the failure.
- **G-plus, `hess_det_factor`.** Under this control the ratio
  det Hess * y^4/(k^4 J) is not a constant. The printed value 731/2269 is
  that ratio at the fixed sample k = 3/4, y0 = 1, a = 1/3, b = 1/5. In the
  normal run the ratio is identically -1, and the sample value is -1.
- **barrier-cos-pi.** It fails harmonicity (B02). It also fails the printed
  vanishing on the sides and the printed [0, 1] range of the bottom factor
  (B03). This matches UPDATE 1 item 4: it is not a counterexample to b_eps <= u.
- **moment-sign.** It does not change `Eq2_coeffs`, because the Laplacian
  formula does not depend on the d/dy formula.

## Ambiguities and reading choices

- **M03.** C = 64 is a strict supremum bound: |z+i|^2 <= 8 on the closed box,
  and (1+rho)^4 < 16. The value is attained only in the limit.
- **"At k = 3/4" (B01).** Under the controls I read this as k = k(1/4), the
  equality case beta = 1/4, as TASK.md instructs.
- **P04's exact value.** It uses the fixed point r = 1/2 and is not mutated by r-from-zero.
- **Proof steps that are not finite identities.** These are outside scope:
  - Montel and Hurwitz compactness;
  - weak limits;
  - Sard's theorem and the tie-set nullity;
  - the Hopf index argument (only the closedness of the angle form, C04, is checked);
  - measurability;
  - subharmonicity of |1/F|^3;
  - the minimum principle;
  - the classical Koebe and distortion estimates, which are taken as hypotheses.
- **E02 and T02.** These check only exponent bookkeeping on symbolic positive
  magnitudes, not the law itself.
- **D02.** It checks the bracketing (n-1) log 2 < log(1/(1-r)) <= n log 2 and
  that both squeeze bounds tend to 1/log 2. The bracketing follows from
  monotonicity of log applied to 2^-n <= 1-r < 2^(1-n).

## Suspected errors in the paper

None found. Every printed identity and inequality in the 47 items holds
exactly as printed, under the TASK.md conventions. This is finite and
symbolic computation plus AI checking only. It is not human review and not
a check of the whole proof.

## Coordinator note (after hand-off)

The coordinator moved the six `control-<name>.txt` records to
`../logs/controls/independent_check-<name>.txt`, where `reproduce.sh` compares
them byte for byte. No code in `independent_check.py` was edited by the
coordinator.

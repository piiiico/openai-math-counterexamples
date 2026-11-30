# Independent checker notes: family 191 (Heilbronn parameter chain)

Written with Anthropic Claude (Claude Code) from `TASK.md`, `sections/*.tex`
and `ComparatorChallenges-HeilbronnTriangle.lean` only. No other repository
file was read.

## Run

    cd independent
    uv run --no-project --python 3.13 --with sympy==1.14.0 --with mpmath==1.3.0 python independent_check.py
    # controls:
    ... python independent_check.py --negative-control NAME

Runtime: about 8-11 s for the main run (N03-N06 take about 6-8 s). Each
control takes 2-20 s. Exit status 0 means `RESULT: holds`.

summary_sha256 = `5261b7eafb65334c7da823cda3c49d8a8ca4abe2f7d4f9ee4e760bd77fcbbdb3`

All 43 items hold. Values: M = 606759748397114245242771031375422128400,
T_digits 116, T_mod_1e12 237814762800, k_digits 232, k_mod_2 1,
alpha_digits 236, norm_d3_r3_terms 179910, norm_d3_r3_triples 29985,
norm_d3_r5_terms 241122, norm_d3_r5_triples 40187,
bertrand_log_last_failure 467, bertrand_log_threshold 468,
binomial_zero_exponent_exceptions 2, A0_max_count_k60 2700,
cap_max_line_meet 2, aux_good_a1_q2003_H1 1976,
affine_indep_triples_q3 16848, W_constants 243/104,243/208,27/26,
lean_exponent_ratio_floor 4.

## Methods

- Arithmetic: Python ints, `Fraction`, exact sympy simplification, and
  `mpmath.iv` intervals at 120 bits. No verdict uses floats. In D10, a float
  root is only a starting guess, and exact integer steps correct it. All checks
  use `Check.req`, never `assert`. Any exception makes that item `fails`, so
  the program never ends with a traceback.
- F_{r^d}: elements are base-r integers that encode polynomials over F_r
  modulo the TASK modulus. Add and multiply tables are built from schoolbook
  polynomial arithmetic. Frobenius is `pow(., r^j)`. Field sanity is checked
  by requiring every nonzero element to have an inverse. Modulus: r=3 gives
  x^3+2x+1 (coefficients [1,0,2]), and r=5 gives x^3+x+1 ([1,0,1]).
- N (N03): N is expanded one conjugate factor at a time. D is written as
  sum_z z A_z(X1,X2), with z running over the group-3 variables and A_z
  bilinear. The running product is a dict whose keys are group-3 monomials
  and whose values are polynomials in X1, X2. Monomials are packed into
  integers (2 bits per variable), so multiplying two monomials is integer
  addition. The program then checks that every coefficient lies in F_r and
  that every key decodes to degree d in each group.
- N04: checks the sign of all six permutations of every nonzero key, and
  that no nonzero key repeats a monomial. N05: rebuilds N from
  sum over p<q<s of det(f_i(X^(j))), with (f1,f2,f3) = (c m_p, m_q, m_s), by
  expanding the 3x3 determinant, and compares the result with N.
- N06: the r=3 check runs the Vandermonde identity on all 27^3 ordered
  triples, by cofactor expansion in K, and checks that the norm is nonzero for
  distinct labels. The expanded N is then evaluated at 32 seeded distinct
  triples per r and compared with Nm(Vandermonde). For r=5 the identity is
  checked at the same seeded triples.
- E04: for each (a, a''), the value of a' is found by solving
  T a' = k-1-i_a-ell_{a''}, instead of enumerating all triples.
- E06: the counts are the coefficients of (1+...+Y^{k-1})^3.
- E07: sympy Berkowitz determinant with symbolic digits, then the
  coefficient of Y^{k-1}.
- E10: c_123 comes from the d=1 run of the same norm builder. B is the
  smallest prime above 400 L^3, found with deterministic Miller-Rabin (bases
  2..41, proven range < 3.317e24; both B values lie below it). The program
  runs 12 seeded digit draws for each ordered triple of distinct labels. It
  builds the integer polynomial F(Y) and det C mod h, checks that
  S_C ≡ det C (mod h), checks that the residue lies in (tau, h-tau), and checks
  gamma_1 ≡ Vandermonde (mod r).
- B03: f(n) is evaluated with `mpmath.iv` for all n ≤ 1200, and every sign is
  decided. For n = 466..469 there is also an integer-power cross-check:
  4^(nb) is compared with (2n)^(3a)(2n+1)^(3b), with a/b (b=2000) a rational
  upper or lower bound for sqrt(2n). B04: interval f(468), f'(468) > 0, and
  sympy checks the formulas for f' and g'.
- A02: lines are counted algebraically. For every base point and every
  projective direction, the program counts the roots of the quadratic
  Q(V1,V2)t^2 + bt + c through the Legendre symbol of the discriminant (or the
  linear or constant case). For q=3 this is cross-checked by listing points.
- A03: for each translate b, counts the (x1,x2) in the box whose third
  coordinate Q(x-b)+b3 mod q is < w.
- A06: each pair (x, v) forces a unique a1 = -(sum x_i v_i)/m mod q. The
  program checks that no such a1 is allowed.
- A07: counts by enumeration. Transitivity uses orbit-stabilizer:
  |AGL_3(F_3)| = 27·|GL_3| (|GL_3| found by enumerating all 3^9 matrices),
  divided by the stabilizer of (0, e1, e2) (18 elements), equals 16848.
- A08, D01, D05: positivity uses the polynomial coefficients after the
  substitution q=3+t (or N=1+n, tau=1+t, n=1+t).
- D10: the minimal integer m with m^alpha ≥ n. Prime existence and the range
  n < r^alpha ≤ 4^alpha n are checked at the smallest and largest primes in
  (m, 2m]. r^alpha is monotone, so these two cover every prime in the
  interval.
- D04, D07, D08: the TeX constants (-9, 1010, 1515k-(k-1)/2, (3029k+1)/2,
  45435k+16) are hard-coded as "printed". The program compares them with
  values it derives from d and E, so that the controls can change d and E.

## Negative controls (all exit 1 with `RESULT: fails`, under `python` and `python -O`, no traceback)

| control | failing items |
| --- | --- |
| d-even | N01, N04, N05, D04 |
| positions-shift | E03, E04, E07 |
| base-10 | E02, E08 (E10 still holds: with B in (40L^3, 80L^3], the sampled determinants still avoid [-tau, tau]) |
| bertrand-467 | B03 |
| q-exponent-99 | D04, D07, D08 (before UPDATE 1; now D07, D08, D09, see below) |
| cap-square | A02 |

No control makes an item fail beyond those TASK.md lists. Under d-even, N03 and
N06 still hold at d=2, because the norm of the Vandermonde product is still
nonzero.

## Ambiguities and possible mis-specifications

1. **N05 wording.** TASK.md says "sum ... of c_pqs det(f_ia(X^(j))) with
   (f_1,f_2,f_3) = (c_pqs m_p, m_q, m_s)". Read literally, this multiplies by
   c_pqs twice. The TeX (03:66-68, 03:91-93) has N = sum_a det(f_ia(X^(j))),
   with the scalar only inside f_1. I implemented the TeX version. The literal
   TASK version is false here, because c^2 ≠ c in F_r: at r=3 the triple
   coefficients are 1 (15000 triples) and 2 (14985 triples), and at r=5 they
   are 1, 2, 3 and 4.
2. "Local monomial order" means the combinations-with-replacement order of
   variable indices X_{i,nu} -> i·d+nu. The counts of terms and triples do not
   depend on this choice.
3. A06 uses S = {0,1}^3, as TASK.md prescribes. That is not a cap from Gamma,
   but no three of its points are collinear, which is the property the lemma
   needs.
4. D04 "N ≤ 2^10 h^1010" is checked as the exponent identity 10(1+E) = 1010,
   plus exact samples at q = 2h^E for h = 2, 3, 5.

The checks found nothing false in the TeX.

## UPDATE 1 (applied after the AI review, per TASK.md "UPDATE 1")

Changes to `independent_check.py`:

- N05: no code change. The checker already used the TeX reading, with the
  coefficient appearing once, inside f_1. The TASK wording now agrees.
- E10: gamma_u was already extracted from the actual digits at all positions.
  The program now also checks |gamma_u| <= 6k^2L^3 for every u,
  2|S_C| < h, |S_C| > tau, and that S_C equals the centered representative
  of det C mod h. It still checks that S_C represents det C mod h, and
  gamma_{k-1} ≡ Vandermonde (mod r).
- A01: the check now also requires E > 4. The bounds 2^(E-4) >= 2000 and
  2^E >= 468 were already derived from E.
- A06: requires at least q/2 allowed first coordinates. At q = 8009 the
  check passes.
- S03: extended to N = 1..8, with the direct pair count as a cross-check.
- D04: the q-exponent check is now the inequality 10(1+E) <= 1010, so D04
  holds under q-exponent-99.
- D08: exact sympy checks of the A_k and D_k normalizations and of
  D_k/A_k = 2^(15+beta) sqrt6. Here beta is derived from E, and alpha is the
  printed 45435k+16.
- D09: checks alpha_derived * eta_printed = 2, with
  alpha_derived = 1 + 15(30(1+E)k-(k-1)), and checks
  (D r^alpha / D)^(2/alpha) = r^2.

Results: every verdict and value is unchanged. summary_sha256 is still
`5261b7eafb65334c7da823cda3c49d8a8ca4abe2f7d4f9ee4e760bd77fcbbdb3`, and
`output.txt` has been refreshed. The main run takes about 16 s. Each control
takes 3-21 s.

Controls after UPDATE 1 (all exit 1 with `RESULT: fails`, under `python` and
`python -O`, no traceback):

| control | failing items |
| --- | --- |
| d-even | N01, N04, N05, D04 |
| positions-shift | E03, E04, E07 |
| base-10 | E02, E08 (E10, with its new checks, still holds at the sampled draws) |
| bertrand-467 | B03 |
| q-exponent-99 | D07, D08, D09 |
| cap-square | A02 |

## Later edit by the coordinating agent (disclosed)

After UPDATE 1, the coordinating Claude session made one edit to
`independent_check.py`: the two diagnostic lines `# timing ...` and
`# total_runtime ...` now go to stderr instead of stdout, so that stdout is
byte-for-byte reproducible for `reproduce.sh`. No verification logic
changed. `output.txt` and the control logs were regenerated afterwards.

# Family 209: explicit objects for Lemma lem:orbit (Gersten counterexample)

**Status.** Finite computation is done. Two implementations agree by hash.
The written arguments are in [PROOF.md](PROOF.md). They had AI review, not
human review. Filed as a supplement under `rows/209/orbit/` following claim
[#66](https://github.com/piiiico/openai-math-counterexamples/issues/66).

## Background

Row 209 of `piiiico/openai-math-counterexamples` is *An Integral
Counterexample to Gersten's Conjecture* (openai/math, 25 September 2026). Its
census status is `not-finite`. The claim is a statement about algebraic
K-groups of a regular local ring. This packet checks only the finite lemma
below and leaves the K-theory argument to the paper. The
source is openai/math commit `fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb`,
directory
`preprints/An-Integral-Counterexample-to-Gerstens-Conjecture-September-25-2026/build/source/`.

The proof needs one finite input, Lemma `lem:orbit`
(`sections/geometry.tex:101-166`, used at `sections/main-proof.tex:102-113`).
Its setting:

- D is the Fermat quartic `X^4 + Y^4 = Z^4` over F_5.
- E is the smooth projective model of `w^2 = s^4 + 1`.
- `k_0 = F_{5^4}` and `k = F_{5^8}`.
- The map is `h(X:Y:Z) = (X/Y, Z^2/Y^2)` on `Y != 0`. It extends to the
  smooth curves; on `Y = 0` it lands on the points at infinity of E.
- The group law has a branch point as origin.
- `g_a(X:Y:Z) = (aX : aY : Z)` for a in F_5^x.

The lemma says that there are `Q in E(k_0)` and `P in D(k)` with:

- `Q not in 5E(k)`, `h(P) = Q` and `Z(P) != 0`;
- `sum_a a^2 h(g_a P) = 4Q != 0` in `E(k)/5E(k)`.

The paper proves existence by counting (`#E(k_0) = 640`). It never writes Q
or P down.

## Finding

Every finite claim of the lemma holds for the following explicit objects.

1. **Fields.**
   - `k_0 = F_5[alpha]/(alpha^4 + 4 alpha^2 + 4 alpha + 2)`, the Conway
     polynomial. `alpha` is primitive.
   - `k = F_5[beta]/(beta^8 + 2 beta^6 + 3 beta^4 + 3 beta^2 + 2)`.
   - The embedding is `alpha -> 4 beta^2 + 2`, so `beta^2 = 2 - alpha` and
     `k = k_0(sqrt(2 - alpha))`.
   - Both polynomials are checked irreducible by Rabin's test.
2. **Origin.** `o = (sigma, 0)` with `sigma = alpha^78 = 4 alpha + 4 alpha^2 + 4 alpha^3`,
   a primitive 8th root of unity.
3. **Q = (alpha, 2 - alpha).**
   - Its order in E(k_0) is 40.
   - `[128] Q` has order 5.
   - So Q is not in 5E(k_0), and since `[78336] Q != O`, Q is not in 5E(k).
   - The same holds for each of the four branch-point origins.
4. **P = (alpha : 1 : beta)**, with `beta^2 = 2 - alpha`.
   - P is on D, `Z(P) = beta != 0` and `h(P) = Q`.
   - The fibre of h over Q has no k_0-point, so the quadratic extension k is
     really needed for this Q.
5. **Orbit.** `h(g_a P) = Q, -Q, -Q, Q` for a = 1, 2, 3, 4.
   - With the integer weights 1, 4, 9, 16 the weighted sum is exactly 4Q in
     E(k).
   - With the reduced weights 1, 4, 4, 1 it is -6Q, which is congruent to 4Q
     modulo 5E(k).
   - `[78336](4Q) != O`, so 4Q is nonzero in `E(k)/5E(k) = Z/5`.
6. **Point counts by enumeration.**
   - `#E(F_5) = 4`, `#E(F_25) = 32`, `#E(k_0) = 640` and
     `#E(k) = 391680 = 2^9 3^2 5 17`. Both points at infinity are counted.
   - These agree with `T^2 - 2T + 5`: a_4 = -14 and a_8 = -1054.
   - E(k_0) has 128 elements in 5E(k_0) by direct enumeration. 512 points lie
     outside it; 208 of these have no k_0-point of D above them.
7. **Local algebra** (`geometry.tex:194-235`).
   - `((u+1)^5 - 1)/u = u^4 + 5u^3 + 10u^2 + 10u + 5` holds in Z[u], and the
     polynomial is Eisenstein.
   - `u^4 + 5(1 + 2u + 2u^2 + u^3)` equals that polynomial in Z[u]. So
     `u^4/(-5) = 1 + 2u + 2u^2 + u^3` holds exactly in `Z[zeta]`, where the
     polynomial vanishes.
   - Modulo 5^6 in `Z[zeta]`: `rho = 4426 + 8852u + 14307u^2 + 9881u^3` is the
     fourth root of `(1 + 2u + 2u^2 + u^3)^(-1)` with `rho = 1 mod u`.
   - `t = u rho = 13095 + 14991u + 3792u^2 + 11777u^3` satisfies `t^4 = -5`.
     For each c, `delta_c(t) = omega(c) t`, with omega the Teichmuller lift.
   - Modulo 5^6 in `W(k)`: an explicit Hensel lift `(X_0, Y_0)` of P with
     `X_0^4 + Y_0^4 = 1`. Its four split points reduce to `g_c P`.

The paper is correct on every point checked. One remark about the brief's
control list: the twist `w^2 = 2s^4 + 1` becomes isomorphic to E over k_0,
because 2 is a fourth power there (PROOF.md, section 6). The twist control is
therefore caught by the F_5 count and by h, not by the group structure over
k_0 or k.

No novelty is claimed. The objects are a direct instance of the paper's
argument.

## Contents

| File | Role |
| --- | --- |
| `check.py` | Main checker: hand-rolled F_5 polynomial, field, Weierstrass, Z[u] and Galois-ring arithmetic; standard library only |
| `test_check.py` | 29 unit and integration tests (fields, Rabin, group law, counts, controls, summary keys) |
| `independent/independent_check.py` | Second implementation, written by a separate Claude agent from `independent/TASK.md` without seeing `check.py`. It uses galois 0.4.6, a different presentation of k, and the non-monic cubic in `t = 1/(s - sigma)` with its own addition formulas. That cubic is the main Weierstrass model rescaled by `(x, y) = (A t, A Y)`, so the two models are closely related (REVIEW.md) |
| `output.txt`, `independent/output.txt` | Recorded stdout |
| `logs/controls/` | Recorded stdout of each negative control |
| `PROOF.md` | Written arguments (membership criterion, model, local algebra) |
| `REVIEW.md` | Scoped AI review (OpenAI Codex) and dispositions |
| `source/` | Pinned `geometry.tex`, `main-proof.tex`, `introduction.tex` with `SHA256SUMS` |
| `verification.json` | Reproduction receipt |

## Reproduce

Python 3.13.15. `check.py` uses only the standard library. The independent
implementation needs `uv` and runs with galois 0.4.6 and numpy 2.2.6.

```sh
cd research/family209_orbit
python3 check.py                                   # RESULT: holds, about 3 s
uv run --no-project --with galois==0.4.6 --with numpy==2.2.6 \
    python independent/independent_check.py        # RESULT: holds
bash reproduce.sh                                  # everything below
```

`reproduce.sh` does the following:

- checks the source pins;
- runs the unit tests under `python3` and `python3 -O`;
- runs both implementations and compares each with its recorded output;
- compares the two canonical summaries byte for byte and against the pinned
  SHA-256;
- runs the five negative controls under both modes. Each must exit 1 with
  `RESULT: fails` and match its record.

The negative controls are:

- `weight-a`: weights a instead of a^2. The sum becomes O, which is in 5E(k).
- `branch-point`: Q is a non-origin branch point. It is 2-torsion, so it is in
  5E(k), and the P above it has Z(P) = 0.
- `p-over-k0`: P must be a k_0-point. The fibre over Q is not split over k_0,
  so no P exists, and the checks that depend on P are reported as not
  evaluated.
- `twist-2s4`: E is replaced by `w^2 = 2s^4 + 1`. The F_5 count is 2, not 4,
  and neither Q nor h(D) lies on the curve. The checks that depend on Q are
  then reported as not evaluated.
- `q-in-5E`: Q is replaced by 5Q. The criterion then reports membership in
  5E(k).

Coverage of `check.py` by the tests is 97% (coverage.py 7.10.7, `--branch`),
see `logs/coverage.txt`.

## Scope and limitations

- This is exact finite computation plus short written arguments
  (PROOF.md). It is not a kernel-checked proof.
- The local-algebra residues are checked modulo 5^6 only. The exact elements
  of `Z_5[zeta]` and `W(k)` exist by Hensel's lemma, as in the paper.
- Not computed:
  - the K-theory;
  - the class gamma;
  - the specialization proposition;
  - the regularity of A;
  - every other part of the counterexample.
- Row 209 stays `not-finite`.
- AI review is not human peer review.

## Sources and attribution

- OpenAI, *An Integral Counterexample to Gersten's Conjecture* (25 September
  2026), openai/math `fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb`. The pinned
  files are under Apache-2.0 (`source/LICENSE-Apache-2.0.txt`). The paper
  directory is unchanged at openai/math HEAD `3344da5` (tree `795242c`).
- Census row 209: Pico/Håkon Åmdal (`pico_amdal`), piiiico/openai-math-counterexamples.
- Packet by Alexander Richard Towell, with Anthropic Claude (Claude Code)
  assistance in the computation, the independent implementation and the prose.
  OpenAI Codex did the scoped review. Code and prose are MIT (`LICENSE`).

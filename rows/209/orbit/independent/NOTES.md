# Independent implementation: notes

`independent_check.py` was written from `TASK.md` and the pinned sources
(`source/geometry.tex` lines 1-235, `source/main-proof.tex` lines 99-131) only.
It never opened `check.py`, `test_check.py` or the packet `output.txt`. It was
written with Anthropic Claude (Claude Code). This is an AI-written second
implementation, not a human review.

Run it from the packet directory:

```sh
uv run --no-project --with galois==0.4.6 --with numpy==2.2.6 python independent/independent_check.py
```

Recorded result (Python 3.13.15, galois 0.4.6, numpy 2.2.6). The plain run
and the `python -O` run give byte-identical stdout and summary bytes. Each run
takes about 33 s.

```
summary_sha256 = 9d83cda81d41eaba850b08a75793e4260db33d9ffc20506b6e80cef63d968732
RESULT: holds
```

## Group-law model

The program uses the cubic model

    Y^2 = c1 t^3 + c2 t^2 + c3 t + c4,     s = sigma + 1/t,   w = Y / t^2,

with f(sigma + e) = sum_j c_j e^j for f(s) = s^4 + 1. The program computes
c_j = sum_i f_i C(i, j) sigma^(i-j) and checks that c0 = 0, c1 != 0 and
c4 = 1. The origin o = (sigma, 0) goes to the flex at t = infinity. The two
points at infinity of E, (q, r) = (0, +-1), go to (t, Y) = (0, +-1). Addition
is the chord-tangent law for a *non-monic* cubic. The new t-coordinate is
t3 = (lambda^2 - b)/a - t1 - t2, and the third point is reflected. No
Weierstrass model in x = A/(s - sigma) is used.

The program checks the model as follows:

- It checks the identity t^4 f(sigma + 1/t) = cubic(t) for every t != 0 in k0.
- The cubic has three distinct roots in k0 and a != 0, so it is smooth.
- It enumerates E(k0) (640 points) and maps each point to the model. The map
  is injective, and its image equals an independent enumeration of the
  cubic's k0-points. The inverse map recovers each point.
- w -> -w on E is Y -> -Y on the model, and P + (-P) = O for all 640 points.
- [640]R = O for every R in E(k0). Associativity and commutativity hold on
  300 random triples.
- A cross-check against the quartic itself: for 200 random affine pairs, the
  parabola w = g(s) through P1, P2 and o meets E again at -(P1 + P2). The
  reason is div(w - g) = P1 + P2 + o + R4 - 2(inf+) - 2(inf-), together with
  (inf+) + (inf-) ~ 2(o). This ties the cubic law to the Pic^0 law with
  origin o, as used in the paper.

## How each quantity is computed

- **Fields.** k0 = galois `GF(5**4)`. The program reads its modulus and checks
  it against the task's [2,4,4,0,1]. alpha is the class of x, and
  sigma = alpha^78 is checked against [0,4,4,4]. k = `GF(5**8)` with
  gamma = x, which the program checks is primitive. The embedding
  alpha -> gamma^626 is checked by m4(gamma^626) = 0, by injectivity, and by
  multiplicativity on all 625^2 pairs. Elements map back to k0 through the
  inverse table, and an element outside k0 raises an error.
- **Point counts.** The program enumerates s over the field, counting
  2/1/0 points for a nonzero square / zero / nonsquare value of s^4 + 1. It
  adds #{r : r^2 = 1} points at q = 0. The traces come from the recursion in
  the task, starting at a_1 = 6 - #E(F_5).
- **D(k0).** The program solves X^4 + Y^4 = 1 on a 625 x 625 grid and adds
  the points (X : 1 : 0) with X^4 = -1. h is the formula from the task, with
  the q, r chart on Y = 0. As an extra check, the paper's identity
  h(g_a R) = +-h(R), with the sign of a^2, holds on all 668 points for every a.
- **Q, 5E.** Q_order uses prime-factor reduction from 640. The program
  computes [5]R for all R to get the five-torsion count and the 5E set. The
  criterion [78336]R = O for R in 5E(k) is valid because v_5(#E(k)) = 1, and
  the program checks this. The program computes [78336]Q in E(k) and again
  in E(k0), and the two results agree.
- **P, orbit, sums.** beta is the smallest-integer root of Z^2 = 2 - alpha
  in k, found by enumerating k. fibre_over_Q_k_count is #{Z in k :
  Z^2 = 2 - alpha}. A point with Y = 0 maps to infinity, so only the chart
  Y = 1, X = alpha contributes. The minimal polynomial comes from galois, and
  the program checks that it is monic, irreducible and vanishes at beta. The
  images h(g_a P) are computed in k and then mapped back to k0. All the
  weighted sums are computed in E(k).
- **local.** R = (Z/5^6)[u]/(Phi(u+1)), with Phi from binomials. rho is found
  by u-adic Hensel digits on x^4 e - 1, with first digit 1. Each step has
  exactly one admissible digit, which proves uniqueness. The program uses
  v_u(sum z_i u^i) = min(4 v_5(z_i) + i). omega(c) is found by 5-adic Hensel
  digits and cross-checked against c^(5^5) mod 5^6. delta_c is the
  substitution u -> (1+u)^c - 1, and the program checks Phi(delta_c(u)) = 0
  in R.
- **lift.** V = (Z/5^6)[x]/(F), where F lifts galois's GF(5^8) modulus with
  coefficients 0..4. Reduction of V-products matches galois on 200 random
  pairs. Y0 = (lift of 1/beta)^(q^5), and the program checks Y0^q = Y0. X0
  is found by 5-adic Hensel digits on X^4 - (1 - Y0^4), with the digits
  solved in k by galois. Trace is the sum of the diagonal of the
  multiplication matrix. Norm is its exact Bareiss determinant reduced
  mod 5^6.

## Findings, disagreements and caveats

1. **TASK.md cubic index order.** TASK.md writes the model as
   "Y^2 = c3 t^3 + c2 t^2 + c1 t + 1 with c_i the Taylor coefficients". If c_i
   is the coefficient of (s - sigma)^i, this form is wrong: the correct form
   is c1 t^3 + c2 t^2 + c3 t + c4. The program evaluates the literal form,
   which is not a model of E (it would need c1 = c3, that is sigma^2 = 1). It
   prints this as a note. The hash is not affected. The task probably meant
   a different indexing.
2. **The paper's claims reproduce.** #E(F_5) = 4, a_1 = 2, a_4 = -14,
   #E(k0) = 640, the branch points are 2-torsion, w -> -w is negation, and
   h(g_a P) = +-Q with the sign of a^2. The integer-weight sum equals [4]Q
   exactly in E(k). The reduced-weight sum is -6Q, which is 4Q mod 5E(k).
   4Q is not in 5E(k). The paper proves only that suitable Q and P *exist*.
   The specific Q, P, sigma and embedding are the task's conventions, not
   the paper's.
3. **The traces are zero for a structural reason.** beta is not in k0, so
   Frob_{k0}(beta) = -beta. Then the lift of Frob_{k0} to V sends Y0 to -Y0
   and X0 to -X0, which
   forces Tr(Y0) = Tr(X0) = 0. So the traces are weak fingerprints, and the
   norms carry the information. As consistency checks:
   - N(Y0) = 1068 = omega(3), and N(beta) = 2 (the minimal polynomial's
     constant term), so N(1/beta) = 3.
   - N(X0) = 2812 reduces to 2 = N(alpha)/N(beta) = 4/2.

   The invariance claim in TASK.md holds only because beta is not in k0. The
   program records this as a check.
4. **Invariance tested.** The program was run on scratch copies that use the
   other root -beta and the conjugate embeddings gamma^(626*5) and
   gamma^(626*125). All of them give the same summary_sha256. Those runs
   report "fails" only because they break the task's embedding-exponent
   check on purpose.
5. **Encodings not exercised.** No reported point lies at infinity, so the
   `{"inf": +-1}` encoding does not enter the hash.
6. **RESULT.** RESULT counts the lemma's conditions:
   - Q is in E(k0) and Q_in_5E_k_criterion is false.
   - P_on_D, P_Z_nonzero and h_P_equals_Q hold.
   - The weighted sum equals 4Q, and four_Q_in_5E_k is false.

   It also counts the supporting consistency checks (73 in total).
   weight_a_sum_in_5E_k and P_Z_over_Y_in_k0 are informational and do not
   count.

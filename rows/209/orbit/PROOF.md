# Written arguments for the family 209 orbit packet

This file gives the short arguments that turn the finite computations of
`check.py` and `independent/independent_check.py` into the statements of
Lemma `lem:orbit` (`source/geometry.tex:101-166`). The computations are exact.
These arguments are written proofs; they are not kernel-checked. AI review of
them is recorded in `REVIEW.md`; there is no human review.

## 1. Field presentations

- `m4(T) = T^4 + 4T^2 + 4T + 2` is irreducible over F_5 (Rabin's test:
  `T^625 = T mod m4` and `gcd(T^25 - T, m4) = 1`). It is the Conway
  polynomial, and `alpha` has order 624, so `alpha` is primitive in
  `k_0 = F_5[alpha]/(m4)`.
- `M8(T) = m4(4T^2 + 2) = T^8 + 2T^6 + 3T^4 + 3T^2 + 2` is monic (4^4 = 1 in F_5)
  and irreducible (Rabin: `T^(5^8) = T mod M8`, `gcd(T^625 - T, M8) = 1`).
  Put `k = F_5[beta]/(M8)`.
- The assignment `iota(alpha) = 4 beta^2 + 2` is a ring map `k_0 -> k`, because
  `m4(4 beta^2 + 2) = M8(beta) = 0`. It is injective (a field map), and its
  image is the subfield of order 625. The checker also confirms these facts
  directly.
- Solving for beta^2: `beta^2 = 4 iota(alpha) + 2 = iota(2 - alpha)`. So
  `k = k_0(beta)` with `beta^2 = 2 - alpha`. Since `2 - alpha` is a non-square
  in `k_0`, this is the quadratic extension. The checker finds no square root
  of `2 - alpha` in `k_0`.

## 2. Deciding membership in 5E(k)

**Claim.** Let G be a finite abelian group with |G| = N, and let 5 divide N
exactly once. Then `5G = {R in G : (N/5) R = 0}`.

*Proof.* Write `G = G_5 (+) G'` with `|G_5| = 5` and `|G'| = N/5` prime to 5.
Multiplication by 5 is a bijection of G' and kills G_5, so `5G = G'`. On the
other side, `(N/5)` kills G' (Lagrange). It is injective on `G_5 = Z/5`, since
N/5 is prime to 5. So its kernel is exactly G'. QED.

The checker counts `#E(k_0) = 640 = 2^7 * 5` and `#E(k) = 391680 =
2^9 * 3^2 * 5 * 17` by enumeration. Both have 5-adic valuation 1, so:

- `R in 5E(k_0)` if and only if `[128] R = O`;
- `R in 5E(k)` if and only if `[78336] R = O`.

Over k_0 the checker also enumerates `5E(k_0) = {5R : R in E(k_0)}` (128
points). It confirms that this set equals the kernel of [128] on all 640
points, so the criterion is also tested against the definition there. In
particular `E(k)/5E(k)` is cyclic of order 5.

The paper deduces "Q not in 5E(k)" from "Q not in 5E(k_0)" by a trace argument
(lines 136-143). The packet checks both statements directly, so it does not
depend on that argument; the argument is still correct.

## 3. The group law

E is the smooth projective model of `w^2 = s^4 + 1`. Its points over a field
`F` of characteristic 5 are:

- the affine solutions `(s, w)` in `F^2`;
- the two points at infinity, which in the chart `q = 1/s`, `r = w/s^2`
  (`r^2 = 1 + q^4`) are `q = 0`, `r = +1` and `r = -1`. Both are rational
  over every F, because the leading coefficient 1 is a square.

For the twist control `w^2 = 2s^4 + 1` the points at infinity satisfy
`r^2 = 2`, so they are rational only when 2 is a square.

The origin is the branch point `o = (sigma, 0)` with `sigma = alpha^78`, a
primitive 8th root of unity (`sigma^4 = -1`). Let `A, B, C` be the Taylor
coefficients of `f(s) = s^4 + 1` at sigma, so that
`f(sigma + e) = A e + B e^2 + C e^3 + e^4`. Put

    x = A/(s - sigma),   y = A w/(s - sigma)^2,
    W:  y^2 = x^3 + B x^2 + C A x + A^2.

- Then `x^4 f(sigma + A/x) = A^2 (x^3 + B x^2 + C A x + A^2)`.
  - Both sides are polynomials in x of degree at most 4 over k_0.
  - The checker verifies the identity at all 624 nonzero x in k_0, so it holds
    identically.
  - So the formulas define a birational map from E to W over k_0, with inverse
    `s = sigma + A/x`, `w = A y/x^2`.
- In detail, the map sends:
  - o to the point O at infinity of W;
  - the points at infinity `r = +-1` of E to `(0, +-A)`;
  - every other affine point to an affine point with `x != 0`.
- Both curves are smooth of genus one, so this birational map is an
  isomorphism of curves over k_0, and so also over k.
- The checker confirms that the map is a bijection `E(k_0) -> W(k_0)`, using
  the counts and the inverse.
- With the char-5 values, `sigma^2 = 2`, and W is
  `y^2 = x^3 + 2x^2 + 4x + 3 = (x + 2)(x - 1)(x + 1)`.

The group law on E with origin o is defined in the paper through
`Pic^0(E) = E` (Silverman, Proposition III.3.4). An isomorphism of genus-one
curves that sends o to O induces an isomorphism of these Pic^0
identifications. So the chord-tangent law of W, carried back to E, is the
paper's group law. Under the map, `w -> -w` becomes `y -> -y`. The checker
confirms this on all of E(k_0). This matches the paper's statement that the
hyperelliptic involution is negation (lines 49-53).

**Choice of origin.** The paper allows any branch point as origin. If o and o'
are branch points, then the divisor `(o) - (o')` is 2-torsion in Pic^0. That
torsion lies in `5 Pic^0`. So membership of a point in 5E does not depend on
which branch point is the origin. The checker confirms that Q is outside 5E(k_0)
for all four branch-point origins, and that its order is 40 in each case.

## 4. The explicit objects

- `Q = (alpha, 2 - alpha)`.
  - It is on E: `(2 - alpha)^2 = alpha^2 + alpha + 4 = alpha^4 + 1`, using
    `alpha^4 = -4 alpha^2 - 4 alpha - 2`.
  - Its order in E(k_0) is 40.
  - `[128] Q` is a point of order 5, so Q is not in 5E(k_0). Also
    `[78336] Q != O`, so Q is not in 5E(k).
- `P = (alpha : 1 : beta)`.
  - It is on D: `alpha^4 + 1 = (2 - alpha)^2 = beta^4`.
  - `Z(P) = beta != 0`.
  - `h(P) = (alpha/1, beta^2/1) = (alpha, 2 - alpha) = Q`.
  - The fibre of h over Q is `{(alpha : 1 : +-beta)}`. It has no k_0-point,
    because `2 - alpha` is a non-square in k_0. So the quadratic extension k is
    needed for this Q.
  - Of the 512 points of E(k_0) outside 5E(k_0), 208 have a non-split fibre
    like this one, and 304 have a k_0-point of D above them.
- `g_a P = (a alpha : a : beta) = (alpha : 1 : beta/a)`, so
  `h(g_a P) = (alpha, (2 - alpha)/a^2)`.
  - This equals Q for a = 1, 4 (a^2 = 1).
  - It equals `(alpha, -(2 - alpha)) = -Q` for a = 2, 3 (a^2 = -1).
- Weighted sums:
  - With the integer lifts a = 1, 2, 3, 4 and weights a^2 = 1, 4, 9, 16, the
    sum is `Q - 4Q - 9Q + 16Q = 4Q`, exactly in E(k).
  - With the reduced weights 1, 4, 4, 1, it is `-6Q`, which differs from 4Q by
    `-10Q`, an element of 5E(k).
  - Either way the class in E(k)/5E(k) is that of 4Q. It is nonzero because
    `[78336](4Q) != O`.
- With weights a instead of a^2, the sum is `Q - 2Q - 3Q + 4Q = O`. This is the
  `weight-a` control.

## 5. Local algebra (geometry.tex:194-235)

- In Z[u], `((u+1)^5 - 1)/u = u^4 + 5u^3 + 10u^2 + 10u + 5`. This polynomial
  is Eisenstein at 5: the lower coefficients are divisible by 5, and the
  constant term is not divisible by 25. It stays Eisenstein over the
  unramified ring V.
- `u^4 + 5(1 + 2u + 2u^2 + u^3)` equals that polynomial in Z[u]. So
  `u^4/(-5) = 1 + 2u + 2u^2 + u^3 =: e` in `Z[zeta]`. These are exact integer
  identities.
- Hensel. Put `F(X) = e X^4 - 1`.
  - `F(1) = e - 1` lies in `(u)`, and `F'(1) = 4e` is a unit.
  - So there is a unique root rho with `rho = 1 mod u` in `Z_5[zeta]`.
  - Its residue modulo 5^6 is unique in `R_6 = (Z/5^6)[u]/(Phi_5(u+1))`. If
    `rho + d` is a second root there with `d` in `(u)`, then
    `d (4 rho^3 e + ...) = 0`, and the bracket is a unit, so `d = 0`.
- The checker finds rho by Newton's method in R_6. It verifies
  `e rho^4 = 1` and `rho = 1 mod u` (the constant coefficient is 1 mod 5).
  For `t = u rho` it verifies `t^4 = -5` in R_6.
- The Galois action:
  - `delta_c(u) = (1+u)^c - 1` defines a ring endomorphism of R_6, because
    `Phi_5(u+1)` divides `Phi_5((1+u)^c)` in Z[u].
  - The checker verifies `delta_c(t) = omega(c) t` in R_6, where
    `omega(c) = c^(5^5) mod 5^6` is the Teichmuller lift of c. That is,
    `delta(t)/t` is the fourth root of unity with residue `chi(delta) = c`, as
    in equation (eq:cyclotomic-uniformizer).
  - These checks hold modulo 5^6 only. The exact statements in Z_5[zeta]
    follow from Hensel's lemma as in the paper; the computation is a
    consistency check of the explicit residues, not a proof of them.
- The lifted point:
  - `V/5^6 = (Z/5^6)[x]/(M8)` is the Galois ring of degree 8 (M8 is monic and
    irreducible mod 5).
  - `Y_0` is the Teichmuller lift of `1/beta`. `X_0` is the unique root of
    `X^4 = 1 - Y_0^4` above `alpha/beta`; it exists by Hensel, since
    `4 (alpha/beta)^3 != 0`.
  - The checker verifies `X_0^4 + Y_0^4 = 1 mod 5^6` and the reductions.
  - It also checks that the four split points `(omega(c) X_0, omega(c) Y_0)`
    of Lemma `lem:splitting` satisfy the Fermat equation and reduce to
    `g_c P` in the chart Z = 1.
  - Traces and norms to Z/5^6 do not depend on the presentation or on the sign
    of beta. Two presentations, or the two signs, differ by a Galois
    conjugation of V. So these values are what the two implementations compare.
  - Both traces are 0 for a structural reason, which the independent
    implementation pointed out.
    - The Frobenius of k/k_0 sends beta to -beta. Its lift to V therefore
      sends `Y_0` to `-Y_0`, since the Teichmuller lift is multiplicative and
      `omega(-1) = -1`.
    - It sends `X_0` to `-X_0`, by uniqueness of the Hensel root above
      `-alpha/beta`.
    - So the trace from V to W(k_0) is 0 for both elements already.
    - The traces are therefore weak fingerprints. The norms (`N(Y_0) = 1068`,
      `N(X_0) = 2812` mod 5^6) carry the information.
    - The checks `X_0^4 + Y_0^4 = 1`, the reductions and the split points are
      done in each implementation's own presentation.

## 6. The twist control

For the twist `w^2 = 2s^4 + 1`:

- Over F_5 it has 2 points (a_1 = 4). So it fails the paper's
  `#E(F_5) = 4` and its Frobenius polynomial.
- It is isomorphic to E over k_0. The element 2 is a fourth power there:
  `2 = alpha^156 = mu^4` with `mu = alpha^39 = 3 alpha + 2 alpha^2 + 2 alpha^3`,
  and `s -> mu s` maps one curve to the other.
- So its k_0 and k counts are again 640 and 391680, and it has F_25 count 20.

The control is caught by three checks: the F_5 count, `h(D) not in E'`, and
`Q not in E'`. After the last of these, `check.py` reports the Q-dependent
checks as not evaluated instead of running them on an off-curve point. The
control is not caught by the k_0 and k group structure.

The nontrivial quadratic twist of E over k does remove the 5-torsion, and it
does have a model over k_0, though not in the family `w^2 = c(s^4 + 1)`.
The Codex review pointed this out, and the counts below were verified with
galois.

- Translated, E is `y^2 = X^3 + X`.
- `E': y^2 = X^3 + alpha X` is defined over k_0.
- Over k, `alpha = d^2` with d a non-square of k. So `E'_k` is the quadratic
  twist of `E_k` by d.
- Its counts are `#E'(k_0) = 674` and `#E'(k) = 389572 = 4 * 97393`. The
  latter has no 5-torsion, so `E'(k)/5E'(k) = 0`.

What is true is the narrower statement: every quadratic twisting parameter
taken from `k_0^x` becomes a square in k. This twist is not used as a control
here, because neither h nor Q is defined for it.

## 7. What is not proved here

The finite checks and these arguments cover only Lemma `lem:orbit` and the
explicit residues of section `sec:local-geometry`. They say nothing about:

- the K-theory (the class gamma and Proposition `prop:specialization`);
- the specialization criterion;
- the rest of the counterexample to Gersten's conjecture.

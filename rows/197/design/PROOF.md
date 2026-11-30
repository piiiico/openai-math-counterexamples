# Written arguments behind `check.py`

Source: `source/random.tex` (openai/math `fd4aeeb2ee4f`,
`preprints/A-Torsion-Free-Group-Algebra-That-Is-Not-Directly-Finite-October-4-2026/build/sections/random.tex`).
Notation follows the paper: q = 128, v = q^2+q+1 = 16513, p = (q+1)/v,
T = P ⊔ E with |E| = 7 and |T| = 16520.

Each section says which part is a finite computation (done exactly by both
implementations) and which part is a short written argument. Nothing here is
kernel-checked.

## 1. The plane (random.tex 14-25)

**Construction.** Let F = F_2[x]/(x^21+x^2+1) and α = x. The checkers verify
exactly that α has order 2^21 - 1 = 7^2 · 127 · 337. So F is a field of order
2^21 and α generates F^*. Let K ⊂ F be the subfield of order 2^7 = q, and let
Tr: F → K be y + y^q + y^(q^2). Put D0 = {i ∈ Z_v : Tr(α^i) = 0}.

**Lemma 1.** Put L_j = D0 + j for j ∈ Z_v. Then (Z_v, {L_j}) is the
projective plane PG(2, F_128): v points, v distinct lines, every line has
q+1 points, every point lies on q+1 lines, two distinct lines meet in exactly
one point, and two distinct points lie on exactly one line.

*Proof.* Let r(δ) be the number of ordered pairs (d, d') ∈ D0^2 with
d - d' = δ mod v. A point a lies on L_i and L_j exactly when a - i and a - j
lie in D0, so |L_i ∩ L_j| = r(j - i). In the same way, the number of lines
through two points a and b is r(a - b). Every point lies on |D0| lines (take
j = a - d for each d ∈ D0). **Finite computation:** |D0| = 129, r(0) = 129 and
r(δ) = 1 for every δ ≠ 0. This gives every claim, and the lines are distinct
because 1 < 129.

The plane is Desarguesian. α^v has order q - 1, so it generates K^*, and
i ↦ K^*α^i is a bijection from Z_v onto the 1-dimensional K-subspaces of F,
which is K^3. Let H = ker Tr. It is a 2-dimensional K-subspace, because
|D0| = 129 = (q^2-1)/(q-1) shows that Tr is nonzero. Then
L_j = {i : α^i ∈ α^j H}, so each L_j is the point set of the 2-dimensional
subspace α^j H. The v lines are distinct, so they are all v of the
2-dimensional subspaces. Only the incidence axioms are used later.

The independent implementation does not reuse this argument. It checks the
cyclic intersections with Python-int bitsets.

## 2. The concrete type table (random.tex 27-75)

Both implementations use the same explicit data:

- **Extras.** e_k ↔ k ∈ Z_7. The Fano lines are F_k = {k, k+1, k+3} mod 7, and
  D_k = Z_7 \ F_k.
- **Involution.** e_k ↔ point k for k = 0..6, and point 7+2i ↔ point 8+2i for
  i = 0..8252. This works because v - 7 = 16506 is even.
- **Type table** at m = 13, where a = a_13 = 419 and b = b_13 = 387.
  - In A, the i-th vertex with extra part D_k lies in line class (k·a + i) mod v,
    and x_A (extra part E) lies in class 7a mod v.
  - In B, the i-th vertex with extra part D_k lies in class (k·b + i) mod v.
  - Every other vertex has empty extra part.

Each D_k meets every class 0 or 1 times, so the counts differ by at most one as
the paper requires. At m = 13 no class holds more than one vertex with a
nonempty extra part. The paper's rule therefore holds with room to spare.

## 3. prop:types (random.tex 77-112)

**Lemma 2.** For vertices x in class j and x' in class j',
|S_x ∩ S_x'| = |L_j ∩ L_j'| + |X ∩ X'|, where X and X' are the extra parts.
Here |L_j ∩ L_j'| = 129 when j = j', and 1 otherwise.

*Proof.* P and E are disjoint. Lemma 1 gives the line term.

**Counting all ordered pairs.** Let c(j, X) be the number of vertices of a
given part Y in class j with extra part X, and N(X) = Σ_j c(j, X). The number
of ordered pairs (x, x') ∈ Y × Y' in the same class with parts (X, X') is
S(X, X') = Σ_j c_Y(j, X) c_Y'(j, X'). All remaining N_Y(X) N_Y'(X') - S(X, X')
pairs lie in distinct classes. By Lemma 2, the histogram of |S_x ∩ S_x'| over
all ordered pairs is

    hist[129 + |X ∩ X'|] += S(X, X'),   hist[1 + |X ∩ X'|] += N(X)N(X') - S(X, X').

The pairs number about 4.6 · 10^10 for A × A. Both checkers compute this
histogram exactly in this way, and they check that its total is |Y||Y'|.
**Finite computation:** in A × A the only even value is 136, with exactly one
pair (x_A, x_A). In A × B every value is odd. This is `eq:type-parity` for every
ordered pair, including x = x'.

The label balance (`eq:label-balance`) is counted letter by letter for all
16520 letters, from the lines and the extra parts. The size set is exactly
{129, 133, 136}.

## 4. The demand bound (random.tex 63-73)

The paper's sufficient condition is 7⌈a_m/v⌉ + 1 < m - 1 and
7⌈b_m/v⌉ < m - 1.

**Lemma 3.** Among m ≡ 1 (mod 4), the condition fails at m = 1, 5 and 9. It
holds for every m ≡ 1 (mod 4) with m ≥ 13.

*Proof.* For m ≥ 13 we have ⌈a/v⌉ ≤ a/v + 1. So the A bound follows from
7(129m - 1)/66052 + 8 < m - 1, which is m > 594461/65149 (about 9.125). The
B bound follows from 903(m-1)/66052 + 7 < m - 1, which is
m - 1 > 462364/65149 (about 7.097). For m ∈ {1, 5, 9} the A side reads
8 < m - 1 and fails. **Finite computation:** `check.py` confirms this for every
m ≡ 1 mod 4 up to 20000. The independent implementation confirms only that
the least such m is 13.

The explicit table of section 2 shows that the paper's condition is not
necessary. The block rule fits for m = 5, 9, 13 and 17 (unit tests).

## 5. Turn counts (random.tex 133-161)

Let n = vm, for both Y = A and Y = B, as in `eq:turn-count`. Write the counts
as a_m/v = k + ρ/v and b_m/v = k' + ρ'/v with 0 ≤ ρ, ρ' < v.

**Lemma 4.** Take any assignment that follows the paper's rule, meaning each
D is spread over the v classes with counts differing by at most one. Take any
m ≡ 1 (mod 4) and any reduced turn. Then

    |#{x ∈ Y : tbar, u ∈ S_x} - n p w(t,u)| ≤ C := 4(q+1) + (q+1)p = 8537349/16513 < 517.01.

*Proof.*

- **Both letters ordinary.** They lie on exactly one common line, so the count is
  m in A and m - 1 in B. The main term is n p/(q+1) = m, so the error is 0
  or -1.
- **Both letters extra, distinct.** They share exactly two members of 𝒟, so the
  count is 2a + 1 = np/2 + 1/2 in A and 2b = (n - v)p/2 in B. The errors are
  1/2 and -(q+1)/2 = -129/2.
- **One ordinary letter o and one extra letter e.** Exactly four members D of 𝒟
  contain e. In A, the count is the sum over the q+1 lines ℓ through o and the
  four D of c_D(ℓ), plus 1 when x_A's line passes through o. Each c_D(ℓ) is k
  or k + 1, so the count lies in [4(q+1)k, 4(q+1)(k+1) + 1]. Since
  4(q+1)a/v = np^2 - p, the main term is np^2 = 4(q+1)(k + ρ/v) + p. The error
  then lies in (-(4(q+1) + p), 4(q+1) + 1 - p]. In B, the same steps with
  4(q+1)b/v = np^2 - (q+1)p give an error in
  (-(4(q+1) + (q+1)p), 4(q+1) - (q+1)p].

All of these are at most C in absolute value. **Finite computation**, for the
explicit table at m = 13:

- The ordinary-extra counts are computed for all 16513 × 7 pairs, and the
  both-extra counts for all 42 ordered pairs.
- The exact error ranges are [-166794/16513, 179979/16513] in A and
  [-129/2, 163466/16513] in B.
- Both ranges lie within the bound C.

## 6. lem:word-decay (random.tex 178-221)

Split T into three classes. E is the set of extra letters. X is the seven
points paired with extras, so f = 4 exactly on X. R is the other v - 7
points. The weight w(t, u) depends only on whether tbar and u are ordinary.
Also tbar ∈ X for t ∈ E, tbar ∈ E for t ∈ X, and tbar ∈ R for t ∈ R. So the
mass of row t of M inside each class depends only on the class of t: the
partition is equitable. The quotient B, with rows and columns ordered
(E, X, R), is

    E: 7p^2,  6/(q+1)^2,  (v-7)/(q+1)^2
    X: 6/4,   7p^2,       (v-7)p^2
    R: 7p^2,  7/(q+1)^2,  (v-8)/(q+1)^2

**Finite computation** (every one of the 16520 rows, exact): the row values
(Mf)(t) are

| class of t | (Mf)(t) | f(t) | ratio |
| --- | --- | --- | --- |
| R (16506 rows) | q/(q+1) + 7p^2 + 21/(q+1)^2 = 71589573988/72026254783 | 1 | 0.99394 |
| E (7 rows) | q/(q+1) + 7p^2 + 18/(q+1)^2 = 214729767797/216078764349 | 1 | 0.99376 |
| X (7 rows) | 6/4 + (v+21)p^2 = 195474585/77908334 | 4 | 0.62726 |

Both of the paper's row bounds hold, and both are attained: the first on R,
the second on X. So the certificate constant is
λ = 71589573988/72026254783 < 1.

**Threshold.** With δ = -(1/4) log λ we have exp(-2δh) = λ^(h/2). So
4|T|λ^(h-1) ≤ λ^(h/2) is equivalent to (4|T|)^2 λ^(h-2) ≤ 1. Exact integer
comparison shows that the least such h is h0 = 3653, and λ < 1 makes the
condition monotone in h. So the proof of lem:word-decay gives `eq:word-decay`
for every h ≥ 3653, with δ = -(1/4) log λ ≈ 1.5203 · 10^-3. The proof's chain
1 ≤ f ≤ 4·1 actually gives the slightly better 1^T f = |T| + 21. The packet
keeps the paper's 4|T|.

**Perron root (context only).** B is entrywise positive, so its Perron root ρ
is its largest real eigenvalue. The Perron vector of B lifts to a positive
eigenvector of M that is constant on classes, so ρ(M) = ρ. A Sturm sequence
for det(xI - B), with exact rational coefficients, shows that floor(10^12 ρ) =
993316764030, so ρ ≈ 0.99331676403. The paper's f-certificate is therefore
about 6.2 · 10^-4 above the optimum (λ - ρ < 6.21 · 10^-4). The lemma does not need ρ.

## What is not covered

- The probabilistic parts of the section: conditioning on girth (random.tex
  223 onward), the bounded-path estimates in `patterns.tex`, and the final
  choice of a good outcome in `assembly.tex`.
- The packet does not produce the group, or a and b.
- m = 13 serves only for the deterministic step "Fix one such assignment"
  (line 74). The rest of the paper takes m much larger, and the table rule of
  section 2 needs 7a_m + 1 ≤ v (m ≤ 73) for its no-collision property. For
  larger m, the checkers' rule still follows the paper's rule, but classes can
  hold several extra parts.

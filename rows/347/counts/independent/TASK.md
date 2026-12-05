# Independent checker task: row 347, integral counts of "Hamiltonian Fixed Points Below the Stable Morse Number in Dimension Twenty-Two"

You are writing an independent verification program. Work only in this
directory. Read only the six TeX files here (`introduction.tex`, `morse.tex`,
`geometry.tex`, `dynamics.tex`, `counts.tex`, `handles.tex`; openai/math
commit fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb, directory
`preprints/Hamiltonian-Fixed-Points-Below-the-Stable-Morse-Number-in-Dimension-Twenty-Two-October-5-2026/build/`)
and this file. Do not look for, or read, any other checker or any file
outside this directory.

Write `independent_check.py` and `NOTES.md` (method, any deviations, any
place you think the TeX is wrong or ambiguous). Run it with

    uv run --no-project --python 3.13 --with-requirements ../requirements.txt python independent_check.py

(`../requirements.txt` pins sympy==1.14.0 and mpmath==1.3.0; you may use
only the standard library and those two).

## Rules

- Exact arithmetic only: integers, `fractions.Fraction`, exact polynomial
  identities. No floating point in any verdict.
- No `assert` in verification logic (must behave the same under
  `python -O`). Use explicit `if not ...: fail(...)`.
- Exit 0 only if every item holds and the printed summary hash equals the
  pinned hash (see "Hash pinning"); otherwise print `RESULT: fails`, exit 1.
  Never a traceback. An item whose prerequisite is missing (because an
  earlier item failed) must be reported as `skipped` in a comment line, and
  its verdict line printed as `fails`; do not let a `KeyError` stand in for
  a mathematical rejection.
- Support `--negative-control NAME` for the controls listed below. Each one
  must make its named item fail, print `RESULT: fails` and exit 1, in both
  `python` and `python -O`.
- Runtime under about 1 minute.

## Method requirement (independence)

The other implementation uses sympy (polynomials in a symbol m, sympy's
Smith normal form on small dense matrices, a gcd/lcm reduction for diagonal
relation matrices, and a minimal CW model of the torus for item S05). Use
different methods wherever practical:

- Write your own integer Smith normal form (row and column operations over
  Z) and use it for every invariant-factor computation, including the
  per-degree torsion groups at m = 1..5 (build the relation matrix as a
  diagonal integer matrix and run your general SNF on it, or use another
  exact method that is not a gcd/lcm pairing of diagonal entries; say which
  in NOTES.md).
- Represent quantities that depend on m as exact pairs (c0, c1) meaning
  c0 + c1 m, or as Fraction polynomials of your own; do not use sympy for
  them.
- For S05, compute H_*(S_p) from a triangulation of the torus that is
  invariant under the linear map of item S01 (for example the n x n grid on
  R^2/Z^2 with every square cut along the direction (1,1); check that the
  map permutes vertices, edges and triangles) and the cellular chain
  complex of the mapping torus of that simplicial automorphism, times the
  circle. Do not use a one-cell-per-dimension model of the torus.

## Conventions

- p in {2, 3}. E = C/(Z + iZ), Lambda_2 = Z + iZ with basis (1, i),
  Lambda_3 = Z + zeta_3 Z with basis (1, zeta_3), zeta_3^2 = -1 - zeta_3.
  `Z_p` is the integer matrix of multiplication by zeta_p on Lambda_p in
  that basis, columns = coordinates of the images of the basis vectors
  (so Z_2 = -I and Z_3 = [[0, -1], [1, -1]]).
- A finitely generated abelian group is a free rank plus a list of
  invariant factors (each > 1). "Generators" d(T) of a finite abelian group
  T is the number of invariant factors > 1 of its SNF.
- Homology of S_p (geometry.tex:48-57), CP^n (Z in even degrees 0..2n),
  CP^1 x CP^1 (ranks 1, 2, 1 in degrees 0, 2, 4) and Y (dynamics.tex:215-223)
  are the building blocks. The blow-up formula is geometry.tex:238-243:
  blowing up a center Z of complex codimension c adds H_{i-2j}(Z) for
  j = 1..c-1. X_m = CP^9 blown up along m copies of Z_2 = S_2
  (dim 2, codim 7) and m copies of Z_3 = S_3 x CP^1 x CP^1 (dim 4,
  codim 5). C_m = X_m x CP^1 and M_m = X_m x Y.
- Products: compute with the full integral Kunneth formula on cyclic
  summands (Z (x) Z = Z, Z (x) Z/k = Z/k, Z/a (x) Z/b = Z/gcd(a,b),
  Tor(Z/a, Z/b) = Z/gcd(a,b), Tor with a free summand is 0), not with a
  shortcut that assumes the factor is free.
- "Symbolic in m": every count below is an exact affine function c0 + c1 m.
  Derive it as such, and also confirm it at m = 1, 2, 3, 4, 5 by building
  the explicit groups and computing the SNF in each degree.
- Degree lists: the odd list is degrees 1+2j and the even list degrees 2+2j,
  j >= 1 (counts.tex:28-35, 82-86).

## Items (in this order; verdict "holds" or "fails")

S01 geometry.tex:16-29: for p = 2, 3, Z_p is integral with det 1 (so it
    preserves Lambda_p), Z_p^p = I and Z_p^k != I for 0 < k < p (sigma_p has
    order p), and k/p is not an integer for 0 < k < p (no nonidentity power
    of sigma_p has a fixed point, since it translates z by k/p, not a vector
    of Z + iZ).
S02 geometry.tex:121-127: the matrix of zeta_p - 1 is Z_p - I; for p = 2 it
    is -2I; for p = 3 it equals the printed [[-1, -1], [1, -2]], has
    determinant 3, coprime entries, and SNF diag(1, 3). For p = 2 the SNF is
    diag(2, 2).
S03 geometry.tex:104-120, 127-128: model the deck transformations as exact
    affine maps of R^4 = (z in basis (1, i), w in the basis of Lambda_p):
    a = (z + (1/p, 0), Z_p w), d = (z + (0, 1), w), t_lambda = (z, w + lambda).
    Check: a^p is translation by (1, 0) in z; a d = d a; a t_l a^-1 = t_{Z_p l};
    d t_l d^-1 = t_l. The abelianization of the group with generators
    a, d, t_1, t_2 and these relations (relation matrix over Z) is
    Z^2 plus the printed T_p: (Z/2)^2 for p = 2, Z/3 for p = 3.
S04 geometry.tex:130-141, 58: chi(E x E_p) = sum (-1)^k C(4, k) = 0; p chi(S_p) = 0
    gives chi(S_p) = 0; with ranks 1, 2, 2, 1 in degrees 0, 1, 3, 4 the rank in
    degree 2 is 2; total Betti number 8.
S05 (added) H_*(S_p) recomputed from S_p = (mapping torus of Z_p on the
    torus) x S^1 by an explicit cellular chain complex and SNF (see the
    method requirement) equals geometry.tex:50-57 for both p.
S06 geometry.tex:144-155, counts.tex:16-19: Z_2 has complex dimension 2,
    Z_3 = S_3 x CP^1 x CP^1 has dimension 4; the 3-torsion of Z_3 is Z/3 in
    degrees 1+2k and 2+2k with multiplicities 1, 2, 1 for k = 0, 1, 2
    (computed by Kunneth); b(S_2) = b(S_3) = 8 and b(Z_3) = 32.
S07 geometry.tex:62-71: Riemann-Roch on a genus-1 curve, h^0 = deg - g + 1 for
    deg > 2g - 2 = 0: a degree-3 bundle has 3 sections (an embedding in
    CP^2); subtracting one or two points leaves degrees 2 and 1, so each
    point lowers h^0 by exactly one; the Segre product of two copies of CP^2
    lies in CP^(3*3-1) = CP^8.
P01 geometry.tex:165-204: for all integers d >= 0, 0 <= e_a, e_b <= d and
    D >= 2d + 2: e_a + e_b + 1 <= 2d + 1 < D and 2 e_a <= 2d < D (check for
    d = 0..12, D = 2d+2..2d+40, and the linear argument); for d = 4 the
    final ambient space is CP^(2d+1) = CP^9, and dim Z_2, dim Z_3 <= 4.
B01 geometry.tex:346-348: with dim_C A = n, a center of codimension c (real
    dimension 2(n-c)) and k = 2n - i, Poincare duality sends
    H^(k-2j)(Z) to H_(2(n-c)-(k-2j))(Z) = H_(i-2c+2j)(Z), and j -> c - j maps
    {1..c-1} onto itself and turns the index into i - 2j. Check for all
    n = 2..12, c = 2..n, i = 0..2n, j = 1..c-1.
B02 geometry.tex:357-383, 274-275: d = 4, CP^9; codimensions 9-2 = 7 and
    9-4 = 5; shift ranges 1..6 and 1..4 (= 1..c-1); real codimension
    2c >= 4; 2m centers; the top shifted degree 2 dim Z + 2(c-1) equals
    2n - 2 = 16 <= 18 for both centers.
X01 counts.tex:21-22: b(X_m) = 10 + m(6*8 + 4*32) = 10 + 176m.
X02 counts.tex:36-42: (u+u^2+u^3+u^4)(1+2u+u^2) = u+3u^2+4u^3+4u^4+3u^5+u^6,
    where the first factor is sum_{r=1}^{c-1} u^r for Z_3 (computed from its
    codimension) and the second is the generating polynomial of the
    3-torsion multiplicities of Z_3 (from S06).
X03 counts.tex:25-35, 43-44: computing H_*(X_m) degree by degree,
    Tor H_(1+2j) and Tor H_(2+2j) are (Z/2)^(m a_j) + (Z/3)^(m q_j) with
    a = (2,2,2,2,2,2), q = (1,3,4,4,3,1) for j = 1..6, and there is no other
    torsion.
X04 (added) for X_m, C_m, M_m (real dimensions 18, 20, 22): H_0 = Z,
    H_1 = 0, rank H_i = rank H_(D-i), Tor H_i = Tor H_(D-1-i) (same invariant
    factors), and chi = 10, 20, 80 (no m term).
Y01 dynamics.tex:198-274: the half-turn of CP^1 (z -> -z in the chart at 0,
    and in the chart 1/z at infinity) fixes exactly 0 and infinity, so the
    downstairs half-turn fixes exactly the four centers {0,inf} x {0,inf};
    the circle weights there are (1,1), (1,-1), (-1,1), (-1,-1) in the order
    (0,0), (0,inf), (inf,0), (inf,inf); the relative weights beta - alpha
    are 0, -2, 2, 0 (+-2 exactly when the signs differ); at t = 1/2 the
    action e^(2 pi i alpha t) is (-1)^alpha, so it is the identity on each
    exceptional line and v -> -v in the normal direction; the time-one map
    of k/2 equals the time-1/2 map of the generator.
Y02 dynamics.tex:215-223, 276-280, counts.tex:61-62: blowing up four points
    (codimension 2, shift j = 1 only) of CP^1 x CP^1 gives ranks
    1, 0, 6, 0, 1, so e = (1, 6, 1).
Y03 (added) chi(Y) = 8 equals the Euler characteristic 4 * chi(CP^1) = 8 of
    the half-turn's fixed locus.
K01 morse.tex:186-193, counts.tex:46-50, introduction.tex:118-122: for
    (p, q) in {(2,3), (2,5), (3,5)} and 0 <= a, b <= 8, d((Z/p)^a + (Z/q)^b)
    computed by SNF equals max(a, b).
K02 counts.tex:54-62: the full Kunneth computation of C_m and M_m
    (m = 1..5) produces no Tor terms, and its torsion multiplicities are the
    convolutions (e * a), (e * q) with e = (1, 1) and e = (1, 6, 1).
K03 counts.tex:73-75, 82-86: for C_m, in both the odd and the even degree
    list, the 2-primary multiplicities / m are (2,4,4,4,4,4,2) (sum 24), the
    3-primary (1,4,7,8,7,4,1) (sum 32), and the generator counts / m
    (2,4,7,8,7,4,2) (sum 34).
K04 counts.tex:77-79, 82-86: the same for M_m: (2,14,16,16,16,16,14,2) (96),
    (1,9,23,31,31,23,9,1) (128), (2,14,23,31,31,23,14,2) (140).
K05 counts.tex:90-94: sum_i t_i(C_m) = 2*34m = 68m and sum_i t_i(M_m) =
    2*140m = 280m, where t_i is the generator count of Tor H_i computed in
    each degree separately.
K06 counts.tex:95-99: b(C_m) = 2 b(X_m), b(M_m) = 8 b(X_m),
    lambda = b + 2 sum t_i: lambda(C_m) = 20 + 488m, lambda(M_m) = 80 + 1968m.
K07 counts.tex:100-105: the per-prime totals of M_m are four times those of
    C_m (96 = 4*24, 128 = 4*32); relative to the 3-primary row the maximum
    adds 2m (C_m) and 12m (M_m) per parity; (12 - 4*2)m = 4m = (140 - 4*34)m.
K08 counts.tex:107-110, introduction.tex:152-154:
    lambda(M_m) - 4 lambda(C_m) = 2(280 - 4*68)m = 16m.
T01 counts.tex:4-11, 117-118, morse.tex:160-162: real dimensions 18, 20, 22
    (top nonzero degree of the computed homology, with H_D = Z), and
    20, 22 >= 9.
T02 counts.tex:114-120, morse.tex:160-169, 178, handles.tex:209-213: the index
    counts c_i = r_i + t_i + t_(i-1) of C_m (i = 0..20) sum to
    lambda(C_m) = 20 + 488m; c_0 = c_20 = 1 and c_1 = c_19 = 0; their
    alternating sum is chi(C_m) = 20.
T03 counts.tex:122-126, dynamics.tex:292-306, introduction.tex:138-146: four
    fixed components (Y01), each with lambda(C_m) critical points:
    4 (20 + 488m) = 80 + 1952m.
T04 counts.tex:131-137: (SM - Fix)/SM = 16m/(80 + 1968m) = m/(5 + 123m)
    (lowest terms), and m/(5+123m) >= 1/128 exactly when m >= 1 (over
    integers m >= 0); check symbolically and at m = 0..5.
T05 counts.tex:138-140: m = max{1, ceil((R-80)/1968)} gives 80 + 1968m >= R,
    for all R = k/8 with 1 <= k <= 80000 and all R = 80 + 1968k + e with
    1 <= k <= 200, e in {-1, -1/1000, 0, 1/1000} (exact ceilings).
T06 introduction.tex:37-52, main.tex:44-48: with delta = 1/128,
    1 - delta = 127/128 and 127(80 + 1968m) - 128(80 + 1952m) = 80(m - 1), so
    Fix <= (1 - delta) SM for every m >= 1, with equality at m = 1.
T07 (added) r(m) = m/(5+123m) is increasing (r(m+1) - r(m) =
    5/((5+123m)(128+123m)) > 0), r(1) = 1/128, and r(m) < 1/123 with limit
    1/123.
T08 (added) 4 chi(C_m) = chi(M_m) = 80.
R01 counts.tex:143-153: with b_i(F_p) = r_i + t^(p)_i + t^(p)_(i-1), where
    t^(p)_i counts the invariant factors of H_i divisible by p, the total
    Betti numbers of M_m are 80 + 1792m (p = 2), 80 + 1920m (p = 3) and
    80 + 1408m (p = 5, and characteristic 0), and the first two are below
    80 + 1952m for m >= 1.
R02 counts.tex:156-174: c_1 on {x} x E is 2 + (-1) = 1, so the grading is
    modulo 2; summing all odd degrees and all even degrees of M_m, each
    parity has 2-primary multiplicity 96m and 3-primary 128m, generator count
    128m (SNF of the aggregated group at m = 1..5); the bound is
    b(M_m) + 2(128m + 128m) = 80 + 1920m, which is 32m below 80 + 1952m.
M01 morse.tex:20-42: for finite sequences of length N = 1..8 with symbolic
    entries, summing rank C_i = rho_i + rank B_i + rank B_(i-1)
    (B_(-1) = B_(N-1) = 0) gives sum rank C_i = sum rho_i + 2 sum rank B_i;
    and for the S05 chain complexes, rank C_i = rho_i + rank B_i + rank B_(i-1)
    and rank B_i >= tau_i hold in every degree.
M02 morse.tex:59-70, 85-90, 116-119: Q(u,v) = -|u|^2 + |v|^2 restricted to
    |u|^2 + |v|^2 = T^2 equals T^2 - 2|u|^2, and its critical points have
    u = 0 (value T^2) or v = 0 (value -T^2) (solve the Lagrange system for
    (dim u, dim v) in {(1,1), (1,2), (2,1), (2,2)}); with T^2 > A both values
    lie outside [-A, A]; Q(u,v) - Q(u,(1-s)v) = s(2-s)|v|^2 >= 0 for
    0 <= s <= 1.
M03 morse.tex:137-157: on R <= |z| <= 2R with |h| <= K0 + L|z|,
    |d chi_R| <= C/R and 0 <= chi_R <= 1: L + (K0 + 2LR)(C/R) = L + C(K0/R + 2L);
    critical points satisfy c|z| <= L; and for R >= 1 with
    R > (L + C K0 + 2CL)/c, L + C(K0/R + 2L) < cR.
H01 handles.tex:69-82: with rank C_i = r_i + rank B_i + rank B_(i-1) and
    lambda = sum r_i + 2 sum t_i: sum rank C_i - lambda = 2 sum (rank B_i - t_i)
    (finite symbolic sequences, N = 1..8).
H02 handles.tex:27-65, 92-121, 174-184: for every D = 9..64: 3 - (D-1) < 0;
    the reversed 0- and 1-handles have indices D, D-1 and the reversed
    inserted 2/3 pair has original indices D-3, D-2, all >= 2; for
    2 <= i <= D-3, D - i >= 3, and i falls in exactly one of: (i >= 3 and
    D-1-i >= 3), i = 2, i = D-3 (whose reversed lower index D-(i+1) is 2);
    2 + 2 + 1 - (D-1) < 0; D - 1 >= 8.
D01 dynamics.tex:45-66: (L/T) * T * (T m) = L T m, and m <= L T m with
    0 < T < 1/L and m >= 0 forces m = 0 (since (1 - LT) m <= 0 and
    1 - LT > 0).

## Canonical summary (exact bytes)

```
family347 canonical summary v1
source_commit fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb
<ID> <verdict>                          (one line per item, in the order above)
value zeta_minus_one_p2 <4 ints>        Z_2 - I, row-major      (owner S02)
value zeta_minus_one_p3 <4 ints>        Z_3 - I, row-major      (S02)
value snf_p2 <2 ints>                   SNF diagonal of Z_2 - I (S02)
value snf_p3 <2 ints>                   SNF diagonal of Z_3 - I (S02)
value H_S2 <5 tokens>                   H_0..H_4 of S_2 from S05 (S05)
value H_S3 <5 tokens>                   H_0..H_4 of S_3 from S05 (S05)
value b_centers <b(Z_2)> <b(Z_3)>       (S06)
value b_X <c0> <c1>                     b(X_m) = c0 + c1 m (X01)
value tors_a <6 ints>                   a_1..a_6 (X03)
value tors_q <6 ints>                   q_1..q_6 (X03)
value chi <chi X> <chi C> <chi M>       (X04)
value H_Y <5 ints>                      ranks H_0..H_4 of Y (Y02)
value rel_weights <4 ints>              beta - alpha at the four centers (Y01)
value C_2primary <7 ints>               (K03)
value C_3primary <7 ints>               (K03)
value C_generators <7 ints>             (K03)
value C_sums <3 ints>                   (K03)
value M_2primary <8 ints>               (K04)
value M_3primary <8 ints>               (K04)
value M_generators <8 ints>             (K04)
value M_sums <3 ints>                   (K04)
value t_sums <C> <M>                    sum_i t_i / m (K05)
value lambda_C <c0> <c1>                (K06)
value lambda_M <c0> <c1>                (K06)
value gap <c0> <c1>                     lambda(M) - 4 lambda(C) (K08)
value index_counts_C <21 tokens>        c_0..c_20 of C_m, each "c0,c1" (T02)
value fix <c0> <c1>                     (T03)
value deficit_ratio <n0> <n1> <d0> <d1> (n0 + n1 m)/(d0 + d1 m) in lowest terms (T04)
value delta <r(1)> <limit>              as p/q (T07)
value lefschetz <4 chi(C)> <chi(M)>     (T08)
value field_betti <6 ints>              c0 c1 for p = 2, p = 3, p = 5 (R01)
value floer <c0> <c1> <g>               bound c0 + c1 m and gap g m (R02)
end
```

A homology token is `0` for the zero group, `r` for Z^r with no torsion,
and `r+f1.f2...` for Z^r plus torsion with invariant factors f1 | f2 | ...
(each > 1; for example `2+2.2` is Z^2 + (Z/2)^2). Profiles are the
multiplicities divided by m, for j from 1 to the last nonzero entry.
Rationals are printed as `p/q` in lowest terms (or `n` when integral),
separated by single spaces, with no trailing spaces. A value whose owning
item fails is printed as `missing`. After the block print
`summary_sha256 = <sha256 of the block bytes, each line ending in \n>`, then
`RESULT: holds` or `RESULT: fails`.

## Hash pinning

Pin the hash your program computes in a constant `PINNED_SUMMARY_SHA256`
only after every item holds. Report the hash in NOTES.md.

## Negative controls

Each mutates one hypothesis or one stated comparison value; the named item
is the intended rejection and must fail (others may fail too):

- `zeta6-action`: for p = 3 use multiplication by zeta_6 = 1 + zeta_3 in
  place of zeta_3 everywhere (intended: S02).
- `blowup-c-shifts`: blow-up shifts j = 1..c instead of 1..c-1, for every
  blow-up including Y (intended: X01).
- `drop-P1xP1`: Z_3 = S_3 without the CP^1 x CP^1 factor; its codimension
  is then derived from its dimension (intended: X02).
- `sum-primes`: generator count of a finite group = number of cyclic
  summands of prime-power order (no Chinese-remainder merging), in every
  place generator counts are computed (intended: K08).
- `mod2-grading`: in lambda and in sum_i t_i, take generator counts of the
  aggregated odd-degree and even-degree torsion instead of degree by degree
  (intended: K05).
- `delta-127`: comparison value 1/127 in place of 1/128 in T04 (intended:
  T04).

For each control print the line `# intended rejection: <ID> fails` when
the named item fails (or `... DID NOT FAIL` otherwise).

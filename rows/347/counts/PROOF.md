# Written arguments that extend the finite checks

`check.py` computes each item exactly. Some items are computed symbolically
in m, some at finitely many values, and many check only the counting or
algebra inside a step whose topological or analytic premises come from the
source. This file gives the short arguments that extend the finite checks to
the full statements. They are written proofs, not machine-checked proofs.
The premises each item takes from the source are listed in its `premises`
field in `identities.json`; they are not proved here.

## 1. The surface homology (S03, S04, S05)

**Bridges for S03 and S04.** pi_1(S_p) is the deck group of the universal
cover C^2 -> S_p, and H_1(S_p) is its abelianization (Hurewicz). So the
abelianized presentation of S03 gives H_1, given the source's description
of the deck group (N02). In S04, rank H_1 = 2 comes from S03, and
H_0 = H_4 = Z because S_p is a closed, connected, oriented 4-manifold.

**The mapping-torus model (S05).**

Write z = x + iy with x, y in R/Z, so E = (R/Z)_x x (R/Z)_y. The generator
sigma_p acts by (x, y, w) -> (x + 1/p, y, zeta_p w) and leaves y alone. So

    S_p = [(R/Z)_x x E_p] / <sigma_p>  x  (R/Z)_y.

In the first factor, (R/Z)_x x E_p modulo the order-p map equals
(R x E_p) modulo the single map (x, w) -> (x + 1/p, zeta_p w), because the
p-th power of that map is (x + 1, w). This is the mapping torus of
multiplication by zeta_p on E_p. Its action on H_1(E_p) = Lambda_p is the
matrix Z_p, and on H_0 and H_2 it is 1 and det Z_p = 1.

The direction of the monodromy depends on the gluing convention. With
T(f) = [0,1] x F / (1, w) ~ (0, f(w)) and x rescaled by p, the quotient
above identifies (1, zeta_p w) with (0, w), that is (1, w') with
(0, zeta_p^{-1} w'). So it is T(zeta_p^{-1}); reversing the circle
coordinate gives T(zeta_p). The two complexes differ by
1 - Z_p^{-1} = -Z_p^{-1}(1 - Z_p) in place of 1 - Z_p, and the unimodular
factor -Z_p^{-1} does not change the Smith factors. So both give the same
homology. `check.py` uses 1 - Z_p.

The homology of a mapping torus T(f) depends only on the homotopy class of
f. By cellular approximation f is homotopic to a cellular map g of the
minimal CW torus (one 0-cell, two 1-cells, one 2-cell). That complex has
zero boundary maps, so the chain map g_# equals the homology map: 1, Z_p,
det Z_p. The cellular chains of T(g) are the mapping cone of 1 - g_#, with
T_n = C_n + C_{n-1} and d(x, y) = (dx + (1 - g)y, -dy). The product with the
circle is the tensor product with the circle's complex Z <- Z (boundary 0).
`check.py` builds these matrices, checks d^2 = 0 and computes each homology
group by Smith normal form. This route uses neither duality nor the
universal coefficient theorem, so it cross-checks S03 and S04.

**Torsion from the Smith normal form of a boundary matrix.** Let
d_n: C_n -> C_{n-1} and d_{n+1}: C_{n+1} -> C_n be maps of finitely
generated free abelian groups. The image of d_n is a subgroup of a free
group, so it is free, and C_n = ker d_n + S with S isomorphic to im d_n.
Since im d_{n+1} lies in ker d_n,
C_n / im d_{n+1} = (ker d_n / im d_{n+1}) + S with S free. So the torsion
of H_n equals the torsion of the cokernel of d_{n+1} as a map into C_n,
which the Smith normal form of d_{n+1} gives. The free rank of H_n is
rank ker d_n - rank d_{n+1}.
`independent/independent_check.py` reaches the same groups from a
triangulated torus (see `independent/NOTES.md`).

## 2. Generator counts for distinct primes (K01)

Let T = (Z/p)^a + (Z/q)^b with p != q prime. Its p-part (Z/p)^a needs a
generators (it is an F_p-vector space of dimension a), and T maps onto it,
so d(T) >= max(a, b). Pair the summands: for i <= min(a, b),
Z/p + Z/q = Z/pq by the Chinese remainder theorem. This writes T as a sum of
max(a, b) cyclic groups, so d(T) <= max(a, b). For p = q there is no
pairing and d(T) = a + b. `check.py` confirms both statements by Smith
normal form for a, b <= 8.

## 3. Why the counts hold for every m >= 1 (X01 to K08, T02 to R02)

Every group is a finite direct sum of the building blocks, each taken a
number of times that is a constant or m (m copies of each center). So every
free rank and every multiplicity of Z/2 or Z/3 is an affine form c0 + c1 m
with integer coefficients, and `check.py` computes these forms exactly.
Torsion comes only from the 2m centers, so every torsion multiplicity has
c0 = 0. In a fixed degree the generator count is the larger of the 2-rank
a m and the 3-rank q m (section 2), which equals max(a, q) m for every
m >= 0. `check.py` takes this maximum by requiring one form to dominate the
other for all m >= 1 (compare at m = 1 and compare slopes). The sums over
degrees, lambda, the gap and the field and cyclic bounds are then affine
forms, and identities between affine forms hold for every m. The checks at
m = 1..5 build the explicit groups and compute every generator count by
Smith normal form. They confirm the evaluation of the maximum; they are not
needed for the symbolic statements.

## 4. The choice of m for a given R (T05)

Let R > 0 and m = max{1, ceil((R - 80)/1968)}. Then m >= ceil((R - 80)/1968)
>= (R - 80)/1968, so 80 + 1968m >= R. The sampled values in T05 include
R near and at the thresholds 80 + 1968k.

## 5. The Lefschetz check (T08)

At a critical point x of h_j, the fixed point of Phi_eps = psi^eps g has
d Phi_eps = exp(eps A^+) on the tangent block and -exp(eps A^-) on the
normal block (dynamics.tex:152-175). Its Lefschetz index is the sign of
det(I - d Phi_eps). The normal block gives det(I + exp(eps A^-)), which is
positive for small eps because it tends to det(2I). The tangent block gives
det(I - exp(eps A^+)), which has the sign of det(-A^+) = det(A^+) (even
dimension) for small eps. Since omega(A^+ u, v) = Hess h_j(u, v), the sign
of det A^+ is the sign of det Hess h_j, that is, (-1) to the Morse index.
So the signed count over the fixed points is 4 chi(C_m). The Lefschetz
number of a Hamiltonian diffeomorphism, which is isotopic to the identity,
is chi(M_m). The packet checks the resulting identity 4 chi(C_m) =
chi(M_m) = 80. This is a consistency check of the counts. It does not prove
the fixed-point count. Y03 is the same check for g_Y on Y: chi(Y) = 8
equals chi of four projective lines.

## 6. Linear inequalities and reindexing for every dimension (P01, B01, H02)

B01: for c >= 2 the map j -> c - j sends {1, ..., c-1} into itself and is
its own inverse, so it is a bijection of that set. Substituting gives
i - 2c + 2(c - j) = i - 2j. So the sum of H_{i-2c+2j}(Z) over j equals the
sum of H_{i-2j}(Z) over j, for every n, c and i. The loops in `check.py`
are instances.

P01: (2d + 1) - (e_a + e_b + 1) = (d - e_a) + (d - e_b) >= 0 and
2d - 2e >= 0 for 0 <= e <= d, and D >= 2d + 2 gives 2d + 1 < D. The loops in
`check.py` are instances.

H02: each condition is linear in D. For D >= 9: 3 - (D - 1) = 4 - D < 0;
2 + 2 + 1 - (D - 1) = 6 - D < 0; D - 1 >= 8; the reversed indices D, D - 1,
D - 2, D - 3 are at least 6. For 2 <= i <= D - 3 we have D - i >= 3. If
i = 2 the case is the special one; if i = D - 3 the reversed pair has lower
index D - (i + 1) = 2; these differ because D - 3 >= 6 > 2. Otherwise
3 <= i <= D - 4, so i >= 3 and D - 1 - i >= 3. So the three cases are
disjoint and cover the range. The loop over D = 9..64 illustrates this.

## 7. The deficit ratio (T04, T06, T07)

r(m) = 16m/(80 + 1968m) = m/(5 + 123m). Then
r(m) - 1/128 = 5(m - 1)/(128(5 + 123m)), whose denominator is positive for
m >= 0, so r(m) >= 1/128 exactly when m >= 1. Also
r(m + 1) - r(m) = 5/((5 + 123m)(128 + 123m)) > 0 and
1/123 - r(m) = 5/(123(5 + 123m)) > 0. So r increases from r(1) = 1/128
toward 1/123 and never reaches it.

The quantifiers matter here. For a bound required at **every** integer
m >= 1, the largest delta is the minimum of r, which is r(1) = 1/128; the
printed value is attained at m = 1. The theorem's conclusion is
existential: for every R some member has SM >= R and satisfies the bound.
For that conclusion, the same counts give every 0 < delta < 1/123:
r(m) >= delta holds exactly when m(1 - 123 delta) >= 5 delta, that is
m >= 5 delta/(1 - 123 delta). So take
m = max{1, ceil((R - 80)/1968), ceil(5 delta/(1 - 123 delta))}. The value
1/123 is the supremum and is not attained. T07 checks the smallest such m
for five sample values of delta. This is an observation about this family,
not a correction, and it says nothing about other examples.

## 8. The general forms of the Morse, handle and short-period algebra (M01, H01, M02, M03, D01)

**M01 and H01.** Let C be a finite chain complex of finitely generated free
abelian groups, with Z_i = ker d_i, B_i = im d_{i+1} in C_i,
rho_i = rank H_i and tau_i the minimal number of generators of Tor H_i.
Rank-nullity for d_i gives rank C_i = rank Z_i + rank B_{i-1}, and
rank Z_i = rho_i + rank B_i. So rank C_i = rho_i + rank B_i + rank B_{i-1}.
The groups are zero outside finitely many degrees, so summing over all i
counts each rank B_i twice: sum rank C_i = sum rho_i + 2 sum rank B_i.
The torsion of Z_i/B_i is generated by at most rank B_i elements (Smith
normal form of B_i in Z_i), so rank B_i >= tau_i. With rho_i = r_i and
tau_i = t_i, the excess identity of H01 is
sum rank C_i - lambda = 2 sum (rank B_i - t_i), with every summand >= 0.
The symbolic checks at lengths 1..8 are instances.

**M02.** Let u in R^a and v in R^b with a, b >= 0, Q = -|u|^2 + |v|^2 and
the sphere G = |u|^2 + |v|^2 - T^2 = 0 with T > 0. On the sphere,
Q = T^2 - 2|u|^2. A critical point of Q on the sphere satisfies
grad Q = lam grad G, that is (1 + lam) u = 0 and (1 - lam) v = 0. If
lam is not +-1, then u = 0 and v = 0, which is not on the sphere. If
lam = -1, then v = 0, |u| = T and Q = -T^2; this branch exists only when
a >= 1. If lam = 1, then u = 0 and Q = T^2; this branch exists only when
b >= 1. An empty block removes its branch, which is the source's "when
those loci exist". For the homotopy, with 0 <= s <= 1,
Q(u, v) - Q(u, (1-s)v) = (1 - (1-s)^2)|v|^2 = s(2 - s)|v|^2 >= 0, and the
squared norm drops by the same amount. `check.py` checks the factored
equations in four signatures and this difference symbolically.

**M03.** With ||dh|| <= L and ||dQ(z)|| >= c|z|, the reverse triangle
inequality gives ||d(Q + h)|| >= c|z| - L > 0 for |z| > L/c, so the
critical points lie in |z| <= L/c. On the annulus R <= |z| <= 2R,
||d(chi_R h)|| <= ||d chi_R|| |h| + chi_R ||dh|| <= (C/R)(K_0 + 2LR) + L,
which is L + C(K_0/R + 2L). For R >= 1 this is at most L + C K_0 + 2CL, so
any R with R >= 1, R > L/c and cR > L + C K_0 + 2CL gives
||dQ|| - ||d(chi_R h)|| > 0 there. These are premises and an explicit
threshold for "sufficiently large R"; the source states no threshold.

**D01.** For every L > 0 and 0 < T < 1/L we have 0 < LT < 1. The step
gives m <= LTm, so (1 - LT) m <= 0, and m >= 0 (a maximum of norms) gives
m = 0. Observation: since y is T-periodic, also
|y(t) - y(t_0)| <= m min(|t - t_0|, T - |t - t_0|), and the integral of
min(s, T - s) over a period is T^2/4 (checked in D01). So the same step
gives m <= LTm/4, and tau = min(eta, 4/L) would also do. The lemma needs
only some tau > 0, so this is a valid but loose constant, not an error.

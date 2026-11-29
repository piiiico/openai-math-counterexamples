# Written proof: no square-root violation on at most 11 variables

This file holds the written mathematics of the packet. The finite facts it
uses are labelled (C1) to (C3). `check.py` verifies them, and the
independent implementation in `independent/` verifies them by other routes.
Nothing here is kernel-checked.

## Notation

- The cube is {-1,1}^n with the uniform measure, and X is uniform on it.
- For f : {-1,1}^n -> R and S a subset of [n], put
  chi_S(x) = prod_{i in S} x_i and fhat(S) = E[f(X) chi_S(X)].
  The degree deg f is the largest |S| with fhat(S) != 0, and constants have
  degree 0. This is the convention of the source,
  `source/00-introduction.tex:7-13`.
- s_n(x) = x_1 + ... + x_n, and L(f) = sum_i fhat({i}) = E[f s_n]. This is
  the signed singleton sum of the source theorem
  (`00-introduction.tex:23-34`).
- A function is Boolean if it takes values in {-1,1}.
- D(n,d) is the set of Boolean functions on n variables of degree at most d.
- A(n,d) = max { L(f) : f in D(n,d) }. A(n,d) >= 1 for d >= 1 (take f = x_1),
  and A(n,d) = A(n,n) for d > n.
- M_n = E|s_n|. In closed form, M_n = 2^-n sum_w C(n,w) |n - 2w|.
- For a nonconstant f, ratio(f) = L(f)/sqrt(deg f). R_n is the maximum of
  ratio(f) over the nonconstant Boolean functions on n variables.
- For a rational x and a grid step g > 0, floor_g(x) = g * floor(x/g).

The question is the smallest n with R_n > 1. Row 192 of the destination
repository checks R_n = 1 for n <= 4 by exhausting every nonconstant truth
table.

## Elementary facts

**Lemma 0 (restrictions and dummy variables).**
(a) Fixing one coordinate of f in D(n,d) gives a function in D(n-1,d).
(b) Adding a dummy variable keeps the degree and L. Hence
A(n,d) <= A(n+1,d).

*Proof.* (a) Substituting x_i = b into the multilinear representation of f
gives a multilinear polynomial in the other variables, of degree at most d.
The representation of a function on the cube is unique, so this is the
representation of the restriction. (b) The representation does not change.

**Lemma 1 (signs; the source's remark at `00-introduction.tex:36-40`).**
Replacing x_i by -x_i negates fhat({i}). It keeps every other singleton
coefficient and the degree. So the signed and the absolute singleton sums
have the same maximum over each D(n,d), and every bound below on L also
bounds sum_i |fhat({i})|.

**Lemma 2 (granularity).** If f is Boolean and deg f <= d with d >= 1, then
every fhat(S) is an integer multiple of 2^(1-d). In particular L(f) is a
multiple of 2^(1-d), and A(n,d) is too.

*Proof.* Put g = (1 - f)/2, which takes values in {0,1}, and
y_i = (1 - x_i)/2 in {0,1}. Write g = sum_T c_T prod_{i in T} y_i as a
multilinear polynomial in y. Moebius inversion on the Boolean lattice gives
c_T = sum_{U subset T} (-1)^{|T| - |U|} g(1_U), an integer. The changes of
variables y = (1 - x)/2 and x = 1 - 2y are inverse affine maps, and each maps
multilinear polynomials of degree at most k to multilinear polynomials of
degree at most k. Representations are unique, so the y-degree of g equals
its x-degree, which is at most d. Hence c_T = 0 for |T| > d, and
g = sum_{|T| <= d} c_T 2^(-|T|) prod_{i in T} (1 - x_i). Expanding, every
x-coefficient of g lies in 2^(-d) Z. Finally fhat(S) = [S empty] - 2 ghat(S)
lies in 2^(1-d) Z.

**Corollary 3 (degree one).** A Boolean f of degree 1 is +-x_i for some i.
So L(f) = +-1 and ratio(f) <= 1, with equality for the dictator x_i.

*Proof.* By Lemma 2 every coefficient is an integer. By Parseval the squares
sum to 1. So exactly one coefficient is +-1 and the rest vanish. Degree 1
puts that coefficient on a singleton.

## The certificate bound

**Lemma 4 (dual certificate).** Let d < n. Let y_k be reals for
d < k <= n, and put p = sum_k y_k e_k with e_k = sum_{|S| = k} chi_S. Every
f : {-1,1}^n -> [-1,1] with fhat(S) = 0 for all |S| > d satisfies
L(f) <= E|s_n - p|. Taking y = 0 gives L(f) <= M_n.

*Proof.* E[f e_k] = sum_{|S| = k} fhat(S) = 0 for every k > d, so
E[f p] = 0. Hence L(f) = E[f s_n] = E[f (s_n - p)] <= E|s_n - p|, because
|f| <= 1.

This is weak duality for the linear-programming relaxation that replaces
"Boolean" by "values in [-1,1]". Only weak duality is used.

**Evaluation.** e_k(x) depends only on the number w of coordinates of x
equal to -1. It equals the Krawtchouk value
K_k(w) = sum_j (-1)^j C(w,j) C(n-w,k-j), because chi_S(x) = (-1)^{|S cap N|}
for the set N of -1 coordinates, and C(w,j) C(n-w,k-j) sets S of size k
meet N in j points. Hence

    E|s_n - p| = 2^-n sum_{w=0}^{n} C(n,w) | n - 2w - sum_k y_k K_k(w) |,

an exact rational when the y_k are rational. `check.py` uses this formula.
The independent implementation evaluates p at every point of the cube from
the definition of e_k instead.

**(C1)** `certificate.json` lists, for every 2 <= d < n <= 12, rational y_k
with k odd and d < k <= n, and a value B(n,d). Each B(n,d) equals E|s_n - p|
exactly. Put B(n,n) = M_n. By Lemma 4, A(n,d) <= B(n,d) for 2 <= d <= n <= 12.

The certificates come from `make_certificate.py`. It solves the L1
regression min_y E|s_n - p| exactly, by enumerating the vertices of the
symmetric problem in rational arithmetic. Optimality is not needed for
soundness: any y gives a valid bound. Restricting to symmetric p with odd k
loses nothing. The value E|s_n - p| does not change when the coordinates of p
are permuted, or when p is replaced by -p(-x), because s_n is symmetric and
odd. By convexity of the absolute value, averaging p over these maps does not
increase it. The average lies in the span of the e_k with k odd and k > d. On
that span the vertex enumeration finds the exact minimum, since the odd
columns K_k(w), w < n/2, have full column rank. The independent
implementation confirms optimality another way: for each entry it exhibits a
feasible f with L(f) equal to the bound.

## The averaging bound

**Lemma 5 (averaging).** For n >= 2 and d >= 1,
A(n,d) <= (n/(n-1)) A(n-1,d).

*Proof.* Let f be in D(n,d). For i in [n] and b in {-1,1}, let f_{i,b} be
the restriction x_i = b, a function of the other n-1 coordinates. For j != i,
its j-th singleton coefficient is fhat({j}) + b fhat({i,j}). Averaging over b
gives (L(f_{i,1}) + L(f_{i,-1}))/2 = L(f) - fhat({i}). Summing over i gives

    (n-1) L(f) = sum_i (L(f_{i,1}) + L(f_{i,-1}))/2 <= n A(n-1,d),

because each f_{i,b} is in D(n-1,d) by Lemma 0.

## The exact computation at (n,d) = (7,3)

The certificate bound at (7,3) is B(7,3) = 7/4, and the averaging bound is
(7/6)(3/2) = 7/4. Both exceed sqrt 3, so (7,3) is computed exactly.

**Lemma 6 (extension).** Let d >= 1. Write f_- and f_+ for the restrictions
of a function f on n+1 variables to x_{n+1} = -1 and x_{n+1} = +1. Then
f -> (f_-, f_+) is a bijection from D(n+1,d) onto the pairs (g,h) in
D(n,d) x D(n,d) with ghat(S) = hhat(S) for every |S| = d. Moreover

    L(f) = (L(f_-) + L(f_+))/2 + (E f_+ - E f_-)/2,   E f = (E f_- + E f_+)/2.

*Proof.* f = (f_+ + f_-)/2 + x_{n+1} (f_+ - f_-)/2. For S a subset of [n],
fhat(S) = (hhat(S) + ghat(S))/2 and fhat(S union {n+1}) = (hhat(S) - ghat(S))/2,
with g = f_-, h = f_+. If f has degree at most d, both vanish for |S| > d,
so g and h are in D(n,d), and the second vanishes for |S| = d. Conversely,
if g and h are in D(n,d) and agree on all |S| = d, then fhat vanishes on
every set of size above d. The formulas for L and E follow from these
coefficients.

**Lemma 7 (odd reduction).** If d is odd, then
A(n+1,d) = max { E[g (1 + s_n)] : g in D(n,d) }.

*Proof.* For g on n variables put g'(x) = -g(-x). Then
g'hat(S) = -(-1)^{|S|} ghat(S). So g' agrees with g on every odd |S|,
including |S| = d, and L(g') = L(g), E g' = -E g, and g' is in D(n,d)
whenever g is.

(>=) Given g in D(n,d), Lemma 6 makes the f with f_- = g', f_+ = g a member
of D(n+1,d). Its L is (2 L(g) + 2 E g)/2 = E[g (1 + s_n)].

(<=) For f in D(n+1,d), Lemma 6 and E[f_- (s_n - 1)] = E[f_-' (1 + s_n)]
(substitute x -> -x) give

    L(f) = (E[f_+ (1 + s_n)] + E[f_- (s_n - 1)])/2
         = (E[f_+ (1 + s_n)] + E[f_-' (1 + s_n)])/2,

an average of two values of the right-hand side.

**Computation.** Apply Lemma 7 with n = 6 and d = 3, then Lemma 6 to write
each g in D(6,3) as a pair (g_-, g_+) from D(5,3) with equal degree-3 parts:

    E[g (1 + s_6)] = (L(g_-) + L(g_+) + 2 E g_+)/2.

So A(7,3) is the maximum, over the classes of D(5,3) with equal degree-3
coefficients, of (max L + max (L + 2E))/2 within the class. D(5,3) itself is
built from D(4,3) by Lemma 6, and D(4,3) is the set of truth tables on four
variables with fhat([4]) = 0.

**(C2)** D(4,3) has 12,870 elements in 769 classes. D(5,3) has 807,980
elements in 155,865 classes, so D(6,3) has 16,750,860 elements. The maxima
are A(5,3) = 3/2 (max L), A(6,3) = 3/2 (Lemma 7: max of L + E over D(5,3)),
and A(7,3) = 3/2. Majority of three bits, of degree 3 and L = 3/2, attains all
three.

The independent implementation enumerates D(5,3) inside a scan of all 2^32
truth tables. It builds D(6,3) explicitly and checks the degree of each
member with a 64-point Walsh transform. It then computes A(7,3) from Lemma 6
alone, as the maximum over the degree-3 classes of D(6,3) of
(max (L - E) + max (L + E))/2, without Lemma 7.

## Assembly

Define U(n,d) for n >= 1 and d >= 1 by:

- U(n,d) = U(n,n) for d > n;
- U(n,1) = 1 and U(1,d) = 1;
- for n >= 2 and 2 <= d <= n,
  U(n,d) = floor_{2^(1-d)} min { B(n,d), (n/(n-1)) U(n-1, min(d, n-1)), X(n,d) },
  with X(7,3) = 3/2 from (C2) and no X term otherwise.

**Claim.** A(n,d) <= U(n,d) for n <= 12.

*Proof.* Induction on n. A(n,1) = 1 by Corollary 3, and A(1,d) = 1. For
n >= 2 and 2 <= d <= n, A(n,d) is at most each applicable term: B(n,d) by
(C1), the averaging term by Lemma 5 with the induction hypothesis, and
X(7,3) by (C2) when (n,d) = (7,3). A(n,d) lies in
2^(1-d) Z by Lemma 2, so it is at most the floor of their minimum. For
d > n, A(n,d) = A(n,n).

**(C3)** U(n,d)^2 <= d for every 2 <= d <= n <= 11, with equality only at
(n,d) = (11,4), where U(11,4) = 2. At n = 12 the inequality holds for every
d except d = 5, where U(12,5) = 9/4 and (9/4)^2 = 81/16 > 5.

**Theorem.** For every 1 <= n <= 11 and every nonconstant Boolean f on n
variables, L(f) <= sqrt(deg f). Equality holds for the dictators. Hence
R_n = 1, so R_n^2 = 1, attained by f = x_n.

*Proof.* Let d = deg f. If d = 1, use Corollary 3. If d >= 2, then
L(f) <= A(n,d) <= U(n,d) <= sqrt d by the Claim and (C3).

By Lemma 1 the same holds for sum_i |fhat({i})|. So a Boolean function
witnessing the source theorem with any C >= 1 has at least 12 variables.

**Equality.** For n <= 10, L(f) = sqrt(deg f) holds only for the dictators
f = x_i. Indeed (C3) is strict for n <= 10, so every f of degree d >= 2 has
L(f) < sqrt d, and among degree-1 functions only x_i has L = 1. At n = 11
the bound U(11,4) = 2 leaves open a degree-4 function with L(f) = 2.

**Corollary (degrees 2 and 3, all n).** A(n,2) = 1 for every n >= 1, and
A(n,3) = 3/2 for every n >= 3.

*Proof.* The lower bounds come from x_1 and from majority of three bits.
For d = 2 and n >= 3, take y_k = -1 for every odd k >= 3 in Lemma 4, as the
certificates in `certificate.json` do. Then s_n - p is the sum of chi_S over
all odd |S|, which equals (prod_i (1 + x_i) - prod_i (1 - x_i))/2. This is
2^(n-1) at the all-ones point, -2^(n-1) at the all-minus-ones point, and 0
elsewhere. So E|s_n - p| = 1 and A(n,2) <= 1. For n <= 2, A(n,2) <= M_2 = 1.
(Lemma 5 gives a second route: A(3,2) <= 1, and for n >= 4,
A(n,2) <= floor_{1/2}(n/(n-1)) = 1 since n/(n-1) < 3/2.) For d = 3: A(n,3) <= A(7,3) = 3/2 for n <= 7 by Lemma 0(b),
and for n >= 8 Lemmas 2 and 5 give
A(n,3) <= floor_{1/4}((n/(n-1))(3/2)) = 3/2, since (n/(n-1))(3/2) < 7/4.

This is the d = 2, 3 case of the majority bound L(f) <= B_d, since B_2 = 1
and B_3 = 3/2. The source credits it to Kudin and Pasalic
(`00-introduction.tex:61-62`, `bibliography.tex:27-32`). Their paper was not
read for this packet. The argument above is independent of it, apart from
the finite computation (C2).

**Remark (the first open case).** At n = 12, (C3) leaves one case. A
Boolean f on 12 variables with ratio(f) > 1 must have degree 5 and
L(f) = 9/4, with ratio(f)^2 = 81/80. Indeed L(f) is a multiple of 1/16 in
(sqrt 5, U(12,5)] = (2.236..., 2.25]. Here B(12,5) = 331/144 and the
averaging bound is (12/11)(17/8) = 51/22. Neither excludes 9/4. The packet
does not decide this case.

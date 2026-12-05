# Written arguments for the row 195 ledger

This file gives the short arguments that extend the exact checks in
`check.py` and `independent/independent_check.py` from the finite cases
they run (fixed numbers of symbols, finite ranges of n) to the general
statements. It does not prove the paper's theorem. The geometric inputs
named as premises in `identities.json` (the ramification formula, the
projection formula, additivity of e_c, Riemann-Roch, Bogomolov, the Hodge
index theorem, Noether's formula, the Grothendieck-group identity) are used
as stated in the source.

## 1. The lattice data (B01 to B06, H01 to H03)

B is P^2 blown up at four points p_1, ..., p_4, no three collinear. Its
Picard group is free on l, e_1, ..., e_4, with l^2 = 1, l.e_i = 0 and
e_i.e_j = -delta_ij, and K_B = -3l + sum e_i (surface.tex:30-34). The line
through p_i and p_j passes through no other p_k, so its strict transform
has class l - e_i - e_j. Every other class in the ledger is an integer (or,
for H01, a rational) combination of these, so each lattice computation is
finite with no free parameter, and the executed checks cover it
completely. This completeness is about the formal computations only; the
geometric readings (rationality by adjunction, disjointness from
intersection number 0, global generation) remain premises, as each ledger
row's `premises` and `scope` fields say.

The coordinates of B05 are one projective frame. PGL_3 acts simply
transitively on ordered four-tuples of points of P^2 with no three
collinear, so every incidence statement checked for this frame (which
lines meet where, distinctness of the three diagonal points, no common
point of the six lines) holds for every admissible choice of p_1, ..., p_4.

## 2. Independence at the nodes for every prime (K02)

Let x, y be integer vectors in Z^5. Over F_n they are linearly dependent
exactly when every 2 x 2 minor of the 5 x 2 matrix (x y) vanishes modulo n.
If the gcd of the minors is 1, no prime divides all of them, so x and y are
independent over F_n for every prime n. Likewise a vector whose entries
have gcd 1 is nonzero modulo every prime. The checks compute these gcds
exactly for all 15 nodes and all 720 numberings of the lines, so the
statement holds for every prime n, not only for n = 7. (The quotient
U_n = F_n^6/<(1,...,1)> is identified with F_n^5 by the images of the first
five unit vectors, as in surface.tex:156-159; the denominator line l_6 is
the line numbered 6, which is why all numberings are checked.)

## 3. The Chern numbers for every n (C01 to C05, H04, P01, P02)

The quantities are rational functions of n, and the checks compare them as
exact identities in Q(n) (sympy in `check.py`, polynomials in t = 1/n in
the independent checker). An identity of rational functions holds at every
value of n where both sides are defined, in particular at every prime
n >= 3 and at n = 7. The evaluation at n = 7 in P01 is a substitution into
the identities. P02 uses K_X = (1 - 2/n) pi^*(-K_B) and nH = pi^*(-K_B),
so K_X = (n - 2)H as Q-divisor classes; numerical equivalence follows.

## 4. The obstruction algebra for every number of symbols

- **O01.** For N summands, 2 ch_2/N - (c_1/N)^2 = (1/N) sum a_i^2 - mean^2,
  which is the population variance. Under twisting, c_1 -> c_1 + Nb and
  ch_2 -> ch_2 + b c_1 + N b^2/2, so 2 ch_2/N gains 2b c_1/N + b^2 and
  (c_1/N)^2 gains 2b c_1/N + b^2; the difference is unchanged. The checks run
  N = 1..6 for the first statement and a symbolic N for the second.
- **O02.** Expanding ch(Q_j) e^h - ch(Q_j) for a layer of rank n_j,
  first Chern class c_j and ch_2 = k_j gives rank 0, c_1 = n_j and
  ch_2 = c_j + n_j/2, for any number of layers. For the elementary identity,
  (sum n_j)^2 = sum n_j^2 + 2 sum_{j>l} n_j n_l and
  sum_{j>l} n_j = sum_j j n_j (there are j indices l with 0 <= l < j), so
  N sum (2j + 1) n_j - (sum n_j)^2 = sum n_j (N - n_j)
  + 2 sum_{j>l} n_j (N - n_l). Each term is nonnegative when
  0 <= n_j <= N. Then 2 ch_2(F) >= sum (2j + 1) n_j gives
  N^2 v(F) >= N sum (2j + 1) n_j - (sum n_j)^2 >= 0. The checks run up to
  8 layers symbolically and an exhaustive range numerically; the argument
  holds for any number. The bound 0 is attained (one full layer,
  n_0 = N). Refinement (not needed by the paper): write S = sum n_j =
  aN + b with 0 <= b < N. For fixed S the weights 2j + 1 increase with j
  and each layer holds at most N, so sum (2j + 1) n_j is least when the
  layers j = 0..a-1 are full and n_a = b; that minimum is N a^2 + (2a + 1)b,
  and N(N a^2 + (2a + 1)b) - (aN + b)^2 = b(N - b). So the expression is at
  least b(N - b), which is positive when N does not divide S.
- **O08.** With sum w_i = 1,
  sum w_i (2 q_i - m_i^2) + sum w_i (m_i - mbar)^2
  = 2 sum w_i q_i - sum w_i m_i^2 + sum w_i m_i^2 - 2 mbar^2 + mbar^2,
  which is 2 sum w_i q_i - mbar^2 = v(F), for any number of factors.
- **O09.** With sum w_i = 1, sum w_i (x_i - c)^2 = sum w_i (x_i - xbar)^2
  + (xbar - c)^2 for any c and any number of points. Taking c the midpoint
  of an interval of length at most one gives (x_i - c)^2 <= 1/4, so the
  weighted variance is at most 1/4. This uses w_i >= 0 (the paper has
  w_i > 0). Two points at the ends of the interval with weights 1/2 give
  exactly 1/4, so the uniform constant is optimal. Refinement (not needed
  by the paper): for x_i in [A, B], sum w_i (x_i - A)(B - x_i) >= 0
  rearranges to a weighted variance of at most (B - xbar)(xbar - A)
  (the Bhatia-Davis inequality), which equals (B - A)^2/4 only when xbar
  is the midpoint.
- **O10.** For h > 0, 12h (1/2 - X/(12h)) = 6h - X, so
  1/2 - X/(12h) >= 0 exactly when X <= 6h.

## 5. The added integrality checks for every positive integer n (A03)

With d = n^5, K_X^2 + c_2 = n^3 (7n^2 - 30n + 35) and
K_X^2 - 2 c_2 = n^3 (n^2 - 10).

- Modulo 3: if 3 | n, both are divisible by 27. Otherwise n^2 = 1 mod 3,
  so 7n^2 - 30n + 35 = 7 + 35 = 42 = 0 mod 3 and n^2 - 10 = 0 mod 3.
- Modulo 4, for odd n: 7n^2 - 30n + 35 = 7 - 30n + 35 = 2(21 - 15n), and
  21 - 15n is even when n is odd. So the factor is divisible by 4. For even
  n, 8 divides n^3.

Hence chi(O_X) = (K^2 + c_2)/12 and tau = (K^2 - 2 c_2)/3 are integers for
every positive integer n, and H^2 - H.K_X = 5n^3 (3 - n) is even for every
positive integer n (3 - n is even for odd n, n^3 is even for even n). The
programs execute the odd n < 200, the exponents the paper uses being odd
primes. These
are necessary conditions (Noether's formula, the signature theorem, Riemann-
Roch for O_X(H)) that any correct set of Chern numbers of a smooth surface
must satisfy; their holding is a consistency check, not a proof of the
formulas.

## 6. Signs for every positive n (A04, A05)

- 3 c_2 - K_X^2 = d (6 - 30/n + 45/n^2 - 5 + 20/n - 20/n^2)
  = d (1 - 10/n + 25/n^2) = d (1 - 5/n)^2 = n^3 (n - 5)^2, which is >= 0 for every n > 0 and 0
  only at n = 5. K_X^2 = 5d (1 - 2/n)^2 > 0 for n >= 3.
- K_X^2 - 2 c_2 - 6 H^2 = n^5 - 10 n^3 - 30 n^3 = n^3 (n^2 - 40). For n >= 1
  this is positive exactly when n^2 > 40, that is n >= 7. So among the
  exponents n >= 3 allowed by Proposition prop:surface, the obstruction
  K_X^2 - 2 c_2 > 6 H^2 holds exactly for n >= 7, and n = 7 (a prime) is
  the least. At n = 7 the margin is 7^3 * 9 = 3087.

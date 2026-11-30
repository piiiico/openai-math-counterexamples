# Written arguments for the family 191 ledger

These short arguments extend finite checks in `check.py` to all parameters.
They are written proofs. They are not kernel-checked, and they were read by
an AI reviewer only (see `REVIEW.md`). Line numbers refer to
`source/build/sections/`.

## 1. Positions and matching for every T (E03, E04)

Let T >= 1, k = T^2 + 1, i_a = a, j_a = Ta and ell_a = T^2 - (T+1)a for
0 <= a < T (03:133-135).

- i_a runs over 0..T-1 and j_a over 0, T, ..., T^2 - T. Both are strictly
  increasing in a, so they are distinct.
- ell_a is strictly decreasing in a, with ell_0 = T^2 = k - 1 and
  ell_{T-1} = T^2 - (T+1)(T-1) = 1.
- So all positions lie in [0, k-1].

Matching (03:140-147). If i_a + j_a' + ell_a'' = k - 1 = T^2, then
a + T a' = (T+1) a''. Reduce mod T: a = a'' mod T, and 0 <= a, a'' < T gives
a = a''. Then T a' = T a'', so a' = a''. The converse is direct substitution.
`check.py` E04 confirms this exhaustively for T <= 40, and the
`positions-shift` control (ell_a = T^2 - Ta) shows that the (T+1) is needed:
then (a, a', a'') = (0, 1, 1) also matches at T = 2.

## 2. The prime-interval appendix: exact threshold 468 (B01-B04, E01)

Put f(x) = (x/3) log 4 - sqrt(2x) log(2x) - log(2x + 1) for real x >= 1.
The appendix (09:34-40) obtains a contradiction from "no prime in (n, 2n]"
exactly when f(n) > 0.

**Finite part (computed).** For every integer 1 <= n <= 1200, `check.py`
encloses f(n) in a rational interval that excludes 0 (B03). The result is:

- f(n) < 0 for every 1 <= n <= 467;
- f(n) > 0 for every 468 <= n <= 1200.

So the last failure is n = 467 and the float scan in the scout is confirmed.

**All x >= 468 (written).** Differentiate:

    f'(x) = (log 4)/3 - g(2x) - 2/(2x + 1),   g(y) = (log y + 2)/sqrt(y).

Here g'(y) = -log(y)/(2 y^(3/2)) < 0 for y > 1 (B04 checks this derivative
exactly), so g(2x) decreases on x >= 1, and 2/(2x+1) decreases too. Hence
f' is increasing on [1, oo). B04 shows f'(468) > 0 and f(468) > 0 by rigorous
enclosure. Therefore f' > 0 on [468, oo), and f(x) >= f(468) > 0 there.

**Consequences.**

- The appendix inequality holds exactly for the integers n >= 468 and fails
  for every 1 <= n <= 467. The paper states it only "for sufficiently large
  n" (09:33, 09:40), which is correct. 468 is the exact first integer for
  the final displayed log inequality. The chain before its last loosening
  is stronger: keeping P(2n/3) instead of 4^(2n/3), the exact integer
  comparison 4^467 > 935 * 934^31 * prod_{p <= 311} p already gives the
  contradiction at n = 467 (31 > sqrt(934)). This packet does not determine
  the threshold of that sharper form.
- The other steps of the appendix chain need much less. P(2n/3) < 4^(2n/3)
  needs 2n/3 >= 1. "Primes in (2n/3, n] have exponent zero" fails only at
  n = 2 among 1 <= n <= 1200 (B02), and for n >= 5 it holds because such a
  p has p^2 > 4n^2/9 > 2n and 2 <= 2n/p < 3.
- E01 checks with a sieve that (n, 2n] contains a prime for 1 <= n <= 467.
  With the appendix route for n >= 468, Lemma norm:prime-interval (03:118-121)
  holds **for every integer n >= 1** (this is Bertrand's postulate, as
  expected).

## 3. Explicit thresholds in the parameter chain and the every-n step

The paper writes "sufficiently large" in several places. With section 2,
each one except the alteration step becomes an explicit statement.

| Location | Printed | Explicit form (this packet) | Items |
| --- | --- | --- | --- |
| 03:119 | every sufficiently large n | every n >= 1 | E01, B01-B04 |
| 03:123-124 | all sufficiently large r | every odd prime r (n = 100 k^2 L^3 >= 468 always) | E02 |
| 04:208-217 | E[D given labels] <= 2 for all sufficiently large r | every r with r^6 >= 400 k^2 (theta <= 200 k^2 r^-6 <= 1/2, so 1/(1 - theta) <= 2); written, not computed | none |
| 05:15-16 | all sufficiently large h | every h >= 2 (h^100 >= 468, and q > h^100 >= 2000 h^4) | A01 |
| 08:51 | for sufficiently large r, an outcome with Z < n_r | r >= r_0, with r_0 not explicit | X05 (not checked) |
| 08:74-75 | eventually n_r >= a_r/2 | every r (floor(a) >= a/2 for a >= 1, and a_r > r h^(29/2) > 1) | D06 |
| 08:97-103 | A_k r^alpha <= n_r <= D_k r^alpha for sufficiently large r | every odd prime r, with A_k, D_k below | D07, D08 |
| 08:117 | sufficiently large n | n >= n_0 below | D10 |

**Cardinality constants (every odd prime r).** By D06, n_r >= a_r/2 for
every r. By D07, sqrt(2) r B^beta < a_r <= 2^15 sqrt(3) r B^beta, and
100 k^2 r^30 < B <= 200 k^2 r^30 (03:127 with L = r^10). Hence

    A_k r^alpha < n_r <= D_k r^alpha,
    A_k = (100 k^2)^beta / sqrt(2),   D_k = 2^15 sqrt(3) (200 k^2)^beta,

with alpha = 1 + 30 beta = 45435k + 16 (D08). Then D_k/A_k = 2^(15+beta)
sqrt(6) (D08), so C_k = max(1, 4^alpha D_k/A_k) = 2^(2 alpha + beta + 15)
sqrt(6). Also beta = (3029k+1)/2 is an integer, since k = T^2 + 1 is odd
(N01).

**The every-n step.** Let r_0 >= 3 be such that the alteration step
(08:49-58) gives an outcome with Z < n_r for every prime r >= r_0. The paper
proves that such an r_0 exists. Its value depends on implicit constants in
Sections 2, 4, 6 and 7, and this packet does not compute it. Put

    n_0 = ceil(A_k * r_0^alpha).

Let n >= n_0 and x = (n/A_k)^(1/alpha). Then x >= r_0 >= 3. Put
m = ceil(x). By section 2 there is a prime r with m < r <= 2m. Then:

- r > m >= r_0 >= 3, so r is an odd prime with r >= r_0, and P_r exists;
- n_r > A_k r^alpha > A_k m^alpha >= A_k x^alpha = n;
- m < x + 1 <= 2x, so r <= 2m < 4x and n_r <= D_k r^alpha < 4^alpha D_k x^alpha
  = (4^alpha D_k/A_k) n <= C_k n.

Keep any n of the n_r points of P_r. Deleting points cannot decrease the
minimum area, and -2 + eta < 0, so

    Delta(n) >= c_* n_r^(-2+eta) >= c_* C_k^(-2+eta) n^(-2+eta),
    c_* = 1/(64 D_k^eta),  eta = 2/alpha.

This is the paper's argument at 08:117-133 with the thresholds written out.
It uses only the two-sided bounds, not monotonicity of n_r, as the paper
says. D10 emulates the step exactly with integers (A_k = 1, alpha in
{1, 2, 3, 5}, every n <= 60000). The Lean formalization covers only an
unbounded sequence of n (`source/lean-docs-191.md`), with the smaller
exponent 1/(100000k), so this step (and the paper's eta) is what the Lean
statement does not cover.

**Limits of this section.** The constant c_1 = c_* C_k^(-2+eta) is explicit
in k. The threshold n_0 stays inexplicit only through r_0, that is, through
the implicit constants of Sections 2, 4, 6 and 7. The A_k, D_k
normalizations are checked exactly in D08, but the inequalities that feed
them are this written argument; D10's integer emulation takes A_k = 1, so
it would not detect an error that swaps n/A_k and n A_k.

## 4. Explicit constants in Proposition aux:weights (A08)

For an affinely independent triple, 05:193-195 gives
W <= 2 (q^9/s^3) s(s-1)(s-2)/(q^3 (q^3-1)(q^3-q)) <= 2 q^6/((q^3-1)(q^3-q)),
because s(s-1)(s-2) <= s^3. The function
q^6/((q^3-1)(q^3-q)) = 1/((1 - q^-3)(1 - q^-2)) decreases in q. So for every
odd prime q:

- W <= 243/104 for an affinely independent triple;
- W <= (243/208) q^3/s when the rank is at least 2;
- W <= (27/26) (q^3/s)^2 always.

(The values are those at q = 3; q is in fact far larger, and the constants
tend to 2, 1 and 1.)

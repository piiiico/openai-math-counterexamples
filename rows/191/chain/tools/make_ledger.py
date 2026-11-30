#!/usr/bin/env python3
"""Write identities.json, the itemized ledger (hand-curated data).

Run from the packet directory:  python3 tools/make_ledger.py
"""
import json
import pathlib

S3, S5, S6, S8, S9 = ("03-norm-digits.tex:", "05-auxiliary-cap.tex:",
                      "06-sampling.tex:", "08-alteration.tex:",
                      "09-prime-interval.tex:")
FIELD = ("F_{r^3} by lookup tables over the first monic irreducible cubic, N "
         "expanded as a dictionary polynomial in the 27 variables (check.py)")
EXH = "exhaustive finite enumeration with integers (check.py)"
SYM = "sympy exact cancellation on positive symbols (check.py)"
FRAC = "exact integer and Fraction arithmetic (check.py)"
ENC = ("exact rational enclosures: atanh series with a bounded tail for log, "
       "isqrt for sqrt, rounded outward to 2^-240 (check.py)")

CHECKED = [
 ("N01", S3 + "12-16", "d = 41, M = C(4d-1, d), T = C(M, 3), k = T^2 + 1 (d odd, k fixed)",
  "exact integers M, T, k; d odd, M >= 3, T >= 1, k >= 2; records M, digit counts, T mod 10^12, k mod 2 (k is odd, so beta = (3029k+1)/2 is an integer)", FRAC),
 ("N02", S3 + "75", "m_1, ..., m_M list the degree-d monomials in 3d variables",
  "for d = 1..4 the enumerated number of degree-d monomials in 3d variables equals C(4d-1, d)", EXH),
 ("N03", S3 + "41-59", "N = prod_j sigma^j(D) has coefficients in F_r and is homogeneous of degree d in each group",
  "d = 3 (smallest odd d > 1), r = 3 and r = 5: every coefficient of the expanded N is Frobenius-fixed and every monomial has degree 3 in each of the three variable groups", FIELD),
 ("N04", S3 + "59, 76-90", "N is alternating (d odd); coefficients with p, q, s not distinct vanish; the other five orderings carry the permutation signs",
  "d = 3, r = 3, 5: every nonzero coefficient sits on three distinct monomials, and permuting (m_p, m_q, m_s) multiplies it by the sign", FIELD),
 ("N05", S3 + "61-96", "lem:norm:decomposition: N = sum_a det(f_ia(X^(j))) with (f_1a, f_2a, f_3a) = (c_pqs m_p, m_q, m_s)",
  "d = 3, r = 3, 5: the sum of the monomial determinants over the triples p < q < s with c_pqs != 0 reproduces N as a polynomial; their number is at most T = C(M, 3)", FIELD),
 ("N06", S3 + "98-107", "eq. (norm:distinct-labels): N(X(xi_1), X(xi_2), X(xi_3)) = Nm(prod_{i<j}(xi_j - xi_i)) != 0 for distinct labels",
  "F_27: det(z(xi_j)) = Vandermonde product for all 19683 ordered triples, norm nonzero when distinct; F_27 and F_125: the polynomial N evaluated at the label coordinates equals Nm(Vandermonde) != 0 at 40 seeded distinct triples each (F_125 Vandermonde at 2000 seeded triples)", FIELD + "; seeded sample where stated"),
 ("E01", S3 + "118-121", "lem:norm:prime-interval: for every sufficiently large n there is a prime in (n, 2n]",
  "every n >= 1: a sieve gives a prime in (n, 2n] for 1 <= n <= 467, and the appendix route (B01-B04, PROOF.md section 2) covers n >= 468", EXH + "; written argument PROOF.md section 2"),
 ("E02", S3 + "123-131, 207", "for all sufficiently large r, Bertrand at n = 100 k^2 L^3 gives a prime B with 100k^2L^3 < B <= 200k^2L^3; B - 1 >= 100k^2L^3",
  "n = 100 k^2 L^3 >= 468 for r = 3, 5, 7, 11 (so for every odd prime r), L < n, and 6/100 <= 3/50 under the printed factor; B odd, B - 1 >= n because B is an integer > n", FRAC),
 ("E03", S3 + "133-138", "i_a = a, j_a = Ta, ell_a = T^2 - (T+1)a lie in {0, ..., k-1}, are distinct in each row, and lie in [0, T-1], [0, T^2-T], [1, T^2]",
  "symbolic ell_0 = T^2 and ell_{T-1} = 1; every T = 1..60: distinctness, the three intervals and the range [0, k)", SYM + "; " + EXH),
 ("E04", S3 + "140-147", "eq. (norm:matching): i_a + j_a' + ell_a'' = k - 1 iff a = a' = a''",
  "every T = 1..40 and every (a, a', a'') in [0, T)^3; general T by the printed mod-T argument (PROOF.md section 1)", EXH + "; written argument"),
 ("E05", S3 + "162-165", "every required residue has exactly L/r = r^9 digits in {1, ..., L}; L < B, so the lowest digit is a unit mod B",
  "r = 3: the 3^10 digits split into residue classes of size exactly 3^9 each; L < 100 k^2 L^3", EXH),
 ("E06", S3 + "183-187", "|gamma_u| <= A_0 := 6 k^2 L^3 (six permutations, the first two positions determine the third)",
  "every k = 1..60 and every u: #{(v1, v2, v3) in [0,k)^3 : v1+v2+v3 = u} <= k^2; records the maximum 2700 at k = 60 (below k^2 = 3600)", EXH),
 ("E07", S3 + "188-198", "gamma_{k-1} is the sum of determinants of digit rows at positions summing to k-1; mod r only the matched designated terms survive, giving sum_a det(f_ia(X(xi_j)))",
  "T = 1, 2, 3 (k = 2, 5, 10): with symbolic designated digits and every undesignated digit set to its residue 0, the Y^(k-1) coefficient of det(sum_v c_iv^(j) Y^v) equals sum_a det(y_{i,a,j}) exactly", SYM),
 ("E08", S3 + "207-215", "|S_C| <= (A_0/(B-1))(h-1) <= (3/50)(h-1) < h/2, and the lower-carry bound (3/50)(B^(k-1)-1)",
  "6k^2L^3/(100k^2L^3) = 3/50; geometric sums (B^k-1)/(B-1) exactly for 2 <= B < 40, 1 <= k < 12; h/2 - (3/50)(h-1) = (22h+3)/50 > 0", SYM + "; " + FRAC),
 ("E09", S3 + "216-223", "for distinct labels (|gamma_{k-1}| >= 1): |S_C| >= B^(k-1) - (3/50)(B^(k-1)-1) = (47B^(k-1)+3)/50 > tau, and every other representative has absolute value > h/2 > tau",
  "the identity, (47X+3)/50 - X/2 = (22X+3)/50, and (47X+3)/50 > floor(X/2) for every integer 1 <= X <= 5000; the other-representative step (|S + mh| >= |m|h - |S| > h/2) is the printed argument, exercised numerically in E10", SYM + "; " + EXH),
 ("E10", S3 + "169-224", "lem:norm:obstruction: distinct labels force det C mod h to have no representative in [-tau, tau]",
  "end to end at d = 1 (K = F_r, M = 3, T = 1, k = 2), r = 3 and 5, with B the least prime in the printed interval (deterministic Miller-Rabin, proven range): for all ordered distinct label triples and 8 seeded digit draws each: the coefficients gamma_u of F(Y) computed from the actual digits satisfy |gamma_u| <= 6k^2L^3 and gamma_1 = Vandermonde != 0 mod r, S_C = gamma_0 + gamma_1 B represents det C mod h with 2|S_C| < h, and the centered representative of det C mod h has absolute value > tau", FRAC + "; seeded sample"),
 ("E11", S3 + "226-230", "for three independent uniform labels, the probability that two of them coincide (that they are not pairwise distinct) is at most 3 r^(-d)",
  "for Q = 2..30 the exact probability by counting is (3Q-2)/Q^2 <= 3/Q", EXH),
 ("B01", S9 + "10-19", "P(x) = prod_{p<=x} p < 4^x, via C(2m+1, m) < 4^m",
  "exact for every integer 1 <= x <= 2401 and every 1 <= m <= 1200 (the induction itself is the printed argument)", EXH),
 ("B02", S9 + "21-33", "C(2n,n) >= 4^n/(2n+1); Legendre summands are 0 or 1; p^(v_p) <= 2n; larger primes (p > sqrt(2n)) have exponent at most one, and those in (2n/3, n] have exponent zero",
  "every n = 1..1200; without the restriction p > sqrt(2n), the only n with a prime in (2n/3, n] of nonzero exponent is n = 2 (p = 2 = sqrt(4)); with the restriction as printed there is no exception", EXH),
 ("B03", S9 + "34-40", "for sufficiently large n, (n/3) log 4 > sqrt(2n) log(2n) + log(2n+1)",
  "f(n) = (n/3) log 4 - sqrt(2n) log(2n) - log(2n+1) has a rigorously enclosed sign at every n = 1..1200: f(n) < 0 for every 1 <= n <= 467 and f(n) > 0 for 468 <= n <= 1200; the exact threshold of this proof route is n = 468", ENC),
 ("B04", S9 + "34-40", "the same inequality for all large n",
  "f'(468) > 0 and f(468) > 0 rigorously; d/dy (log y + 2)/sqrt(y) = -log(y)/(2y^(3/2)) (exact), so f' increases on [468, oo) and f > 0 for every real x >= 468 (PROOF.md section 2)", ENC + "; " + SYM + "; written argument"),
 ("A01", S5 + "10-19", "q prime with h^100 < q <= 2h^100 exists for all sufficiently large h; q >= 2000 H^2; q/(2000H^2) <= w <= q/(1000H^2)",
  "for every h >= 2, derived from the exponent 100: h^100 >= 2^100 >= 468 (Bertrand applies) and h^96 >= 2^96 >= 2000 (q >= 2000 h^4 = 2000 H^2); x/2 <= floor(x) <= x for x = q/(1000H^2) >= 2 (exact on a rational grid, general by the case split floor(x) >= 1 and > x - 1)", FRAC),
 ("A02", S5 + "36-48", "lem:aux:cap line property: Q vanishes only at 0, a line with nonzero horizontal direction meets Gamma at most twice, a vertical line exactly once",
  "every affine line of F_q^3 for q = 3, 5, 7 with nu the least nonsquare; records the maximum 2", EXH),
 ("A03", S5 + "50-54", "a uniform translate b + Gamma meets {0..w-1}^3 in w^3/q points on average, so some translate has at least this many",
  "q = 3, 5, 7, every w = 1..q: the sum over all q^3 translates is q^2 w^3 and some translate has at least w^3/q points (sizes are integers, so the average itself need not be attained)", EXH),
 ("A04", S5 + "59-60", "s >= w^3/q >= q^2/(2000^3 H^6)",
  "w^3/q at w = q/(2000H^2) equals q^2/(2000^3 H^6) (the second step is monotone in w)", SYM),
 ("A05", S5 + "110-119", "for each m, a uniform shift violates the condition with probability (6Hw+1)/q; union bound 3H(6Hw+1)/q <= 18/1000 + 3/(2000H) < 1/2; |A| >= q^3/2",
  "(q, H) = (2003,1), (2011,1), (9973,1), (8009,2), (12007,2): exactly 6Hw+1 bad a_1 per m, 3Hw < q/2, the union chain, and the exact good count G with G q^2 >= q^3/2 (G = 1976 at q = 2003)", EXH),
 ("A06", S5 + "97-143", "lem:aux:random-set: no short relation x with |x| <= H and nonzero sum among points of V; zero is not in V; any three distinct cap points are affinely independent",
  "q = 8009, H = 2, w = 2, S = {0,1}^3: for every allowed a_1 and every x with |x|^2 <= 4 and m != 0, m a_1 + sum x_i v_1^(i) != 0 mod q over all first coordinates; 0 not allowed and at least q/2 first coordinates allowed; all 336 ordered triples of distinct points of S affinely independent", EXH),
 ("A07", S5 + "185-189, 199-201", "the affine group acts transitively on the q^3(q^3-1)(q^3-q) ordered affinely independent triples; (q^3-1)(q^3-q) ordered independent pairs",
  "q = 3: both counts by enumeration, |GL_3(F_3)| = 11232, and the AGL(3,3) orbit of (0, e1, e2) is all 16848 triples", EXH),
 ("A08", S5 + "190-218", "W(A) << 1, << q^3/s, << (q^3/s)^2 in the three cases",
  "explicit constants: W <= 243/104, W <= (243/208) q^3/s, W <= (27/26)(q^3/s)^2 for every q >= 3, from 2q^6/((q^3-1)(q^3-q)), q^6/((q^3-1)(q^3-q)), q^3/(q^3-1), each decreasing for q >= 3 (minus the numerator of the derivative has nonnegative coefficients after q = 3 + t) and s(s-1)(s-2)/s^3 <= 1", SYM),
 ("S01", S6 + "29-31, 94-99", "each pair of residues has exactly (N/(hq))^3 lifts in the box; the lifting identity (1/|O|)(Pr/s^3)(hq/N)^9 = h^9 W(A)/(N^9|O|)",
  "lift counts exhaustive for moduli m = 6, 10, 15 (products of coprime pairs, so classes mod m are residue pairs by CRT) and N = m, 2m; the identity exactly with W = (q^3/s)^3 Pr", EXH + "; " + SYM),
 ("S02", S6 + "105, 129, 156-159", "2 tau < h; tau < q; (h^9/N^9)(D^3E^2/h^8)(N^6/(D^2E^2)) << hD/N^3",
  "the algebra is exactly hD/N^3; 2 tau < h and tau < h at B in {3,5,7,11}, k in {2,3,4} (general: tau <= B^(k-1)/2, and q > h)", SYM + "; " + EXH),
 ("S03", S6 + "42-52", "a primitive z has at most sqrt(6) N/|z| multiples in the box, so ordered proportional pairs number at most 6N^2 sum |z|^-2",
  "N = 1..8: t^2|z|^2 <= 6N^2 for every primitive z with t multiples in the box, and the exact pair count is at most 6N^2 sum over those z of |z|^-2", EXH),
 ("D01", S8 + "21-31", "E Z / n_r << n_r p_pair + n_r^2 p_triple from 2 n_r samples",
  "C(2n,2)/n = 2n-1 and C(2n,3)/n = (2n-1)(2n-2)/3 = (4/3)n^2 - 2n + 2/3, so the explicit factors are 2 and 4/3", SYM),
 ("D02", S8 + "34-36", "n_r (hq)^6 N^(-3) <= r tau^(-1/2) (hq)^(-9)",
  "with N = (hq)^10 and a_r = r sqrt(N^3/tau): a_r (hq)^6 N^(-3) = r tau^(-1/2) (hq)^(-9) exactly (n_r <= a_r)", SYM),
 ("D03", S8 + "38-41", "n_r^2 (log 2N)^2 h/(N^3 r^d) <= (log 2N)^2 (h/tau) r^(2-d)",
  "a_r^2 (log 2N)^2 h/(N^3 r^d) = (log 2N)^2 (h/tau) r^(2-d) exactly", SYM),
 ("D04", S8 + "43-48", "tau >= B^(k-1)/3, h/tau <= 3B = O(r^30), log(2N) = O(log r), second term O((log r)^2 r^-9)",
  "3 floor(x/2) >= x for every integer 2 <= x <= 20000 (general for x >= 3: floor(x/2) >= (x-1)/2 >= x/3; x = 2 directly); (2 - d) + 30 = -9 at d = 41; N <= 2^10 h^1010 from q <= 2h^100", FRAC),
 ("D05", S8 + "60-71", "eq. (alt:area-identity) Area = |det A|/(2 A_31 A_32 A_33); Delta(P_r) >= tau/(16N^3)",
  "the projected 2x2 determinant equals det A/(A_31A_32A_33) exactly; 16N^3(tau+1) - 2 tau (2N-1)^3 has nonnegative coefficients after N = 1+N', tau = 1+t', so the area exceeds tau/(16N^3)", SYM),
 ("D06", S8 + "73-77", "a_r > r h^(29/2) -> oo, eventually n_r >= a_r/2, n_r^2 Delta(P_r) >= r^2/64",
  "floor(a) >= a/2 for rationals 1 <= a <= 20 on a grid (general by the case split), so n_r >= a_r/2 for every r, not only eventually; (a_r^2/4)(tau/(16N^3)) = r^2/64 exactly", FRAC + "; " + SYM),
 ("D07", S8 + "83-95", "beta = 1515k - (k-1)/2 = (3029k+1)/2 and sqrt2 r B^beta < a_r <= 2^15 sqrt3 r B^beta",
  "beta identity; the B-exponent of a_r^2 from N^3 = (hq)^30, h^100 < q <= 2h^100 and 1/tau in [2,3]/B^(k-1) is 30(1+100)k - (k-1) = 2 beta; the constants are carried as their squares 2 and 3*2^30 (their derivation from tau and q is the written argument)", SYM),
 ("D08", S8 + "97-102", "A_k r^alpha <= n_r <= D_k r^alpha with alpha = 1 + 30 beta = 45435k + 16",
  "1 + 30 beta = 45435k + 16 with beta derived from the q exponent; the normalizations A_k^2 r^(2 alpha) = (1/4) 2 r^2 (100k^2 r^30)^(2 beta) and D_k^2 r^(2 alpha) = 3 2^30 r^2 (200k^2 r^30)^(2 beta) for A_k = (100k^2)^beta/sqrt2, D_k = 2^15 sqrt3 (200k^2)^beta, and D_k/A_k = 2^(15+beta) sqrt6; the inequalities feeding them are the written argument (PROOF.md section 3); 3029k + 1 even for the actual k", SYM + "; written argument"),
 ("D09", S8 + "104-113", "eta = 2/alpha; r^2 >= D_k^(-eta) n_r^eta; Delta(P_r) >= c_* n_r^(-2+eta), c_* = 1/(64 D_k^eta)",
  "alpha eta = 2 with alpha derived from the q exponent and eta as printed, so n_r <= D_k r^alpha gives (n_r/D_k)^eta <= r^2; (D r^alpha/D)^(2/alpha) = r^2 and (n/D)^eta/(64n^2) = n^(-2+eta)/(64 D^eta) exactly; 0 < eta < 2 for the actual k", SYM),
 ("D10", S8 + "117-133", "interpolation: m = ceil((n/A_k)^(1/alpha)), a prime r in (m, 2m], n <= n_r <= C_k n with C_k = max(1, 4^alpha D_k/A_k), c_1 = c_* C_k^(-2+eta)",
  "integer emulation with A_k = 1, alpha in {1,2,3,5} and every 1 <= n <= 60000: m^alpha <= 2^alpha n, a prime exists in (m, 2m], and n < r^alpha <= 4^alpha n for the least and largest such prime (the condition is monotone in r); c (Cn)^(-2+eta) = c C^(-2+eta) n^(-2+eta); the general step and the explicit n_0 in PROOF.md section 3", EXH + "; " + SYM + "; written argument"),
 ("D11", "lean/ComparatorChallenges/HeilbronnTriangle.lean:39-40", "the Lean comparator's exponent heilbronnExponent = 1/(100000 k)",
  "1/(100000k) < eta = 2/(45435k+16) for the actual k; eta is 4.40... times the Lean exponent (floor 4), so the Lean statement (whose kernel acceptance is reported by the mathcommunity comparator replay; the pinned comparator file itself has sorry bodies) is weaker than the paper's, in its exponent as well as in covering only a sequence of n", FRAC),
]

NOT_CHECKED = [
 ("X01", "02-lattices.tex:1-210", "lattice estimates (successive minima, fixed-determinant counts, prop:lat:fixed-det)",
  "analytic lattice counting with implicit constants; outside scope (formalized in the Lean development for the unbounded-sequence statement)"),
 ("X02", "04-orbits.tex:1-228", "orbit sizes, diagonal form, uniform conditional moment estimate (orb:orbit-bound, orb:uniform-moment)",
  "outside scope; implicit constants"),
 ("X03", S6 + "115-172", "prop:sam:weighted-count and the bad-triple corollary with implicit constants",
  "only the exponent algebra (S02) is checked; the counts themselves are not"),
 ("X04", "07-zero-determinants.tex:1-252", "zero-determinant count prop:zero:weighted-zero",
  "outside scope"),
 ("X05", S8 + "27-31, 49-51", "E Z = o(n_r) and the existence of an outcome with Z < n_r for r >= r_0",
  "r_0 depends on the implicit constants of Sections 2, 4, 6 and 7, so it is not made explicit; every other threshold in Section 8 is explicit (PROOF.md section 3)"),
 ("X06", S3 + "61-96", "lem:norm:decomposition at the actual d = 41",
  "checked only at d = 3 (r = 3, 5) and, end to end, at d = 1; the printed argument works for every odd d"),
 ("X07", "01-introduction.tex:15-17, 19-78", "existence of the maximum defining Delta(n); literature claims about earlier preprints and upper bounds",
  "not mathematics of the construction; outside scope"),
 ("X08", S3 + "17-28, 47-57", "finite-field background: K is a field of r^d elements, Frobenius, conjugation commutes with evaluation",
  "standard; used, not re-proved (N03 and N06 exercise it at d = 3)"),
]


def main():
    here = pathlib.Path(__file__).resolve().parent.parent
    ledger = {
        "schema": "family191-ledger-v1",
        "source_commit": "fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb",
        "paper_dir": "preprints/A-power-improvement-in-the-Heilbronn-triangle-lower-bound-September-25-2026/build/sections/",
        "row_pin_file": "01-introduction.tex",
        "row_pin_sha256": "d1441934fee324ecb09e9ddfaecbdf8d28c082976b4a6b8cf9dec33ad70115fe",
        "conventions": "Locations are file:line in build/sections/. d = 41, M = C(163, 41), T = C(M, 3), k = T^2 + 1, L = r^10, h = B^k, tau = floor(B^(k-1)/2), H = h^2, N = (hq)^10, beta = (3029k+1)/2, alpha = 45435k + 16, eta = 2/alpha. 'Holds' means the exact form in verified_form was computed and holds; finite cases are finite computation, and any extension to all parameters is marked as a written argument.",
        "second_implementation": "independently re-derived by independent/independent_check.py (see independent/NOTES.md)",
        "checked": [
            {"id": i, "location": loc, "statement": st, "verified_form": vf,
             "method": m, "result": "holds"}
            for i, loc, st, vf, m in CHECKED],
        "not_checked": [
            {"id": i, "location": loc, "statement": st, "reason": why}
            for i, loc, st, why in NOT_CHECKED],
        "counts": {"checked": len(CHECKED), "holds": len(CHECKED),
                   "corrected": 0, "fails": 0,
                   "not_checked": len(NOT_CHECKED)},
    }
    (here / "identities.json").write_text(json.dumps(ledger, indent=1) + "\n")


if __name__ == "__main__":
    main()

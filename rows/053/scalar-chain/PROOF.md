# Written arguments for the family 053 scalar chain

This file gives the written arguments behind the ledger items of
`identities.json`. `check.py` checks each item by exact finite computation
(integers, `Fraction`s and truncated power series); the arguments here
extend those finite checks to all parameters where that is claimed. All
line numbers refer to `source/06-coefficient.tex` and `source/05-quot.tex`
at openai/math `fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb`.

The inputs listed as "not checked" in `identities.json` (the moving ratio
eq:moving-ratio, the restriction to symmetric products of curves, the
tautological filtration, the cross Hom class, the incidence exponential,
the classical symmetric-power formulas, Lemma lem:moment-additivity,
eq:zero-unshifted-c, the polynomial continuation, and the localization
relation) are taken as given here, as the paper states them.

## 1. Parameters (P01-P03, H15)

With s_K = 8 chi and d = 3 (05:21-22), d(d-1)/2 s_K = 3 * 8 chi = 24 chi,
so t_0 = chi + 24 chi - 1 = 25 chi - 1. With nu = t_0 - 1 (05:93),
N = nu + d s_K = t_0 - 1 + 24 chi (05:736), which is the N of 06:9, and
N - t = d s_K - 1 = 24 chi - 1. Riemann-Roch gives
chi(O(D)) = chi + D(D-K)/2 = chi + d(d-1) s_K/2 for D = dK, so
chi(O(D)) - 1 = t_0 (05:737; the vanishing of higher cohomology that makes
this dim |D| is not checked). Further d(d+1) s_K/4 = 24 chi, so
E = 24 chi - 3(25 chi - 1)/2 = (3 - 27 chi)/2, and 2E + 1 = 4 - 27 chi is an
integer. Under b >= 5 (05:31), chi = (b-1)^2 >= 16.

## 2. The one-body factors (H01, H02)

On the ordered cover, a tautological bundle M^[r] has roots M_i - delta_i
(06:321-324). With e_a(E) = prod(root + a) (06:36-37) and dualizing negating
roots, the x = 0 low ratio of eq:moving-ratio has position-i factor

    (1 + delta - (K+A_0)) / [ (1 + delta - (K-B)) * ((-B) - delta - 1) ].

Write alpha = 1 + delta, B = -A_0 - D. The last factor is
-(alpha - (A_0 + D)). Using only that products of two line classes at one
position vanish (06:326-327), 1/(alpha - l) = 1/alpha + l/alpha^2 for a
line class l, and

    (alpha - K - A_0)/(alpha - K - A_0 - D) = 1 + D/alpha,
    (1 + D/alpha)/(alpha - A_0 - D) = 1/(alpha - A_0 - 2D).

So the raw factor of the low ratio alone is -1/(1 + delta_i - (A_0+2D)_i).
The product over i gives
(-1)^r c_{-1}((A_0+2D)^[r])^{-1}, because c_{-1}(M^[r]) = prod(1 + delta_i - M_i).
The restriction of e((L^[r])^v) to L^(r) carries (-1)^r (06:296), which
cancels this (-1)^r. The result is the r-term of eq:curve-one-body
(06:316) exactly as printed, with no sign. The s-side is
(-1)^s / e_1(B^[s]) = (-1)^s c_{+1}(B^[s])^{-1}, again as printed.

So eq:curve-one-body holds. The display at 06:330 holds under the
paragraph's stated reading. The paragraph opens with "After the Euler
restrictions, the one-body factors ..., including their signs"
(06:313-314). With one factor -1 of the restriction sign (-1)^r assigned
to each low position, the position-i factor is exactly the printed
1/(1 + delta_i - (A_0+2D)_i), the per-position factor of the signed first
term of eq:curve-one-body, as 06:332 says. Only a literal reading of "the
low ratio in eq:moving-ratio" (06:327-328) needs the extra -1 per
position, and the restriction sign absorbs it. This is wording, not
mathematics, and it has no effect downstream. `check.py` does this computation
exactly in the ring Q[alpha, 1/alpha] + span(K, A_0, D) with the line
classes squaring to zero.

## 3. Chern character to Chern class (H04)

For ch = c_0 + (n + theta) e^{-x}, with x and theta of degree one,
ch_k = n(-x)^k/k! + theta(-x)^{k-1}/(k-1)! for k >= 1. The total Chern class
satisfies log c_a = sum_k (-1)^{k-1} (k-1)! a^k ch_k. The n-part sums to
-n sum_k (ax)^k/k = n log(1 - ax), and the theta-part sums to
sum_k a^k theta x^{k-1} = a theta/(1 - ax). Hence
c_a = (1 - ax)^n exp(a theta/(1 - ax)) with n = r - d_1 - 1 + h, which is
eq:symmetric-chern. The rank is d_1 + 1 - h + n = r.

## 4. Curve integration (H05, H06)

By H04 with a = -1, c_{-1}(line^[r])^{-1} = (1+x)^{-n} exp(theta/(1+x)).
Expand exp(theta/(1+x)) = sum_j theta^j (1+x)^{-j}/j!. The rule
int x^{r-j} theta^j/j! = C(h,j) (06:368) gives, for any power series f,

    int f (1+x)^{-n} exp(theta/(1+x))
      = sum_j C(h,j) [x^{r-j}] f (1+x)^{-n-j}
      = [x^r] f (1+x)^{-n} sum_j C(h,j) (x/(1+x))^j
      = [x^r] f (1+x)^{-n} ((1+2x)/(1+x))^h
      = [x^r] f (1+x)^{d_1+1-2h-r} (1+2x)^h.

This is eq:curve-integration (06:395-398). On the high curve, a = +1 gives
c_{+1}^{-1} = (1-y)^{-n} exp(-theta/(1-y)). The same steps give
(-1)^s [y^s] g (1-y)^{d_2+1-2h-s} (1-2y)^h. With y = -Y,
[y^s] G(y) = (-1)^s [Y^s] G(-Y), so the sign (-1)^s cancels and the
integral is [Y^s] g(-Y) (1+Y)^{d_2+1-2h-s} (1+2Y)^h (06:399-400). Under
y -> -y the cross factor becomes ((1+x)(1+y)/(1+x+y))^{2I} and
ZL x + ZH y becomes ZL x - ZH y (06:401-406). Both sides are linear in f
(and g), so `check.py` checks them on the monomial basis.

## 5. Lagrange identity and eq:theta-curves (H07, H08)

Lagrange inversion with phi(x) = 1/(1+x) gives
sum_r Q^r [x^r] F(x) phi(x)^r = F(w)/(1 - Q phi'(w)), where w = Q phi(w),
that is, w(1+w) = Q. Then 1 - Q phi'(w) = 1 + Q/(1+w)^2 = (1+2w)/(1+w).
This gives eq:lagrange-hilbert (06:409-412). The proof printed at
06:414-417 is the residue form of the same computation: the geometric sum
is F(x)(1+x)/(x(1+x) - Q), and its simple pole at w has residue
F(w)(1+w)/(1+2w). The identity is linear in F over any coefficient ring
complete in Q, so it also applies when the coefficients of F depend on Q
or on y. This is what applying it first in x' and then in y' needs.

Applying it in x' and then in y' to

    (1+x)^{d_1+1-2h_1} (1+2x)^{h_1} (1+y)^{d_2+1-2h_2} (1+2y)^{h_2}
      ((1+x)(1+y)/(1+x+y))^{2I} exp(alpha x - beta y)

(alpha = p tau ZL, beta = p tau ZH, Q = q e^{pu}) gives

    (1+w)^{d_1+2-2h_1} (1+2w)^{h_1-1} (1+w)^{d_2+2-2h_2} (1+2w)^{h_2-1}
      ((1+w)^2/(1+2w))^{2I} e^{(alpha-beta) w}.

The exponents are d_1+d_2+4-2h_1-2h_2+4I and h_1+h_2-2-2I, which is
eq:theta-curves (06:424-428). Comparing the coefficients of
alpha^a beta^b reduces the exponential to the monomials x^a y^b, and
`check.py` checks those exactly to order Q^7 for eight parameter tuples.

## 6. The first hyperplane coefficient (H09-H11)

z^3 = (u + tau Z)^3 has degree-one part 3u^2 tau Z, so
[u^2 tau] M_3(H) = 3ZH (06:446). Since w(q e^{s}) = sum_n w_n q^n e^{ns},
we get [s^k] w(q e^s) = D^k w_0/k!. So the p^3 u^2 tau (ZH) coefficient of
p tau (ZL - ZH) w is -D^2 w_0/2 (06:454-455). Matching it with
c_H * 3ZH/3! = c_H ZH/2 gives c_H = -D^2 w_0 (06:457).

Closed form: w_0 = (sqrt(1+4q) - 1)/2 and w_0' = (1+4q)^{-1/2}, so
D w_0 = q (1+4q)^{-1/2} and

    D^2 w_0 = q[(1+4q)^{-1/2} - 2q(1+4q)^{-3/2}] = q(1+2q)/(1+4q)^{3/2},

which is 06:463-464. Given eq:shift-derivative and eq:zero-unshifted-c
(inputs), [x]c(q,x,x) = [x_e]c(q,x_e,0) + [x_m]c(q,0,x_m) = -c_H + 0.

## 7. eq:unmarked-theta (H12)

Write classes as multiples of K, with (aK)(bK) = ab s_K. Take A_0 = K,
D = dK, B = -(1+d)K, L = K and H = (1-d)K. Then

    d_1 = (1+2d) s_K,  d_2 = (d^2-1) s_K,  h_1 = s_K + 1,
    h_2 = (1-d)(2-d) s_K/2 + 1,  I = (1-d) s_K,

and the exponents of eq:theta-curves become

    d_1+d_2+4-2h_1-2h_2+4I = s_K[(1+2d) + (d^2-1) - 2 - (1-d)(2-d) + 4(1-d)] = d s_K,
    h_1+h_2-2-2I = s_K[1 + (1-d)(2-d)/2 - 2(1-d)] = d(d+1) s_K/2,

for every d and s_K. This is eq:unmarked-theta (06:480-486).

## 8. The final series and the residue (H13, H14)

By eq:theta-exponential, [p^{3t}] exp(c p^3/3!) = (c/6)^t/t!. Since c has no
constant term in x, [x^t] c^t G(x) = c_1^t G(0) for c = c_1 x + O(x^2). With
c_1 = D^2 w_0 = q(1+2q)(1+4q)^{-3/2} and 1 + 2w_0 = (1+4q)^{1/2}:

    a = (6^t t!)^{-1} [q^N] q^t (1+2q)^t (1+4q)^{-3t/2} (1+w_0)^{ds_K} (1+4q)^{d(d+1)s_K/4}
      = (6^t t!)^{-1} [q^{ds_K-1}] (1+w_0)^{ds_K} (1+2q)^t (1+4q)^E,

using N - t = d s_K - 1. This is eq:scalar-final-series (06:500-507).

Put v = 1 + 2w_0 = sqrt(1+4q). Then q = (v^2-1)/4, dq = v dv/2,
1 + w_0 = (1+v)/2, 1 + 2q = (1+v^2)/2 and 1 + 4q = v^2. The map q -> v is
a local isomorphism from q = 0 to v = 1, so the residue is preserved.
Writing n = d s_K:

    [q^{n-1}] f = Res_{q=0} f dq/q^n
      = Res_{v=1} ((1+v)/2)^n ((1+v^2)/2)^t v^{2E} (v/2) 4^n ((v-1)(v+1))^{-n} dv
      = 2^{n-t-1} Res_{v=1} (1+v^2)^t v^{2E+1} (v-1)^{-n} dv.

This is eq:scalar-residue (06:511-515). For the paper's parameters,
n - t - 1 = -chi, so the prefactor is 2^{-chi}.

## 9. The sign (H16-H19), for every chi

Let omega = (1+v^2)^t v^{4-27chi} (v-1)^{-24chi} dv, with t = 25chi - 1.

- Poles. For chi >= 1, 4 - 27chi < 0, so omega has a pole at v = 0.
  It has a pole of order 24chi at v = 1, where (1+v^2)^t = 2^t is not 0.
  There are no other finite poles.
- Infinity. The coefficient has degree 2t + 4 - 27chi - 24chi = 2 - chi.
  If the degree is at most -2, the residue at infinity is 0. So for
  chi >= 4, Res_0 + Res_1 = 0. For chi >= 16 the degree is at most -14, as
  printed (06:525). For chi = 1, 2, 3 the residue at infinity is not 0
  (`res_inf_nonzero_chi 1,2,3` in output.txt). Those chi are excluded by
  b >= 5, so this does not affect the paper.
- Residue at zero. Res_{v=0} omega = [v^{27chi-5}] (1+v^2)^t (v-1)^{-24chi}.
  Also (v-1)^{-24chi} = (1-v)^{-24chi} because 24chi is even. This is
  06:529-530.
- Positivity (06:532-534). (1-v)^{-m} = sum_j C(m-1+j, j) v^j has positive
  coefficients. (1+v^2)^t = sum_k C(t,k) v^{2k} has nonnegative
  coefficients and constant term 1. So

      Res_0 = sum_{0 <= k <= (27chi-5)/2} C(t,k) C(24chi-1+27chi-5-2k, 27chi-5-2k)
            >= C(51chi-6, 27chi-5) > 0

  for every chi >= 1, since 27chi - 5 >= 0.
- Conclusion. For chi >= 4, Res_1 = -Res_0 < 0, and

      a_{N,t_0} = -2^{-chi} Res_0 / (6^t t!) < 0.

  So a_{N,t_0} is nonzero, and is in fact negative, for every
  chi = (b-1)^2 with b >= 5.

`check.py` computes the series side of a(chi) from the series of w_0 for
chi in {1, ..., 30, 36, 49}. Separately, it computes Res_0, Res_1 and the
residue at infinity for chi = 1, ..., 200. The series side agrees with the
residue side and is negative for all 32 values of chi. The positivity of
Res_0 above holds for every chi >= 1; the formula
a_{N,t_0} = -2^{-chi} Res_0/(6^t t!), and hence the sign, holds for every
chi >= 4. The finite range is a check of the algebra and does not replace
it. For chi = 1, 2, 3 the residue at infinity is -324, -48 and -1
(computed directly at infinity, and the three residues sum to zero).

## 10. From a_{N,t_0} != 0 to the surface bound (H20)

Proposition prop:localization (05:926-956, not checked) gives
a_{N,t_0} T_gamma^{t_0} = 0 in the coefficient algebra over Q. Since
a_{N,t_0} is a nonzero rational, multiplying by its inverse gives
T_gamma^{t_0} = 0 (06:540-545).

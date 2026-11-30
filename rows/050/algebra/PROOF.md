# Family 050: written arguments behind the finite checks

This file gives the short written arguments that carry three checks from the
cases computed in `check.py` to all parameters. It is a written proof, not a
formal one, and it has had AI review only (`REVIEW.md`).

## 1. The matrix data are exact, not sampled

Items M01 to M10, G01 to G03, B01 to B03, X01 and X02 involve no parameter.
They are computed exactly in the field Q(i, sqrt2, sqrt3), with sqrt2 and
sqrt3 taken positive. The field contains every 24th root of unity, since
e^{i pi/12} = (sqrt6 + sqrt2)/4 + i (sqrt6 - sqrt2)/4. So every eigenvalue of
A, B and A^{-1}B lies in the field. The search for eigenvalues among the 24th
roots of unity is complete for these three matrices, because M05 shows that
their characteristic polynomials have roots of orders 6 and 8.

Real signs are decided in Q(sqrt2) only. For p + q sqrt2 with p, q rational
and of opposite signs, the sign is the sign of the term with the larger
absolute value: p if p^2 > 2 q^2, and q sqrt2 if p^2 < 2 q^2.

## 2. Prop 3.1: the bidegrees are nonnegative for every m, n, j

Let m >= 1, let n be even with n - 1 >= 3m, and let 0 <= j < n/2. Then
n - 2j >= 2. Write n = 2j + 2 + t with t >= 0, and s = n - 1 - 3m >= 0. The
printed twisted factors (03-ampleness.tex:115-117) are:

| entry | value | written as |
| --- | --- | --- |
| row 1, first | 18mj + n - 1 | 18mj + 2j + 1 + t |
| row 1, second | 18mj + 24m(n-2j) + n - 1 | 18mj + 24m(2+t) + 2j + 1 + t |
| row 2, first | 18mj + 24m(n-2j) - 3m + n - 1 | 18mj + 24m(2+t) + s |
| row 2, second | 18mj - 3m + n - 1 | 18mj + s |
| row 3 | 9mn + n - 1 | 9m(2+t') + 1 + t' with n = 2 + t' |

Each right side is a sum of nonnegative terms. So every entry is
nonnegative, for all parameters. These rows are also the factors derived
from the filtration: after j pairs of steps the residual is
K^j (x) Sym^(n-2j) V, and its two line quotients, twisted by P^(n-1), give
rows 1 and 2 (A03 and A06). `check.py` item A07 tests the decomposition
exactly on the derived factors: it subtracts c s, with c in {0, 1}, and
checks that the coefficients are nonnegative as a polynomial in (m, j, t).

**Sharpness of the argument (X03).** At j = 0 the row 2 second entry is
exactly s = n - 1 - 3m. So the line factor K^0 (x) L1~^n(-D~) (x) P^(n-1) has
negative second degree whenever n - 1 < 3m. Then that factor has no global
sections, and the global-generation step of the proof (03:122-133) does not
apply to it. This fact concerns the argument only. It says nothing about
whether O(n) is very ample for smaller n; the paper does not claim that
either.

## 3. The trace example in 04-limit.tex:198-204

Let x != 0 and let c be one m-th root of x. The m roots of y^m = x are
c zeta^k, where zeta = e^{2 pi i/m}, and all of them have
|y|^2 = |c|^2 = |x|^{2/m}. So

(1/m) sum (1 + |y|^2) = 1 + |x|^{2/m}.

At x = 0 the only root is 0, counted m times, and the value is 1. F01 checks
the identity exactly for m | 24 and three values of c. For x != 0 the limit of
|x|^{2/m} = exp((2/m) log|x|) as m -> infinity is 1. So the pointwise limit of
the coefficient is 2 for x != 0 and 1 at x = 0, as printed. The plurisubharmonic
representative equals 2 everywhere: a subharmonic function is determined by
its values almost everywhere (the submean argument the paper uses at
04:295-302). This last step is written proof only.

## 4. Symbolic identities

Items L01 to L06, A01 to A06, A08, F02 to F05 and O01 to O03 are identities
in polynomial or rational-function rings. sympy checks them by exact
expansion. In F03 and F04, z and zbar are independent variables (Wirtinger
calculus), and the conjugate of each vector entry is an independent symbol.
This is valid because both sides are polynomials in the jets and their
conjugates. A01 to A06 are linear in m, so their symbolic check covers every
m. A03 and A04 iterate the filtration for even n = 2..40; the closed-form
identity K^j K1 L1~^(n-2j-1) = K^j L1~^(n-2j)(-D~) in A03 and the
summation in A05 are symbolic in n.

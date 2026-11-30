# Written arguments for the family 118 ledger

These short arguments say which ledger items cover all parameters and which
are finite instances. They add no claim about the paper beyond the ledger.

## 1. The inequality certificate

`nonneg_poly(expr, lows)` substitutes x = lo_x + y_x for each variable and
accepts when every coefficient of the expanded polynomial in the y's is
nonnegative (with a positive constant term for a strict inequality). For
y >= 0 every monomial is then nonnegative, so expr >= 0 (> 0) on the box
x >= lo. The test is sufficient, not necessary, so it can reject a true
inequality but never accepts a false one. `positive_rational` applies it to
the numerator and to the denominator of a rational function after
certifying that the denominator has a fixed strict sign on the box.

Items that use only symbolic identities and this certificate (G04, G05,
G07 first half, G08 first half, C01-C03, E06-E08, N01, L01, F01, F03,
S01-S06) hold for all parameter values in the stated domains. C01-C03 and E08
are symbolic in d, R, tree sizes and P, but are computed for four fixed
graphs; for a general graph the same sums follow from
sum_v deg(v) = 2m, which is the only graph input of those counts.

## 2. Finite instances

G06, G09, N02, F04 (toy grid), T03-T05 (d = 1, 2), E09 (n <= 7), L02 (three
labels), F02 (a grid of points) and K04 (at most two clauses) are finite
instances of statements about all parameters. The paper's written proofs
cover the general case; these items are sanity checks of the printed
construction and of the arithmetic, not proofs of the general statements.
E01-E05 are complete for what they check. The primary score depends only
on the subclass, and all 6188 five-multisets of the 13 subclasses are
enumerated, so E03 and E04 prove outright the lemma's second sentence: a
five-item tuple has zero total primary score if and only if its subclass
multiset is one of the four table rows. They do not evaluate item sizes.
The first sentence (sizes in (1/6, 1), so at most five items per bin)
follows from E06 and the bounds |p| < P_0, |q| <= 2Q_n, |w| <= 6.

## 3. The binding threshold (X01)

`instance.tex:35` requires d >= max{72K, 120K/rho}. The inequality
120K/rho >= 72K holds exactly when rho <= 5/3. The gap theorem fixes
rho = 1/8 (`consequences.tex:10`), so the condition is d >= 960K, and
72K is not binding. The paper's soundness proof uses d >= 72K at
`soundness.tex:287` and `:319`, d >= 12K at `:344` and d >= 120K/rho at
`:349`, all implied by the single printed condition.

## 4. The factor-2 margin (S07)

The cover-size chain gives |C| <= k + 12Kn/d + 48Kn/d = k + 60Kn/d. The
last step, 60Kn/d <= rho n, needs only d >= 60K/rho. With the other uses
(d >= 72K, d >= 12K), the chain needs d >= max{72K, 60K/rho}, which is
480K at rho = 1/8 and 5760K at rho = 1/96. The printed 120K/rho is twice
the last requirement. This is a remark about slack, not an error: the
printed condition is sufficient.

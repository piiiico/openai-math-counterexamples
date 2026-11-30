#!/usr/bin/env python3
"""Independent exact checker for the family 053 scalar chain.

Source: sections 05 and 06 (05-quot.tex, 06-coefficient.tex) of
"A high-arity counterexample to Pixton completeness in Chow",
openai/math commit fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb.

Run:
    uv run --no-project --python 3.13 --with sympy==1.14.0 python independent_check.py
    uv run --no-project --python 3.13 --with sympy==1.14.0 python independent_check.py \
        --negative-control NAME

Every verdict is exact.  Symbolic identities must reduce to exactly 0 in
sympy; numbers are Python integers or fractions.Fraction.  No ``assert`` is
used for verification, so ``python -O`` behaves identically.  Stdout carries
only the canonical summary (plus optional lines starting with "# ");
progress goes to stderr.
"""

from __future__ import annotations

import argparse
import hashlib
import math
import sys
import time
from fractions import Fraction
from operator import mul as _mul

import sympy as sp

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)

SOURCE_COMMIT = "fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb"
ITEM_IDS = ("P01", "P02", "P03") + tuple(f"H{i:02d}" for i in range(1, 21))
EXPECTED = dict.fromkeys(ITEM_IDS, "holds")
# H01 relabelled from "corrected" to "holds" at the coordinator's request
# (see NOTES.md): 06:330 is read as the paragraph states it (06:313-314).
SERIES = tuple(range(1, 31)) + (36, 49)
SIGN = tuple(range(1, 201))
CONTROLS = (
    "d-two",
    "E-sign",
    "drop-1p2q",
    "N-plus-one",
    "lagrange-no-jacobian",
    "genus-exponent",
)


# ---------------------------------------------------------------------------
# infrastructure
# ---------------------------------------------------------------------------


class CheckError(Exception):
    """An exact computation could not be completed as specified."""


def fail(msg):
    raise CheckError(msg)


def progress(msg):
    print(msg, file=sys.stderr, flush=True)


class Result:
    """Collects named sub-checks of one item."""

    def __init__(self):
        self.failed = []

    def check(self, name, cond):
        if not cond:
            self.failed.append(name)

    def verdict(self):
        if self.failed:
            return "fails", "; ".join(self.failed)
        return "holds", ""


class Config:
    """The six negative controls each change exactly one input."""

    def __init__(self, control=None):
        self.control = control
        self.d = 2 if control == "d-two" else 3  # parameter formulas 05:21-22
        self.E_sign = -1 if control == "E-sign" else 1  # eq:scalar-final-series
        self.keep_1p2q = control != "drop-1p2q"  # eq:scalar-final-series
        self.N_plus_one = control == "N-plus-one"  # N = t + d s_K
        self.lagrange_jacobian = control != "lagrange-no-jacobian"
        self.genus_coeff = 1 if control == "genus-exponent" else 2  # eq:curve-integration


class Params:
    """Parameters of 05:21-22, 05:93, 05:736-737, 06:9-11 and 06:506."""

    def __init__(self, chi, cfg):
        d = cfg.d
        self.chi = chi
        self.d = d
        self.s_K = 8 * chi
        self.t0 = Fraction(chi) + Fraction(d * (d - 1), 2) * self.s_K - 1
        self.t = self.t0
        self.nu = self.t0 - 1
        self.N = (self.t if cfg.N_plus_one else self.nu) + d * self.s_K
        self.ds = d * self.s_K
        self.unmarked_exp = Fraction(d * (d + 1) * self.s_K, 2)  # eq:unmarked-theta
        self.E = cfg.E_sign * (Fraction(d * (d + 1) * self.s_K, 4) - Fraction(3, 2) * self.t)


def exact_div(a, b):
    q, r = divmod(a, b)
    if r:
        fail(f"non-exact division by {b}")
    return q


def as_int(x, what):
    x = Fraction(x)
    if x.denominator != 1:
        fail(f"{what} = {x} is not an integer")
    return x.numerator


def binom_reflect(m, k):
    """Generalized binomial C(m, k), integer m, via upper negation for m < 0."""
    if k < 0:
        return 0
    if m >= 0:
        return math.comb(m, k)
    return (-1) ** k * math.comb(k - m - 1, k)


def binom_product(m, k):
    """Generalized binomial C(m, k) = m(m-1)...(m-k+1)/k! from the definition."""
    if k < 0:
        return 0
    return exact_div(math.prod(range(m, m - k, -1)), math.factorial(k))


def sbinom(e, k):
    """Symbolic generalized binomial coefficient."""
    return sp.Mul(*[e - i for i in range(k)]) / sp.factorial(k)


# --- exact integer power series (truncated) --------------------------------


def trim(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return a


def tmul(a, b, n):
    """Schoolbook product of integer series modulo q^(n+1)."""
    a = trim(a[: n + 1])
    b = trim(b[: n + 1])
    out = [0] * (n + 1)
    if not a or not b:
        return out
    if len(a) > len(b):
        a, b = b, a
    la, lb = len(a), len(b)
    br = b[::-1]
    for k in range(min(n, la + lb - 2) + 1):
        lo = k - lb + 1 if k >= lb else 0
        hi = k if k < la else la - 1
        s0 = lb - 1 - k
        out[k] = sum(map(_mul, a[lo : hi + 1], br[s0 + lo : s0 + hi + 1]))
    return out


def dot_coeff(a, b, n):
    """[q^n] of a*b."""
    return sum(a[i] * b[n - i] for i in range(n + 1) if i < len(a) and n - i < len(b))


class SeriesPowers:
    """Powers of one integer series by repeated squaring (binary exponentiation)."""

    def __init__(self, base, n):
        self.n = n
        self.sq = [list(base[: n + 1])]
        self.memo = {}

    def square(self, i):
        while len(self.sq) <= i:
            self.sq.append(tmul(self.sq[-1], self.sq[-1], self.n))
        return self.sq[i]

    def power(self, e):
        if e < 0:
            fail("negative series power")
        if e in self.memo:
            return self.memo[e]
        if e >= 2 and (e - 1) in self.memo:
            r = tmul(self.memo[e - 1], self.sq[0], self.n)
        else:
            r = [1]
            for i in range(e.bit_length()):
                if (e >> i) & 1:
                    r = tmul(r, self.square(i), self.n)
        self.memo[e] = r
        return r


# --- sympy-coefficient truncated series in one variable ---------------------


def sps_mul(a, b, K):
    out = []
    for k in range(K + 1):
        acc = 0
        for i in range(k + 1):
            if i < len(a) and k - i < len(b):
                acc += a[i] * b[k - i]
        out.append(sp.expand(acc))
    return out


def sps_exp(a, K):
    """exp of a series with zero constant term: m E_m = sum_k k a_k E_{m-k}."""
    if sp.expand(a[0]) != 0:
        fail("sps_exp needs zero constant term")
    e = [sp.Integer(1)] + [sp.Integer(0)] * K
    for m in range(1, K + 1):
        acc = 0
        for k in range(1, m + 1):
            if k < len(a):
                acc += k * a[k] * e[m - k]
        e[m] = sp.expand(acc / m)
    return e


def sps_pow_list(w, K):
    """[w^0, w^1, ..., w^K] truncated at degree K."""
    pw = [[sp.Integer(1)] + [sp.Integer(0)] * K]
    for _ in range(K):
        pw.append(sps_mul(pw[-1], w, K))
    return pw


def sps_compose(coeffs, wpows, K):
    """sum_k coeffs[k] w^k."""
    out = [sp.Integer(0)] * (K + 1)
    for k, c in enumerate(coeffs[: K + 1]):
        for m in range(K + 1):
            out[m] += c * wpows[k][m]
    return [sp.expand(c) for c in out]


def zero(expr):
    return sp.expand(expr) == 0


def log_sum(factors):
    """sum e*log(b), each log expanded after factoring its base."""
    total = 0
    for base, e in factors:
        total += e * sp.expand_log(sp.log(sp.factor(sp.simplify(base))), force=True)
    return sp.expand(total)


# ---------------------------------------------------------------------------
# shared heavy data
# ---------------------------------------------------------------------------


class Context:
    def __init__(self, cfg):
        self.cfg = cfg
        self._params = {}
        self._W = None
        self._a_num = None
        self._rhs_num = None
        self._res = None

    def params(self, chi):
        if chi not in self._params:
            self._params[chi] = Params(chi, self.cfg)
        return self._params[chi]

    # w_0 from the symbolic solution of w(1+w) = Q ------------------------
    def w0(self, n):
        if self._W is not None and len(self._W) > n:
            return self._W
        Q, w = sp.symbols("Q w")
        roots = sp.solve(sp.Eq(w * (1 + w), Q), w)
        small = [r for r in roots if sp.simplify(r.subs(Q, 0)) == 0]
        if len(small) != 1:
            fail("w(1+w) = Q: no unique root with w(0) = 0")
        root = small[0]
        if sp.simplify(root - (sp.sqrt(1 + 4 * Q) - 1) / 2) != 0:
            fail("unexpected form of the small root")
        # binomial series of (1+4Q)^(1/2): w_0 = sum_{k>=1} (1/2) C(1/2,k) 4^k Q^k
        W = [0]
        c = Fraction(1)
        for k in range(1, n + 1):
            c = c * (Fraction(1, 2) - (k - 1)) / k
            W.append(as_int(c * 4**k / 2, "w0 coefficient"))
        ser = sp.series(root, Q, 0, 16).removeO()
        for k in range(min(16, n + 1)):
            if sp.Integer(W[k]) != ser.coeff(Q, k):
                fail("w0 binomial coefficients disagree with sympy series")
        rel = tmul(W, [1] + W[1:], n)
        if rel != [0, 1] + [0] * (n - 1):
            fail("computed w0 does not satisfy w0 (1 + w0) = q")
        self._W = W
        return W

    # a(chi) numerators from the series of w_0 --------------------------
    def a_numerators(self):
        """[q^N] (D^2 w0)^t (1+w0)^(d s_K) (1+2w0)^(d(d+1)s_K/2), chi in SERIES."""
        if self._a_num is not None:
            return self._a_num
        t_start = time.time()
        P = {chi: self.params(chi) for chi in SERIES}
        n_need = {}
        exps = {}
        for chi in SERIES:
            p = P[chi]
            t = as_int(p.t, "t")
            n_need[chi] = as_int(p.N - p.t, "N - t")
            if n_need[chi] < 0:
                fail("N < t")
            exps[chi] = (t, as_int(p.ds, "d s_K"), as_int(p.unmarked_exp, "d(d+1)s_K/2"))
        n_max = max(n_need.values())
        W = self.w0(n_max + 1)
        # script-D^2 w0 = sum n^2 W_n q^n; (D^2 w0)^t = q^t g^t with g below
        g = [(k + 1) ** 2 * W[k + 1] for k in range(n_max + 1)]
        U = [1] + W[1 : n_max + 1]
        V = [1] + [2 * c for c in W[1 : n_max + 1]]
        if SERIES[0] != 1:
            fail("SERIES must start at 1")
        base = exps[1]
        step = tuple(exps[2][i] - exps[1][i] for i in range(3))
        for chi in SERIES:
            want = tuple(base[i] + (chi - 1) * step[i] for i in range(3))
            if exps[chi] != want or min(base) < 0 or min(step) < 0:
                fail("exponents are not affine in chi with nonnegative data")
        pows = [SeriesPowers(s, n_max) for s in (g, U, V)]

        def monomial(e):
            r = [1]
            for pw, ei in zip(pows, e):
                r = tmul(r, pw.power(ei), n_max)
            return r

        C = monomial(base)  # integrand series (divided by q^t) at chi = 1
        B0 = monomial(step)  # factor contributed by chi -> chi + 1
        progress(f"  series C, B0 built ({time.time() - t_start:.1f}s)")
        B0pow = SeriesPowers(B0, n_max)
        out = {}
        for chi in SERIES:
            n = n_need[chi]
            m = chi - 1
            if m == 0:
                out[chi] = C[n] if n < len(C) else 0
                continue
            bits = [i for i in range(m.bit_length()) if (m >> i) & 1]
            R = C
            for i in bits[:-1]:
                R = tmul(R, B0pow.square(i), n)
            out[chi] = dot_coeff(R, B0pow.square(bits[-1]), n)
        progress(f"  a(chi) numerators done ({time.time() - t_start:.1f}s)")
        self._a_num = out
        return out

    def a_values(self):
        num = self.a_numerators()
        out = {}
        for chi in SERIES:
            t = as_int(self.params(chi).t, "t")
            out[chi] = Fraction(num[chi], 6**t * math.factorial(t))
        return out

    # right side of eq:scalar-final-series by closed binomial sums --------
    def rhs_numerators(self):
        if self._rhs_num is not None:
            return self._rhs_num
        t_start = time.time()
        out = {}
        for chi in SERIES:
            out[chi] = rhs_closed(self.params(chi), self.cfg)
        progress(f"  closed right sides done ({time.time() - t_start:.1f}s)")
        self._rhs_num = out
        return out

    # residues for chi in SIGN --------------------------------------------
    def residues(self):
        if self._res is not None:
            return self._res
        t_start = time.time()
        out = {}
        for chi in SIGN:
            p = self.params(chi)
            out[chi] = {
                "res0": res0_printed(chi),
                "res0_diff": res0_from_differential(p),
                "res1": res1_closed(p),
                "resinf_direct": resinf_direct(p),
            }
            r = out[chi]
            r["resinf"] = -(r["res0"] + r["res1"])
        progress(f"  residues done ({time.time() - t_start:.1f}s)")
        self._res = out
        return out


def lagrange_power_coeff(a, i):
    """[q^i](1+w0)^a by Lagrange inversion of w0 = q/(1+w0): (a/i) C(a-i-1, i-1)."""
    if i == 0:
        return 1
    return exact_div(a * binom_reflect(a - i - 1, i - 1), i)


def rhs_closed(p, cfg):
    """[q^(d s_K - 1)] (1+w0)^(d s_K) (1+2q)^t (1+4q)^E as a closed binomial sum."""
    t = as_int(p.t, "t")
    ds = as_int(p.ds, "d s_K")
    two_E = as_int(2 * p.E, "2E")
    n = ds - 1
    U = [lagrange_power_coeff(ds, i) for i in range(n + 1)]
    A = [math.comb(t, j) * 2**j for j in range(min(t, n) + 1)] if cfg.keep_1p2q else [1]
    Bc = [1]  # C(E,k) 4^k = C(E,k-1) 4^(k-1) * 2(2E - 2(k-1))/k
    for k in range(1, n + 1):
        Bc.append(exact_div(Bc[-1] * 2 * (two_E - 2 * (k - 1)), k))
    return dot_coeff(U, tmul(A, Bc, n), n)


def res0_printed(chi):
    """Res_0(chi) = [v^(27chi-5)] (1+v^2)^(25chi-1) (1-v)^(-24chi) (06:529-530)."""
    M, T, a = 27 * chi - 5, 25 * chi - 1, 24 * chi
    if M < 0:
        return 0
    term = math.comb(a - 1 + M, M)
    total = term
    for k in range(min(T, M // 2)):
        m = M - 2 * k
        nn = a - 1 + m
        term = exact_div(term * (T - k) * m * (m - 1), (k + 1) * nn * (nn - 1))
        total += term
    return total


def differential_exponents(p):
    t = as_int(p.t, "t")
    ds = as_int(p.ds, "d s_K")
    e = as_int(2 * p.E + 1, "2E+1")
    return t, ds, e


def res0_from_differential(p):
    """Res_{v=0} of (1+v^2)^t v^(2E+1) (v-1)^(-ds) dv, using the binomial series of
    (v-1)^(-ds) = sum_m C(-ds, m) (-1)^(-ds-m) v^m (generalized binomial, by definition)."""
    t, ds, e = differential_exponents(p)
    L = -e - 1
    if L < 0:
        return 0
    a = -ds
    term = binom_product(a, L) * (-1) ** ((a - L) % 2)
    total = term
    for k in range(min(t, L // 2)):
        m = L - 2 * k
        term = exact_div(term * (t - k) * m * (m - 1), (k + 1) * (a - m + 2) * (a - m + 1))
        total += term
    return total


def res1_closed(p):
    """Res_{v=1}: with v = 1+u, (1+v^2)^t v^(2E+1) = sum_k C(t,k) (1+u)^(2k+2E+1), so
    Res_1 = sum_k C(t,k) C(2k+2E+1, ds-1) (generalized binomials)."""
    t, ds, e = differential_exponents(p)
    j = ds - 1
    total = 0
    kneg = min(t, (-e - 1) // 2) if e < 0 else -1  # last k with 2k+e <= -1
    if kneg >= 0:
        term = binom_reflect(e, j)
        total = term
        for k in range(kneg):
            m = e + 2 * k
            term = exact_div(
                term * (t - k) * (m + 2) * (m + 1), (k + 1) * (m + 2 - j) * (m + 1 - j)
            )
            total += term
    for k in range(kneg + 1, t + 1):
        m = e + 2 * k
        if m >= j:
            total += math.comb(t, k) * math.comb(m, j)
    return total


def resinf_direct(p):
    """Res_{v=inf} from the expansion at infinity: f = v^delta S(1/v),
    S(x) = (1+x^2)^t (1-x)^(-ds); Res_inf = -[x^(delta+1)] S."""
    t, ds, e = differential_exponents(p)
    m = 2 * t + e - ds + 1
    if m < 0:
        return 0
    S = sum(
        math.comb(t, k) * math.comb(ds - 1 + m - 2 * k, m - 2 * k)
        for k in range(min(t, m // 2) + 1)
    )
    return -S


# ---------------------------------------------------------------------------
# items
# ---------------------------------------------------------------------------


def item_P01(ctx):
    res = Result()
    chi = sp.Symbol("chi")
    d = ctx.cfg.d
    s_K = 8 * chi
    t0 = chi + sp.Rational(d * (d - 1), 2) * s_K - 1
    res.check("t0 = 25 chi - 1 symbolically", zero(t0 - (25 * chi - 1)))
    res.check(
        "t0 = 25 chi - 1 for chi in SIGN",
        all(ctx.params(c).t0 == 25 * c - 1 for c in SIGN),
    )
    return res.verdict()


def item_P02(ctx):
    res = Result()
    t0, d, s = sp.symbols("t0 d s")
    nu = t0 - 1
    N = (t0 if ctx.cfg.N_plus_one else nu) + d * s
    res.check("N = t - 1 + d s_K", zero(N - (t0 - 1 + d * s)))
    res.check("N - t = d s_K - 1", zero((N - t0) - (d * s - 1)))
    res.check(
        "N - t = d s_K - 1 for chi in SIGN",
        all(ctx.params(c).N - ctx.params(c).t == ctx.params(c).ds - 1 for c in SIGN),
    )
    return res.verdict()


def item_P03(ctx):
    res = Result()
    chi, d, s = sp.symbols("chi d s")

    def pair(a, b):  # classes a K, b K with K^2 = s_K
        return a * b * s

    D, K = d, 1
    dim_D = chi + pair(D, D - K) / 2 - 1
    res.check("RR arithmetic", zero(dim_D - (chi + d * (d - 1) * s / 2 - 1)))
    t0_general = chi + d * (d - 1) / sp.Integer(2) * s - 1
    res.check("equals t0 (general d)", zero(dim_D - t0_general))
    res.check(
        "equals 25 chi - 1 at d = 3, s_K = 8 chi",
        zero(dim_D.subs({d: 3, s: 8 * chi}) - (25 * chi - 1)),
    )
    return res.verdict()


def _e(a, rho):
    return rho + a


def _c(a, rho):
    return 1 + a * rho


def item_H01(ctx):
    eps, delta = sp.symbols("epsilon delta")
    kK, kA, kD = sp.symbols("K_i A_i D_i")
    K, A0, D = eps * kK, eps * kA, eps * kD  # line classes at position i
    B = -A0 - D

    def root(M):
        return M - delta

    factor = _e(1, -root(K + A0)) / (_e(1, -root(K - B)) * _e(-1, root(-B)))
    printed = 1 / (1 + delta - (A0 + 2 * D))

    def trunc(f):  # all products of two line classes at position i vanish: eps^2 = 0
        return sp.cancel(sp.together(f.subs(eps, 0) + eps * sp.diff(f, eps).subs(eps, 0)))

    # Paragraph reading (06:313-314, "After the Euler restrictions ...
    # including their signs"): each low position carries one factor -1 of
    # the restriction sign (-1)^r of 06:296.
    with_restriction_sign = trunc(-factor - printed) == 0
    raw_is_negative = trunc(factor + printed) == 0
    if with_restriction_sign and raw_is_negative:
        return "holds", ("reading note: with the restriction sign of 06:296 the factor is as printed;"
                         " the raw low-ratio factor is -1/(1+delta_i-(A_0+2D)_i)")
    return "fails", "position factor does not match the printed one with the restriction sign"


def _truncate_all(f, epss):
    for ep in epss:
        f = f.subs(ep, 0) + ep * sp.diff(f, ep).subs(ep, 0)
    return sp.cancel(sp.together(f))


def item_H02(ctx):
    res = Result()
    rho = sp.symbols("rho0:3")
    res.check(
        "e(E^dual) = (-1)^rk e(E)",
        zero(sp.Mul(*[-x for x in rho]) - (-1) ** 3 * sp.Mul(*rho)),
    )
    for r in range(3):
        for s in range(3):
            lhs = sp.Integer(-1) ** (r + s)  # restriction sign of 06:296
            rhs = sp.Integer(-1) ** s
            epss = []
            for i in range(r):
                ep, de, kK, kA, kD = sp.symbols(f"eps{i} delta{i} K{i} A{i} D{i}")
                epss.append(ep)
                K, A0, D = ep * kK, ep * kA, ep * kD
                B = -A0 - D
                lhs *= _e(1, -(K + A0 - de)) / (_e(1, -(K - B - de)) * _e(-1, -B - de))
                rhs /= _c(-1, A0 + 2 * D - de)
            for j in range(s):
                ep, de, kA, kD = sp.symbols(f"epsh{j} deltah{j} Ah{j} Dh{j}")
                epss.append(ep)
                B = -(ep * kA) - ep * kD
                lhs /= _e(1, B - de)  # e_{1-x}(B^[s]) at x = 0
                rhs /= _c(1, B - de)
            res.check(f"curve-one-body r={r} s={s}", _truncate_all(lhs - rhs, epss) == 0)
    return res.verdict()


def item_H03(ctx):
    res = Result()
    lam, X, Y = sp.symbols("lambda x y")
    order = 8
    ch = sp.exp(lam * X) * (1 - sp.exp(-lam * X)) * (1 - sp.exp(-lam * Y))
    chs = sp.expand(sp.series(ch, lam, 0, order + 1).removeO())
    chk = [chs.coeff(lam, k) for k in range(order + 1)]
    res.check("virtual rank 0", zero(chk[0]))
    a = 1  # weight one: log e_a = rk log a + sum (-1)^(k-1) (k-1)! ch_k / a^k
    printed = (1 + lam * X) * (1 - lam * Y) / (1 + lam * X - lam * Y)
    lp = sp.expand(sp.series(sp.log(printed), lam, 0, order + 1).removeO())
    for k in range(1, order + 1):
        mine = (-1) ** (k - 1) * sp.factorial(k - 1) * chk[k] / sp.Integer(a) ** k
        res.check(f"log Euler degree {k}", zero(mine - lp.coeff(lam, k)))
    return res.verdict()


def item_H04(ctx):
    res = Result()
    lam, x, th, r, d1, h, a = sp.symbols("lambda x theta r d1 h a")
    order = 7
    n = r - d1 - 1 + h
    ch = d1 + 1 - h + (n + lam * th) * sp.exp(-lam * x)
    chs = sp.expand(sp.series(ch, lam, 0, order + 1).removeO())
    chk = [chs.coeff(lam, k) for k in range(order + 1)]
    res.check("rank r", zero(chk[0] - r))
    printed = (1 - a * lam * x) ** n * sp.exp(a * lam * th / (1 - a * lam * x))
    lp = sp.expand(
        sp.series(sp.expand_log(sp.log(printed), force=True), lam, 0, order + 1).removeO()
    )
    for k in range(1, order + 1):
        mine = (-1) ** (k - 1) * sp.factorial(k - 1) * a**k * chk[k]
        res.check(f"log c_a degree {k}", zero(mine - lp.coeff(lam, k)))
    return res.verdict()


def _symmetric_power_integral(r, h, deg, a, fcoeffs, var, th, sign):
    """Integral over C^(r) (genus h) of f(var) c_a(line^[r])^(-1) times sign, where
    c_a is built from the Chern character d1+1-h+(r-d1-1+h+theta)exp(-var) and the
    integral uses int var^(r-j) theta^j / j! = C(h, j)."""
    n = r - deg - 1 + h
    chk = [deg + 1 - h + n] + [
        n * (-var) ** k / sp.factorial(k) + th * (-var) ** (k - 1) / sp.factorial(k - 1)
        for k in range(1, r + 1)
    ]
    logc = [sp.Integer(0)] + [
        (-1) ** (k - 1) * sp.factorial(k - 1) * sp.Integer(a) ** k * chk[k]
        for k in range(1, r + 1)
    ]
    inv = sps_exp([-c for c in logc], r)
    fser = [fcoeffs[k] * var**k for k in range(r + 1)]
    integrand = sp.expand(sign * sps_mul(fser, inv, r)[r])
    poly = sp.Poly(integrand, var, th)
    return sp.expand(
        sum(
            poly.coeff_monomial(var ** (r - j) * th**j) * sp.factorial(j) * sbinom(h, j)
            for j in range(r + 1)
        )
    )


def _extract(r, coeffs_signed, e1, h):
    """[z^r] F(z) (1+z)^e1 (1+2z)^h for F with the given coefficients."""
    total = 0
    for i in range(r + 1):
        for b in range(r - i + 1):
            c = r - i - b
            total += coeffs_signed[i] * sbinom(e1, b) * sbinom(h, c) * 2**c
    return sp.expand(total)


def item_H05(ctx):
    res = Result()
    d1, h = sp.symbols("d1 h1")
    x, th = sp.symbols("x theta")
    for r in range(6):
        f = sp.symbols(f"f0:{r + 1}")
        integral = _symmetric_power_integral(r, h, d1, -1, f, x, th, 1)
        e1 = d1 + 1 - ctx.cfg.genus_coeff * h - r
        res.check(f"curve-integration r={r}", zero(integral - _extract(r, f, e1, h)))
    return res.verdict()


def item_H06(ctx):
    res = Result()
    d2, h = sp.symbols("d2 h2")
    y, th = sp.symbols("y theta")
    for s in range(6):
        g = sp.symbols(f"g0:{s + 1}")
        integral = _symmetric_power_integral(s, h, d2, 1, g, y, th, (-1) ** s)
        gneg = [(-1) ** i * g[i] for i in range(s + 1)]
        res.check(
            f"high-curve integration s={s}",
            zero(integral - _extract(s, gneg, d2 + 1 - 2 * h - s, h)),
        )
    xp, yp, I, p, tau, ZL, ZH = sp.symbols("x' y' I p tau Z_L Z_H")
    cross_349 = ((1 + xp) * (1 - yp) / (1 + xp - yp)) ** (2 * I)
    cross_403 = ((1 + xp) * (1 + yp) / (1 + xp + yp)) ** (2 * I)
    res.check("cross factor 06:403", sp.simplify(cross_349.subs(yp, -yp) - cross_403) == 0)
    inc_357 = sp.exp(p * tau * (ZL * xp + ZH * yp))
    inc_406 = sp.exp(p * tau * (ZL * xp - ZH * yp))
    res.check("incidence 06:406", sp.simplify(inc_357.subs(yp, -yp) - inc_406) == 0)
    return res.verdict()


def _small_root():
    Q, w = sp.symbols("Q w")
    roots = sp.solve(sp.Eq(w * (1 + w), Q), w)
    small = [r for r in roots if sp.simplify(r.subs(Q, 0)) == 0]
    other = [r for r in roots if sp.simplify(r.subs(Q, 0)) != 0]
    if len(small) != 1 or len(other) != 1:
        fail("root selection for w(1+w) = Q")
    return Q, small[0], other[0]


def item_H07(ctx):
    res = Result()
    Q, wq, wother = _small_root()
    M = 8
    f = sp.symbols(f"f0:{M + 1}")
    lhs = [
        sp.expand(sum(f[i] * sbinom(-r, r - i) for i in range(r + 1))) for r in range(M + 1)
    ]
    wser = sp.series(wq, Q, 0, M + 1).removeO()
    wcoef = [wser.coeff(Q, k) for k in range(M + 1)]
    wpows = sps_pow_list(wcoef, M)
    Fw = sps_compose(list(f), wpows, M)
    if ctx.cfg.lagrange_jacobian:
        jac = sp.series((1 + wq) / (1 + 2 * wq), Q, 0, M + 1).removeO()
        rhs = sps_mul(Fw, [jac.coeff(Q, k) for k in range(M + 1)], M)
    else:
        rhs = Fw
    for r in range(M + 1):
        res.check(f"lagrange-hilbert Q^{r}", zero(lhs[r] - rhs[r]))
    # geometric-series step: sum_r Q^r x^(-r-1) (1+x)^(-r) = (1+x)/(x(1+x) - Q)
    x = sp.Symbol("x")
    R = 6
    geo = sum(Q**r / (x ** (r + 1) * (1 + x) ** r) for r in range(R + 1))
    tele = geo * (x * (1 + x) - Q) - (1 + x) * (1 - (Q / (x * (1 + x))) ** (R + 1))
    res.check("geometric series", sp.cancel(sp.together(tele)) == 0)
    # residue at the small root of the simple pole
    Fn = sp.Function("F")
    res.check("factorization", zero((x - wq) * (x - wother) - (x * (1 + x) - Q)))
    res.check("small root", wq.subs(Q, 0) == 0 and wother.subs(Q, 0) == -1)
    residue = (Fn(x) * (1 + x) / (x - wother)).subs(x, wq)
    res.check(
        "residue at small root",
        sp.simplify(residue - Fn(wq) * (1 + wq) / (1 + 2 * wq)) == 0,
    )
    return res.verdict()


def _theta_curves_coeffs(vals, order, genus_coeff):
    """Q-coefficients of the double sum (LHS) and of exp(06:424-428) (RHS)."""
    d1, d2, h1, h2, I, al, be = vals
    Q, wq, _ = _small_root()
    lhs = []
    for n in range(order + 1):
        total = 0
        for r in range(n + 1):
            s = n - r
            eX = d1 + 1 - genus_coeff * h1 - r + 2 * I
            eY = d2 + 1 - 2 * h2 - s + 2 * I
            X = sps_mul(
                sps_mul(
                    [sbinom(eX, k) for k in range(r + 1)],
                    [sbinom(h1, k) * 2**k for k in range(r + 1)],
                    r,
                ),
                [al**k / sp.factorial(k) for k in range(r + 1)],
                r,
            )
            Y = sps_mul(
                sps_mul(
                    [sbinom(eY, k) for k in range(s + 1)],
                    [sbinom(h2, k) * 2**k for k in range(s + 1)],
                    s,
                ),
                [(-be) ** k / sp.factorial(k) for k in range(s + 1)],
                s,
            )
            for a in range(r + 1):
                for b in range(s + 1):
                    bv = sbinom(-2 * I, a + b) * sp.binomial(a + b, a)
                    total += X[r - a] * Y[s - b] * bv
        lhs.append(sp.expand(total))
    A = d1 + d2 + 4 - 2 * h1 - 2 * h2 + 4 * I
    B = h1 + h2 - 2 - 2 * I
    wser = sp.series(wq, Q, 0, order + 1).removeO()
    wpows = sps_pow_list([wser.coeff(Q, k) for k in range(order + 1)], order)
    pa = sps_compose([sbinom(A, k) for k in range(order + 1)], wpows, order)
    pb = sps_compose([sbinom(B, k) * 2**k for k in range(order + 1)], wpows, order)
    pe = sps_compose([(al - be) ** k / sp.factorial(k) for k in range(order + 1)], wpows, order)
    rhs = sps_mul(sps_mul(pa, pb, order), pe, order)
    return lhs, rhs


def item_H08(ctx):
    res = Result()
    symb = sp.symbols("d1 d2 h1 h2 I alpha beta")  # alpha = p tau Z.L, beta = p tau Z.H
    lhs, rhs = _theta_curves_coeffs(symb, 3, ctx.cfg.genus_coeff)
    for n in range(4):
        res.check(f"theta-curves symbolic Q^{n}", zero(lhs[n] - rhs[n]))
    nums = (
        sp.Integer(7),
        sp.Integer(-4),
        sp.Integer(3),
        sp.Integer(2),
        sp.Integer(-1),
        sp.Rational(1, 3),
        sp.Rational(-2, 5),
    )
    lhs, rhs = _theta_curves_coeffs(nums, 7, ctx.cfg.genus_coeff)
    for n in range(8):
        res.check(f"theta-curves numeric Q^{n}", zero(lhs[n] - rhs[n]))
    return res.verdict()


def item_H09(ctx):
    res = Result()
    u, tau, Z, H, lam = sp.symbols("u tau Z H lambda")
    z = u + tau * lam * Z  # lambda marks cohomological degree / 2
    top = sp.expand(z**3 * lam * H).coeff(lam, 2)  # surface integral = top degree part
    res.check("[u^2 tau] M_3(H) = 3 ZH", zero(top.coeff(u, 2).coeff(tau, 1) - 3 * Z * H))
    return res.verdict()


def _D2w0():
    q = sp.Symbol("q", positive=True)
    w0 = (sp.sqrt(1 + 4 * q) - 1) / 2
    return q, w0, q * sp.diff(q * sp.diff(w0, q), q)


def item_H10(ctx):
    res = Result()
    q, w0, D2w0 = _D2w0()
    p, u, tau, ZL, ZH = sp.symbols("p u tau Z_L Z_H")
    w = w0.subs(q, q * sp.exp(p * u))  # Q = q exp(p u)
    first_two = sp.log(1 + w) + sp.log(1 + 2 * w)
    res.check("first two terms have no tau", sp.diff(first_two, tau) == 0)
    last = p * tau * (ZL - ZH) * w
    c3 = sp.expand(sp.diff(last, p, 3).subs(p, 0) / 6)
    coef = c3.coeff(u, 2).coeff(tau, 1).coeff(ZH, 1)
    res.check("coefficient -D^2 w0 / 2", sp.simplify(coef + D2w0 / 2) == 0)
    cH = sp.Symbol("c_H")
    # [p^3 u^2 tau ZH] of c_H M_3(H) p^3/3!, with [u^2 tau] M_3(H) = 3 ZH (H09)
    sol = sp.solve(sp.Eq(cH * 3 / sp.factorial(3), coef), cH)
    res.check("c_H = -D^2 w0", len(sol) == 1 and sp.simplify(sol[0] + D2w0) == 0)
    return res.verdict()


def item_H11(ctx):
    res = Result()
    q, w0, D2w0 = _D2w0()
    closed = q * (1 + 2 * q) / (1 + 4 * q) ** sp.Rational(3, 2)
    res.check("D^2 w0 closed form", sp.simplify(D2w0 - closed) == 0)
    # exact series cross-check: n^2 W_n against q(1+2q)(1+4q)^(-3/2)
    nmax = 200
    W = ctx.w0(nmax)
    Bc = [1]
    for k in range(1, nmax + 1):
        Bc.append(exact_div(Bc[-1] * 2 * (-3 - 2 * (k - 1)), k))  # C(-3/2,k) 4^k
    ok = all(
        n * n * W[n] == (Bc[n - 1] if n >= 1 else 0) + (2 * Bc[n - 2] if n >= 2 else 0)
        for n in range(nmax + 1)
    )
    res.check("D^2 w0 series to q^200", ok)
    # [x] c(q,x,x) = -c_H from eq:shift-derivative and eq:zero-unshifted-c
    xe, xm, x, cH = sp.symbols("x_e x_m x c_H")
    cs = {(i, j): sp.Symbol(f"c_{i}{j}") for i in range(4) for j in range(4) if i + j <= 3}
    c = sum(v * xe**i * xm**j for (i, j), v in cs.items())
    eqs = sp.Poly(c.subs(xe, 0), xm).all_coeffs()
    eqs.append(sp.diff(c.subs(xm, 0), xe).subs(xe, 0) + cH)
    unknowns = [cs[(0, j)] for j in range(4)] + [cs[(1, 0)]]
    sol = sp.solve(eqs, unknowns, dict=True)
    if len(sol) != 1:
        res.check("solve constraints", False)
    else:
        lin = sp.expand(c.subs({xe: x, xm: x}).subs(sol[0])).coeff(x, 1)
        res.check("[x] c(q,x,x) = -c_H", zero(lin + cH))
    return res.verdict()


def item_H12(ctx):
    res = Result()
    d, s = sp.symbols("d s")

    def pair(a, b):
        return a * b * s

    L, H, A0, D, K = 1, 1 - d, 1, d, 1  # multiples of K
    B = -A0 - D
    d1 = pair(A0 + 2 * D, L)
    d2 = pair(B, H)
    h1 = (pair(L, L + K) + 2) / 2
    h2 = (pair(H, H + K) + 2) / 2
    I = pair(L, H)
    res.check("(1+w) exponent d s_K", zero(d1 + d2 + 4 - 2 * h1 - 2 * h2 + 4 * I - d * s))
    res.check(
        "(1+2w) exponent d(d+1)s_K/2", zero(h1 + h2 - 2 - 2 * I - d * (d + 1) * s / 2)
    )
    return res.verdict()


def item_H13(ctx):
    res = Result()
    cfg = ctx.cfg
    c, p = sp.symbols("c p")
    for t in range(7):
        coeff = sp.series(sp.exp(c * p**3 / 6), p, 0, 3 * t + 1).removeO().coeff(p, 3 * t)
        res.check(f"[p^3t] exp t={t}", zero(coeff - c**t / (6**t * sp.factorial(t))))
    x = sp.Symbol("x")
    for t in range(1, 6):
        cc = sp.symbols(f"c1:{t + 3}")
        gg = sp.symbols(f"g0:{t + 2}")
        cser = sum(cc[i] * x ** (i + 1) for i in range(len(cc)))
        G = sum(gg[i] * x**i for i in range(len(gg)))
        res.check(
            f"[x^t] c^t G t={t}",
            zero(sp.expand(cser**t * G).coeff(x, t) - cc[0] ** t * gg[0]),
        )
    # symbolic identity of the two integrands, general d, s_K, t
    q, w0, D2w0 = _D2w0()
    t, d, s = sp.symbols("t d s", positive=True)
    E = cfg.E_sign * (d * (d + 1) * s / 4 - sp.Rational(3, 2) * t)
    lhs = [(D2w0, t), (1 + w0, d * s), (1 + 2 * w0, d * (d + 1) * s / 2)]
    rhs = [(q, t), (1 + w0, d * s), (1 + 4 * q, E)]
    if cfg.keep_1p2q:
        rhs.append((1 + 2 * q, t))
    res.check("integrand identity", sp.simplify(log_sum(lhs) - log_sum(rhs)) == 0)
    t0s = sp.Symbol("t0")
    N = (t0s if cfg.N_plus_one else t0s - 1) + d * s
    res.check("index N - t = d s_K - 1", zero(N - t0s - (d * s - 1)))
    # exact values for chi in SERIES
    a_num = ctx.a_numerators()
    rhs_num = ctx.rhs_numerators()
    bad = [chi for chi in SERIES if a_num[chi] != rhs_num[chi]]
    res.check(f"exact a(chi) = closed right side (mismatch at {bad[:5]})", not bad)
    return res.verdict()


def item_H14(ctx):
    res = Result()
    cfg = ctx.cfg
    u = sp.Symbol("u", positive=True)  # v = 1 + u
    v = 1 + u
    t, d, s = sp.symbols("t d s", positive=True)
    ds = d * s
    E = cfg.E_sign * (d * (d + 1) * s / 4 - sp.Rational(3, 2) * t)
    q = (v**2 - 1) / 4
    w0 = (sp.sqrt(1 + 4 * q) - 1) / 2
    res.check("v = 1 + 2 w0", sp.simplify(1 + 2 * w0 - v) == 0)
    lhs = [(1 + w0, ds), (1 + 4 * q, E), (q, -ds), (sp.diff(q, u), 1)]
    if cfg.keep_1p2q:
        lhs.append((1 + 2 * q, t))
    rhs = [(2, ds - t - 1), (1 + v**2, t), (v, 2 * E + 1), (v - 1, -ds)]
    res.check("change of variables", sp.simplify(log_sum(lhs) - log_sum(rhs)) == 0)
    # coefficient = residue at v = 1 after q = (v^2-1)/4, for a generic F
    fs = sp.symbols("f0:6")
    F = sum(fs[i] * q**i for i in range(6))
    for m in range(5):
        expr = F * q ** (-(m + 1)) * sp.diff(q, u)
        r = sp.residue(sp.together(expr), u, 0)
        res.check(f"[q^{m}] F = Res_(v=1)", zero(r - fs[m]))
    # exact values for chi in SERIES
    rhs_num = ctx.rhs_numerators()
    R = ctx.residues()
    bad = []
    for chi in SERIES:
        p = ctx.params(chi)
        expo = as_int(p.ds - p.t - 1, "d s_K - t - 1")
        if Fraction(rhs_num[chi]) != Fraction(2) ** expo * R[chi]["res1"]:
            bad.append(chi)
    res.check(f"exact coefficient = 2^(ds-t-1) Res_1 (mismatch at {bad[:5]})", not bad)
    return res.verdict()


def item_H15(ctx):
    res = Result()
    chi, b, c = sp.symbols("chi b c")
    d = 3
    s = 8 * chi
    t = chi + sp.Rational(d * (d - 1), 2) * s - 1
    E = d * (d + 1) * s / sp.Integer(4) - sp.Rational(3, 2) * t
    res.check("d s_K = 24 chi", zero(d * s - 24 * chi))
    res.check("t = 25 chi - 1", zero(t - (25 * chi - 1)))
    res.check("E = (3 - 27 chi)/2", zero(E - (3 - 27 * chi) / sp.Integer(2)))
    lower = sp.Poly(sp.expand(((b - 1) ** 2 - 16).subs(b, 5 + c)), c)
    res.check("(b-1)^2 >= 16 for b >= 5", all(co >= 0 for co in lower.all_coeffs()))
    return res.verdict()


def item_H16(ctx):
    res = Result()
    R = ctx.residues()
    for chi in SIGN:
        p = ctx.params(chi)
        t, ds, e = differential_exponents(p)
        r = R[chi]
        if r["res0_diff"] + r["res1"] + r["resinf_direct"] != 0:
            res.check(f"residue theorem cross-check chi={chi}", False)
        if r["resinf"] != r["resinf_direct"]:
            res.check(f"Res_inf direct chi={chi}", False)
        if chi < 16:
            continue
        # finite poles: (1+v^2)^t is a polynomial with roots +-i; the only
        # denominators are v^(-(2E+1)) and (v-1)^(ds), and the remaining
        # factors are nonzero at 0 ((-1)^ds) and at 1 (2^t).
        poles_ok = t >= 0 and e < 0 and ds > 0
        degree = 2 * t + e - ds
        res.check(f"poles chi={chi}", poles_ok)
        res.check(f"degree chi={chi}", degree == 2 - chi and degree <= -14)
        res.check(f"Res_inf = 0 chi={chi}", r["resinf"] == 0)
    return res.verdict()


def item_H17(ctx):
    res = Result()
    R = ctx.residues()
    bad = [chi for chi in SIGN if R[chi]["res0_diff"] != R[chi]["res0"]]
    res.check(f"Res_(v=0) = Res_0 (mismatch at {bad[:5]})", not bad)
    # sympy cross-check at chi = 1
    v = sp.Symbol("v")
    t, ds, e = differential_exponents(ctx.params(1))
    f = (1 + v**2) ** t * v**e * (v - 1) ** (-ds)
    res.check("sympy residue chi=1", sp.residue(f, v, 0) == R[1]["res0"])
    return res.verdict()


def item_H18(ctx):
    res = Result()
    R = ctx.residues()
    res.check("Res_0 > 0 on SIGN", all(R[chi]["res0"] > 0 for chi in SIGN))
    # lower bound by the k = 0 term (all terms are nonnegative)
    res.check(
        "Res_0 >= C(51chi-6, 27chi-5) on SIGN",
        all(R[chi]["res0"] >= math.comb(51 * chi - 6, 27 * chi - 5) for chi in SIGN),
    )
    return res.verdict()


def item_H19(ctx):
    res = Result()
    R = ctx.residues()
    a = ctx.a_values()
    for chi in SERIES:
        if chi < 16:
            continue
        p = ctx.params(chi)
        t = as_int(p.t, "t")
        expo = as_int(p.ds - p.t - 1, "d s_K - t - 1")
        pre1 = Fraction(1, 6**t * math.factorial(t))
        pre2 = Fraction(2) ** expo
        r = R[chi]
        res.check(f"Res_1 = -Res_0 chi={chi}", r["res1"] == -r["res0"])
        res.check(f"Res_0 != 0 chi={chi}", r["res0"] != 0)
        res.check(f"prefactors chi={chi}", pre1 != 0 and pre2 != 0)
        res.check(f"a = pre1 pre2 Res_1 chi={chi}", a[chi] == pre1 * pre2 * r["res1"])
        res.check(f"a != 0 chi={chi}", a[chi] != 0)
    return res.verdict()


def item_H20(ctx):
    res = Result()
    a = ctx.a_values()
    T = sp.Symbol("T")
    for chi in SERIES:
        if chi < 16:
            continue
        val = a[chi]
        inv_ok = val != 0 and (Fraction(1) / val) * val == 1
        res.check(f"a invertible chi={chi}", inv_ok)
        # a T = 0 with a a nonzero rational forces T = a^(-1) (a T) = 0
        res.check(f"aT=0 => T=0 chi={chi}", sp.solve(sp.Rational(val) * T, T) == [0])
    return res.verdict()


ITEMS = {
    "P01": item_P01,
    "P02": item_P02,
    "P03": item_P03,
    "H01": item_H01,
    "H02": item_H02,
    "H03": item_H03,
    "H04": item_H04,
    "H05": item_H05,
    "H06": item_H06,
    "H07": item_H07,
    "H08": item_H08,
    "H09": item_H09,
    "H10": item_H10,
    "H11": item_H11,
    "H12": item_H12,
    "H13": item_H13,
    "H14": item_H14,
    "H15": item_H15,
    "H16": item_H16,
    "H17": item_H17,
    "H18": item_H18,
    "H19": item_H19,
    "H20": item_H20,
}


def run(cfg):
    lines = []

    def emit(line):
        lines.append(line)
        print(line, flush=True)

    ctx = Context(cfg)
    emit("family053 canonical summary v1")
    emit(f"source_commit {SOURCE_COMMIT}")
    for item_id in ITEM_IDS:
        t_start = time.time()
        verdict, diag = ITEMS[item_id](ctx)
        progress(f"{item_id} {verdict} ({time.time() - t_start:.1f}s)")
        emit(f"{item_id} {verdict}")
        if verdict != EXPECTED[item_id]:
            print(f"# {item_id}: expected {EXPECTED[item_id]}: {diag}")
            return 1
        if verdict == "corrected" or diag.startswith("reading note"):
            print(f"# {item_id}: {diag}")
    R = ctx.residues()
    a = ctx.a_values()
    res0_text = "".join(f"{R[chi]['res0']}\n" for chi in SIGN)
    a_text = "".join(f"{chi} {a[chi].numerator}/{a[chi].denominator}\n" for chi in SERIES)
    nonzero = [chi for chi in SIGN if R[chi]["resinf"] != 0]
    p16 = ctx.params(16)
    emit(f"value res0_sha256 {hashlib.sha256(res0_text.encode('utf-8')).hexdigest()}")
    emit(f"value a_sha256 {hashlib.sha256(a_text.encode('utf-8')).hexdigest()}")
    emit("value res_inf_nonzero_chi " + (",".join(map(str, nonzero)) if nonzero else "none"))
    emit(f"value a_negative_count {sum(1 for chi in SERIES if a[chi] < 0)}")
    emit(f"value a_positive_count {sum(1 for chi in SERIES if a[chi] > 0)}")
    emit(f"value two_power_exponent_chi16 {as_int(p16.ds - p16.t - 1, 'exponent')}")
    emit("end")
    text = "".join(line + "\n" for line in lines)
    print(f"summary_sha256 = {hashlib.sha256(text.encode('utf-8')).hexdigest()}")
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description="Independent exact checker, family 053 scalar chain")
    ap.add_argument("--negative-control", choices=CONTROLS, default=None)
    args = ap.parse_args(argv)
    t_start = time.time()
    try:
        status = run(Config(args.negative_control))
    except Exception as exc:  # report, never a traceback
        print(f"# error: {type(exc).__name__}: {exc}")
        status = 1
    progress(f"elapsed {time.time() - t_start:.1f}s")
    print("RESULT: holds" if status == 0 else "RESULT: fails")
    return status


if __name__ == "__main__":
    sys.exit(main())

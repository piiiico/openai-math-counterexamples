#!/usr/bin/env python3
"""Independent exact checker for row 374 ("Sharp One-Third Stability of
Brenier Maps", openai/math commit fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb).

Written from TASK.md and the five TeX sections in this directory only.
All verdicts use exact arithmetic: a small multivariate polynomial class
over fractions.Fraction (written here), an exact quadratic-field class
Q(sqrt k), Sturm sequences for univariate sign checks on intervals, and an
exact upper-envelope integrator for piecewise-affine functions used to
cross-check every closed form at rational sample points.  No sympy, no
floating point, no assert.
"""

import argparse
import hashlib
import sys
from fractions import Fraction as F
from itertools import combinations

SOURCE_COMMIT = "fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb"
PINNED_SUMMARY_SHA256 = "40ae32877c663c494fd9e18b7393ca881358648fe4f32e269f202523b0658090"

CONTROLS = ("b-equals-a", "lebesgue-slice", "C0-160", "slice-24", "h-exponent-half")

# Configuration (mutated only by a negative control).
CFG = {
    "bfac": F(1, 2),      # b = bfac * a          (sharpness.tex:64)
    "den": F(1, 2),       # density of x1, x2      (sharpness.tex:123-124)
    "C0": 162,            # moments.tex:15
    "slice_c": 28,        # gradient.tex:21
    "theta": F(2, 3),     # gradient.tex:120
}
CSTAR_PRINTED_SLICE = 28  # the 28 printed inside C_* (gradient.tex:104)
C0_PRINTED = 162          # the 162 printed in finite_stability.tex:20, moments.tex:15


class ItemFail(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise ItemFail(msg)


# ---------------------------------------------------------------------------
# Multivariate polynomials over Q: dict monomial -> Fraction, where a
# monomial is a sorted tuple of (variable name, exponent >= 1).
# ---------------------------------------------------------------------------

def _mono_mul(m1, m2):
    d = dict(m1)
    for n, e in m2:
        d[n] = d.get(n, 0) + e
    return tuple(sorted(d.items()))


class P:
    __slots__ = ("t",)

    def __init__(self, terms=None):
        self.t = {}
        if terms:
            for k, v in terms.items():
                v = F(v)
                if v != 0:
                    self.t[k] = v

    @staticmethod
    def var(name):
        return P({((name, 1),): 1})

    @staticmethod
    def const(c):
        return P({(): F(c)})

    def copy(self):
        return P(dict(self.t))

    def __add__(self, o):
        o = lift(o)
        r = dict(self.t)
        for k, v in o.t.items():
            r[k] = r.get(k, 0) + v
        return P(r)

    __radd__ = __add__

    def __neg__(self):
        return P({k: -v for k, v in self.t.items()})

    def __sub__(self, o):
        return self + (-lift(o))

    def __rsub__(self, o):
        return lift(o) - self

    def __mul__(self, o):
        o = lift(o)
        r = {}
        for k1, v1 in self.t.items():
            for k2, v2 in o.t.items():
                k = _mono_mul(k1, k2)
                r[k] = r.get(k, 0) + v1 * v2
        return P(r)

    __rmul__ = __mul__

    def __truediv__(self, c):
        if isinstance(c, P):
            raise ItemFail("polynomial division by polynomial not supported")
        c = F(c)
        return P({k: v / c for k, v in self.t.items()})

    def __pow__(self, n):
        if not isinstance(n, int) or n < 0:
            raise ItemFail("bad power")
        r = P.const(1)
        b = self
        while n:
            if n & 1:
                r = r * b
            b = b * b
            n >>= 1
        return r

    def __eq__(self, o):
        return (self - lift(o)).is_zero()

    __hash__ = None

    def is_zero(self):
        return not self.t

    def vars(self):
        s = set()
        for m in self.t:
            for n, _ in m:
                s.add(n)
        return s

    def degree(self, name):
        return max((dict(m).get(name, 0) for m in self.t), default=0)

    def subs(self, name, val):
        val = lift(val)
        pw = {0: P.const(1)}
        out = P()
        for m, cf in self.t.items():
            d = dict(m)
            e = d.pop(name, 0)
            if e not in pw:
                pw[e] = val ** e
            out = out + P({tuple(sorted(d.items())): cf}) * pw[e]
        return out

    def antiderivative(self, name):
        r = {}
        for m, cf in self.t.items():
            d = dict(m)
            e = d.get(name, 0)
            d[name] = e + 1
            k = tuple(sorted(d.items()))
            r[k] = r.get(k, 0) + cf / (e + 1)
        return P(r)

    def integrate(self, name, lo, hi):
        anti = self.antiderivative(name)
        return anti.subs(name, hi) - anti.subs(name, lo)

    def diff(self, name):
        r = {}
        for m, cf in self.t.items():
            d = dict(m)
            e = d.get(name, 0)
            if e == 0:
                continue
            if e == 1:
                del d[name]
            else:
                d[name] = e - 1
            k = tuple(sorted(d.items()))
            r[k] = r.get(k, 0) + cf * e
        return P(r)

    def evaluate(self, env):
        tot = F(0)
        for m, cf in self.t.items():
            term = cf
            for n, e in m:
                if n not in env:
                    raise ItemFail("unbound variable " + n)
                term *= F(env[n]) ** e
            tot += term
        return tot

    def div_var(self, name, k=1):
        """Exact division by name**k (every term must contain it)."""
        r = {}
        for m, cf in self.t.items():
            d = dict(m)
            e = d.get(name, 0)
            if e < k:
                raise ItemFail("not divisible by %s^%d" % (name, k))
            if e == k:
                del d[name]
            else:
                d[name] = e - k
            r[tuple(sorted(d.items()))] = cf
        return P(r)

    def coeffs(self, name):
        """Ascending coefficient list of a univariate polynomial in name."""
        other = self.vars() - {name}
        if other:
            raise ItemFail("not univariate in %s: %s" % (name, sorted(other)))
        n = self.degree(name)
        out = [F(0)] * (n + 1)
        for m, cf in self.t.items():
            out[dict(m).get(name, 0)] += cf
        return out

    def coeff_of(self, mono):
        return self.t.get(tuple(sorted(mono.items())), F(0))


def lift(x):
    return x if isinstance(x, P) else P.const(x)


def dot(u, v):
    tot = P()
    for x, y in zip(u, v):
        tot = tot + lift(x) * lift(y)
    return tot


def vsub(u, v):
    return tuple(lift(x) - lift(y) for x, y in zip(u, v))


def vadd(u, v):
    return tuple(lift(x) + lift(y) for x, y in zip(u, v))


def vscale(c, u):
    return tuple(lift(c) * lift(x) for x in u)


def vec(prefix, n):
    return tuple(P.var("%s%d" % (prefix, i)) for i in range(n))


def coef_list(p, name, n):
    c = p.coeffs(name)
    while len(c) > 1 and c[-1] == 0:
        c.pop()
    need(len(c) <= n, "degree too high for value slot")
    return c + [F(0)] * (n - len(c))


# ---------------------------------------------------------------------------
# Univariate sign checks on intervals by Sturm sequences.
# ---------------------------------------------------------------------------

def _trim(c):
    c = list(c)
    while c and c[-1] == 0:
        c.pop()
    return c


def _ueval(c, x):
    r = F(0)
    for cf in reversed(c):
        r = r * x + cf
    return r


def _uderiv(c):
    return [c[i] * i for i in range(1, len(c))]


def _urem(n, d):
    n = _trim(n)
    d = _trim(d)
    while len(n) >= len(d) and n:
        f = n[-1] / d[-1]
        sh = len(n) - len(d)
        for i, dc in enumerate(d):
            n[i + sh] -= f * dc
        n = _trim(n)
    return n


def _divlin(c, r):
    """Exact division of c by (x - r); c(r) must be 0."""
    c = _trim(c)
    n = len(c) - 1
    q = [F(0)] * n
    acc = F(0)
    for i in range(n, 0, -1):
        acc = acc * r + c[i]
        q[i - 1] = acc
    if acc * r + c[0] != 0:
        raise ItemFail("synthetic division remainder")
    return q


def _sturm_changes(seq, x):
    signs = [s for s in (_ueval(p, x) for p in seq) if s != 0]
    return sum(1 for u, v in zip(signs, signs[1:]) if (u > 0) != (v > 0))


def positive_open(c, lo, hi):
    """True iff the univariate polynomial c is > 0 on the open interval (lo, hi)."""
    c = _trim(c)
    if not c:
        return False
    lo, hi = F(lo), F(hi)
    sign = 1
    while len(c) > 1 and _ueval(c, lo) == 0:
        c = _divlin(c, lo)
    while len(c) > 1 and _ueval(c, hi) == 0:
        c = _divlin(c, hi)
        sign = -sign
    if len(c) == 1:
        return sign * c[0] > 0
    seq = [c, _uderiv(c)]
    while True:
        r = _urem(seq[-2], seq[-1])
        if not r:
            break
        seq.append([-x for x in r])
    if _sturm_changes(seq, lo) - _sturm_changes(seq, hi) != 0:
        return False
    return sign * _ueval(c, (lo + hi) / 2) > 0


def pos_on(p, name, lo, hi):
    return positive_open(p.coeffs(name), lo, hi)


def nonneg_on(p, name, lo, hi):
    return p.is_zero() or pos_on(p, name, lo, hi)


# ---------------------------------------------------------------------------
# Exact quadratic field Q(sqrt k), k squarefree > 1.
# ---------------------------------------------------------------------------

def sqrt_decompose(n):
    """n = m^2 * k with k squarefree; returns (m, k)."""
    n = int(n)
    need(n > 0, "sqrt_decompose of nonpositive")
    m, k, p = 1, 1, 2
    while p * p <= n:
        while n % (p * p) == 0:
            n //= p * p
            m *= p
        if n % p == 0:
            n //= p
            k *= p
        p += 1
    return m, k * n


class QS:
    def __init__(self, p, q, k):
        self.p, self.q, self.k = F(p), F(q), k

    def _co(self, o):
        if isinstance(o, QS):
            need(o.k == self.k or o.q == 0 or self.q == 0, "mixed fields")
            return o
        return QS(o, 0, self.k)

    def __add__(self, o):
        o = self._co(o)
        return QS(self.p + o.p, self.q + o.q, self.k)

    __radd__ = __add__

    def __sub__(self, o):
        o = self._co(o)
        return QS(self.p - o.p, self.q - o.q, self.k)

    def __rsub__(self, o):
        return self._co(o) - self

    def __mul__(self, o):
        o = self._co(o)
        return QS(self.p * o.p + self.k * self.q * o.q,
                  self.p * o.q + self.q * o.p, self.k)

    __rmul__ = __mul__

    def sign(self):
        p, q, k = self.p, self.q, self.k
        if q == 0:
            return (p > 0) - (p < 0)
        if p == 0:
            return (q > 0) - (q < 0)
        if p > 0 and q > 0:
            return 1
        if p < 0 and q < 0:
            return -1
        # opposite signs: compare p^2 with k q^2
        if p > 0:
            return 1 if p * p > k * q * q else (-1 if p * p < k * q * q else 0)
        return -1 if p * p > k * q * q else (1 if p * p < k * q * q else 0)

    def is_zero(self):
        return self.p == 0 and self.q == 0


# ---------------------------------------------------------------------------
# Exact upper envelope of affine functions on an interval (cross-checks).
# ---------------------------------------------------------------------------

def envelope(lines, lo, hi):
    lo, hi = F(lo), F(hi)
    pts = {lo, hi}
    for (m1, c1), (m2, c2) in combinations(lines, 2):
        if m1 != m2:
            x = F(c2 - c1) / F(m1 - m2)
            if lo < x < hi:
                pts.add(x)
    pts = sorted(pts)
    out = []
    for l, r in zip(pts, pts[1:]):
        mid = (l + r) / 2
        vals = [m * mid + c for m, c in lines]
        best = max(vals)
        out.append((l, r, vals.index(best)))
    return out


def env_value(lines, x):
    return max(F(m) * x + F(c) for m, c in lines)


def slice_sample(a, t):
    """Independent exact slice integrals at rational (a, t):
    map |T_mu - T_nu|^2, potential difference f^2, symmetric difference."""
    den, b = CFG["den"], CFG["bfac"] * a
    lu = [(-1, 0), (1, 0), (0, a)]
    lv = [(-1, 0), (1, 0), (0, a + b * t)]
    gu = [(-1, 0), (1, 0), (0, 0)]
    gv = [(-1, 0), (1, 0), (0, b)]
    pts = set()
    for l, r, _ in envelope(lu, -1, 1) + envelope(lv, -1, 1):
        pts.add(l)
        pts.add(r)
    pts = sorted(pts)
    mp = fsq = sym = F(0)
    for l, r in zip(pts, pts[1:]):
        m = (l + r) / 2
        vu = [mm * m + cc for mm, cc in lu]
        vv = [mm * m + cc for mm, cc in lv]
        iu, iv = vu.index(max(vu)), vv.index(max(vv))
        d = (gu[iu][0] - gv[iv][0], gu[iu][1] - gv[iv][1])
        mp += den * (r - l) * (d[0] ** 2 + d[1] ** 2)
        fl = env_value(lv, l) - env_value(lu, l)
        fm = env_value(lv, m) - env_value(lu, m)
        fr = env_value(lv, r) - env_value(lu, r)
        fsq += den * (r - l) / 6 * (fl * fl + 4 * fm * fm + fr * fr)
        if (iu == 2) != (iv == 2):
            sym += den * (r - l)
    return mp, fsq, sym


def simpson_t(fun, a):
    """den * integral over t in [-1,1] of fun(a, t), Simpson on each half
    (exact for the slice functions, which are cubic in t on each half)."""
    den = CFG["den"]
    tot = [F(0), F(0), F(0)]
    for lo, hi in ((F(-1), F(0)), (F(0), F(1))):
        vals = [fun(a, lo), fun(a, (lo + hi) / 2), fun(a, hi)]
        for j in range(3):
            tot[j] += den * (hi - lo) / 6 * (vals[0][j] + 4 * vals[1][j] + vals[2][j])
    return tot


SAMPLE_A = (F(1, 7), F(1, 3), F(9, 20))
SAMPLE_T = (F(-1), F(-2, 3), F(-1, 5), F(0), F(1, 4), F(3, 5), F(1))


# ---------------------------------------------------------------------------
# Items.
# ---------------------------------------------------------------------------

a = P.var("a")
t = P.var("t")
x1 = P.var("x1")
HALF = F(1, 2)
ST = {}      # shared exact results between items
VAL = {}     # value lines


def b_():
    return CFG["bfac"] * a


def item_S01():
    b = b_()
    x2 = P.var("x2")
    expr = a + b * x2
    need(expr.degree("x2") <= 1, "not affine in x2")
    lo, hi = expr.subs("x2", -1), expr.subs("x2", 1)
    need(nonneg_on(lo - a / 2, "a", 0, HALF), "a/2 <= a - b fails")
    need(nonneg_on(F(3, 2) * a - hi, "a", 0, HALF), "a + b <= 3a/2 fails")
    need(pos_on(1 - F(3, 2) * a, "a", 0, HALF) and (1 - F(3, 2) * a).subs("a", HALF).evaluate({}) > 0,
         "3a/2 < 1 fails")
    need(pos_on(lo, "a", 0, HALF), "a + b x2 > 0 fails")


def item_S02():
    b, den = b_(), CFG["den"]
    c = a + b * t
    central = den * (2 * c)
    outer = den * (1 - c)
    need(central == a + b * t, "slice central probability != a+bt")
    need(outer == (1 - a - b * t) / 2, "slice outer probability != (1-a-bt)/2")
    m_c_nu = (den * central).integrate("t", -1, 1)
    m_o_nu = (den * outer).integrate("t", -1, 1)
    m_c_mu = (den * (den * 2 * a)).integrate("t", -1, 1)
    m_o_mu = (den * (den * (1 - a))).integrate("t", -1, 1)
    need(m_c_nu == a and m_c_mu == a, "central mass != a")
    need(m_o_nu == (1 - a) / 2 and m_o_mu == (1 - a) / 2, "outer mass != (1-a)/2")
    need(m_c_nu + 2 * m_o_nu == 1 and m_c_mu + 2 * m_o_mu == 1, "masses do not sum to 1")
    need(pos_on(b, "a", 0, HALF), "b e2 coincides with 0")
    need(pos_on(m_c_nu, "a", 0, HALF) and pos_on(m_o_nu, "a", 0, HALF), "nonpositive mass")
    # independent: exact envelope cells at rational (a, t)
    for av in SAMPLE_A:
        for tv in SAMPLE_T:
            bv = CFG["bfac"] * av
            cells = envelope([(-1, 0), (1, 0), (0, av + bv * tv)], -1, 1)
            mass = [F(0)] * 3
            for l, r, i in cells:
                mass[i] += den * (r - l)
            env = {"a": av, "t": tv}
            need(mass[2] == central.evaluate(env) and mass[0] == outer.evaluate(env)
                 and mass[1] == outer.evaluate(env), "envelope slice masses disagree")
    ST["mu"] = [(m_o_mu, (P.const(-1), P())), (m_o_mu, (P.const(1), P())), (m_c_mu, (P(), P()))]
    ST["nu"] = [(m_o_nu, (P.const(-1), P())), (m_o_nu, (P.const(1), P())), (m_c_nu, (P(), b))]


def item_S03():
    b = b_()
    mu, nu = ST["mu"], ST["nu"]
    match = P()
    for (m1, y), (m2, z) in zip(mu, nu):
        need(m1 == m2, "matched masses differ")
        d = vsub(y, z)
        match = match + m1 * dot(d, d)
    need(all(y[1].is_zero() for _, y in mu), "mu support not on x2 = 0")
    lower = P()
    for m, z in nu:
        lower = lower + m * z[1] * z[1]
    need(match == a * b * b and lower == a * b * b, "W2^2 != a b^2")
    ST["w2_sq"] = match
    VAL["w2_sq"] = coef_list(match, "a", 4)


def item_S04():
    b = b_()
    need(pos_on(b, "a", 0, HALF), "b not positive")
    mu, nu = ST["mu"], ST["nu"]
    # |y - z| on the matched pairs: 0, 0, |b e2| = b (b > 0)
    match = P()
    for (m1, y), (m2, z) in zip(mu, nu):
        d = vsub(y, z)
        if d[0].is_zero() and d[1].is_zero():
            continue
        need(d[0].is_zero(), "unexpected displacement")
        match = match + m1 * (z[1] - y[1])
    lower = P()
    for m, z in nu:
        lower = lower + m * z[1]
    need(match == a * b and lower == a * b, "W1 != ab")
    need(a * b == a * a / 2, "ab != a^2/2")
    VAL["w1"] = coef_list(match, "a", 3)


def item_S05():
    b, den = b_(), CFG["den"]
    pos = den * 2 * ((a + b * t) - a)      # t >= 0: B slice contains A slice
    neg = den * 2 * (a - (a + b * t))      # t < 0: A slice contains B slice
    need(pos == b * t and neg == -(b * t), "conditional symmetric difference != b|t|")
    rho = (den * neg).integrate("t", -1, 0) + (den * pos).integrate("t", 0, 1)
    ratio = rho.subs("a", 1).evaluate({}) / b.subs("a", 1).evaluate({})
    need(rho == ratio * b and ratio == HALF, "rho(A delta B) != b/2")
    for av in SAMPLE_A:
        for tv in SAMPLE_T:
            env = {"a": av, "t": tv}
            want = (pos if tv >= 0 else neg).evaluate(env)
            need(slice_sample(av, tv)[2] == want, "envelope symmetric difference disagrees")
        tot = simpson_t(slice_sample, av)[2]
        need(tot == rho.evaluate({"a": av}), "envelope rho(A delta B) disagrees")
    VAL["symdiff_over_b"] = [ratio]


def _T(inA, inB, sg):
    b = b_()
    tm = (P(), P()) if inA else (P.const(sg), P())
    tn = (P(), b) if inB else (P.const(sg), P())
    return tm, tn


def _pointwise(inA, inB, sg):
    tm, tn = _T(inA, inB, sg)
    d = vsub(tm, tn)
    return dot(d, d)


def item_S06():
    b = b_()
    for inA in (0, 1):
        for inB in (0, 1):
            for sg in (-1, 1):
                lhs = _pointwise(inA, inB, sg)
                rhs = (1 if inA != inB else 0) + b * b * inB
                need(lhs == rhs, "pointwise identity fails at %s" % ((inA, inB, sg),))


def item_S07():
    b, den = b_(), CFG["den"]
    c = a + b * t
    # region lists on the x1 slice: (lo, hi, inA, inB, sign)
    pos_regions = [(-1, -c, 0, 0, -1), (-c, -a, 0, 1, -1), (-a, a, 1, 1, 1),
                   (a, c, 0, 1, 1), (c, 1, 0, 0, 1)]
    neg_regions = [(-1, -a, 0, 0, -1), (-a, -c, 1, 0, -1), (-c, c, 1, 1, 1),
                   (c, a, 1, 0, 1), (a, 1, 0, 0, 1)]

    def slice_int(regs):
        tot = P()
        for lo, hi, inA, inB, sg in regs:
            tot = tot + (den * _pointwise(inA, inB, sg)).integrate("x1", lo, hi)
        return tot

    sp, sn = slice_int(pos_regions), slice_int(neg_regions)
    total = (den * sn).integrate("t", -1, 0) + (den * sp).integrate("t", 0, 1)
    need(total == b / 2 + a * b * b, "map distance^2 != b/2 + a b^2")
    for av in SAMPLE_A:
        for tv in SAMPLE_T:
            env = {"a": av, "t": tv}
            need(slice_sample(av, tv)[0] == (sp if tv >= 0 else sn).evaluate(env),
                 "envelope map slice disagrees")
        need(simpson_t(slice_sample, av)[0] == total.evaluate({"a": av}),
             "envelope map total disagrees")
    ST["map_sq"] = total
    VAL["map_sq"] = coef_list(total, "a", 4)


def _factor_check(poly, e2, ea, e3):
    return poly == F(2) ** e2 * a ** ea * (1 + a * a) ** e3


def item_S08():
    m, w = ST["map_sq"], ST["w2_sq"]
    # W2 = a^(3/2)/2  <=>  W2^2 = 2^-2 a^3 ; map = sqrt(a) sqrt(1+a^2)/2 <=> map^2 = 2^-2 a (1+a^2)
    need(_factor_check(w, -2, 3, 0), "W2^2 != (a^(3/2)/2)^2")
    need(_factor_check(m, -2, 1, 1), "map^2 != (sqrt(a) sqrt(1+a^2)/2)^2")
    ST["exp_map"] = {"2": (F(-1), F(0)), "a": (F(1, 2), F(0)), "1+a^2": (F(1, 2), F(0))}
    ST["exp_w2"] = {"2": (F(-1), F(0)), "a": (F(3, 2), F(0)), "1+a^2": (F(0), F(0))}


def item_S09():
    em, ew = ST["exp_map"], ST["exp_w2"]
    # ratio = map / W2^alpha ; exponents are linear forms c0 + c1*alpha
    ratio = {k: (em[k][0], em[k][1] - ew[k][0]) for k in em}
    want = {"2": (F(-1), F(1)), "a": (F(1, 2), F(-3, 2)), "1+a^2": (F(1, 2), F(0))}
    need(ratio == want, "ratio exponents differ: %s" % (ratio,))
    ST["ratio_exp"] = ratio


def item_S10():
    c0, c1 = ST["ratio_exp"]["a"]
    need(c1 < 0 and -c0 / c1 == F(1, 3), "a-exponent not negative exactly for alpha > 1/3")
    # prefactor 2^(alpha-1) sqrt(1+a^2) >= 2^(alpha-1) > 0, since 1 + a^2 - 1 = a^2 >= 0
    need(nonneg_on((1 + a * a) - 1, "a", 0, HALF), "1 + a^2 < 1")
    ST["root"] = -c0 / c1


def item_S11():
    m, w = ST["map_sq"], ST["w2_sq"]
    wc = w.coeffs("a")
    need(all(x == 0 for x in wc[:3]) and len(wc) == 4, "W2^2 not a monomial in a^3")
    r6 = (m ** 3).div_var("a", 3) / wc[3]
    need(r6 == (1 + a * a) ** 3 / 16, "(map/W2^(1/3))^6 != (1+a^2)^3/16")
    c0, c1 = ST["ratio_exp"]["a"]
    need(c0 + c1 * F(1, 3) == 0, "a-exponent at alpha=1/3 not zero")
    need(pos_on(r6.diff("a"), "a", 0, HALF), "not increasing on (0,1/2)")
    need(r6.subs("a", 0).evaluate({}) == F(1, 16), "limit at 0 != 1/16")
    need(r6.subs("a", HALF).evaluate({}) == F(125, 1024), "value at 1/2 != 125/1024")
    # alpha < 1/3: exponent c0 + c1 alpha > 0 (c1 < 0, root 1/3) and prefactor <= 2^(alpha-1) sqrt(5/4)
    need(c1 < 0, "exponent slope")
    need(nonneg_on(F(5, 4) - (1 + a * a), "a", 0, HALF), "1 + a^2 > 5/4")
    ST["r6"] = r6
    VAL["ratio6_at_third"] = coef_list(r6, "a", 7)


def cube_geometry(d):
    vol = F(2) ** d
    proj = [F(2) ** (d - 1) for _ in range(d)]   # |proj_{e_j perp} [-1,1]^d|
    return vol, sum(proj), proj


def item_S12():
    m, k = sqrt_decompose(CFG["C0"])
    need(k == 2, "sqrt(C0) not in Q(sqrt 2)")
    sq = QS(0, m, 2)
    one_plus = 1 + sq
    # C_*^2 = 12 d R^2 (1+sqrt C0)^2 + slice L^2 P_K/|K|, R^2 = L^2 = d, P_K/|K| = d/2
    for d in range(2, 6):
        vol, pk, _ = cube_geometry(d)
        need(pk / vol == F(d, 2), "P_K/|K| != d/2")
    cst = 12 * one_plus * one_plus + QS(F(CFG["slice_c"]) * F(1, 2), 0, 2)
    p, q = cst.p, cst.q
    need(cst.sign() > 0, "C_*^2 not positive")
    # map^6 <= C_*^6 W2^2  <=>  r6 <= (C_*^2)^3 ; worst case d = 2, a = 1/2 (r6 increasing)
    c2 = cst * QS(4, 0, 2)
    need((c2 * c2 * c2 - F(125, 1024)).sign() > 0, "map^6 > C_*^6 W2^2")
    need(ST["r6"].subs("a", HALF).evaluate({}) == F(125, 1024), "r6 max")
    VAL["cstar_sq_cube"] = [p, q]


def item_P01():
    for law in ("mu", "nu"):
        atoms = ST[law]
        intercepts = [P(), P(), a]
        mean = P()
        for (mass, _), c in zip(atoms, intercepts):
            mean = mean + mass * c
        need(mean == a * a, "weighted intercept mean != a^2")


def item_P02():
    b, den = b_(), CFG["den"]
    s = P.var("s")
    c = a + s * b * t
    cm = (den * (den * 2 * c)).integrate("t", -1, 1)
    om = (den * (den * (1 - c))).integrate("t", -1, 1)
    need(cm == a and om == (1 - a) / 2, "intermediate masses depend on s")
    # bilinear in (s, t): extremes at corners s in {0,1}, t in {-1,1}
    for sv in (0, 1):
        for tv in (-1, 1):
            corner = c.subs("s", sv).subs("t", tv)
            need(pos_on(corner, "a", 0, HALF), "central half-width not positive")
            need(pos_on(1 - corner, "a", 0, HALF), "central half-width not < 1")


def item_P03():
    b, den = b_(), CFG["den"]
    c = a + b * t
    # (lo, hi, u piece, u~ piece) on the x1 slice
    pos_regions = [(-1, -c, -x1, -x1), (-c, -a, -x1, c), (-a, a, a, c),
                   (a, c, x1, c), (c, 1, x1, x1)]
    neg_regions = [(-1, -a, -x1, -x1), (-a, -c, a, -x1), (-c, c, a, c),
                   (c, a, a, x1), (a, 1, x1, x1)]

    def slice_int(regs):
        tot = P()
        for lo, hi, pu, pv in regs:
            f = lift(pv) - lift(pu)
            tot = tot + (den * f * f).integrate("x1", lo, hi)
        return tot

    sp, sn = slice_int(pos_regions), slice_int(neg_regions)
    qp, qn = b * t, -(b * t)
    need(sp == a * qp * qp + qp ** 3 / 3, "t >= 0 slice formula fails")
    need(sn == a * qn * qn - 2 * qn ** 3 / 3, "t < 0 slice formula fails")
    need(sn == (a - qn) * qn * qn + qn ** 3 / 3, "overlap + removed decomposition fails")
    for av in SAMPLE_A:
        for tv in SAMPLE_T:
            env = {"a": av, "t": tv}
            need(slice_sample(av, tv)[1] == (sp if tv >= 0 else sn).evaluate(env),
                 "envelope f^2 slice disagrees")
    ST["pot_slices"] = (sp, sn)


def item_P04():
    b, den = b_(), CFG["den"]
    sp, sn = ST["pot_slices"]
    tot = (den * sn).integrate("t", -1, 0) + (den * sp).integrate("t", 0, 1)
    need(tot == a * b * b / 3 - b ** 3 / 24, "average != a b^2/3 - b^3/24")
    need(tot == F(5, 64) * a ** 3, "average != 5a^3/64")
    w = ST["w2_sq"]
    need(tot == F(5, 16) * w, "average != (5/16) W2^2")
    for av in SAMPLE_A:
        need(simpson_t(slice_sample, av)[1] == tot.evaluate({"a": av}),
             "envelope potential total disagrees")
    ST["pot_sq"] = tot
    VAL["pot_sq"] = coef_list(tot, "a", 4)
    VAL["pot_over_w2sq"] = [F(5, 16)]


def item_P05():
    m, k = sqrt_decompose(CFG["C0"])
    one_plus = 1 + QS(0, m, k)
    bound = one_plus * one_plus * QS(2, 0, k)   # d = 2 is the worst case
    need((bound - F(5, 16)).sign() > 0, "5/16 > (1+sqrt C0)^2 d")


def item_P06():
    va, vb = vec("pa", 3), vec("pb", 3)
    lhs = vadd(vscale(1 - t, va), vscale(t, vb))
    need(dot(lhs, lhs) == (1 - t) ** 2 * dot(va, va) + t * t * dot(vb, vb)
         + 2 * t * (1 - t) * dot(va, vb), "interpolation identity fails")


def item_P07():
    yi0, yj0, yi1, yj1 = vec("yi0_", 3), vec("yj0_", 3), vec("yi1_", 3), vec("yj1_", 3)

    def sq(u):
        return dot(u, u)

    before = sq(vsub(yi0, yi1)) + sq(vsub(yj0, yj1))
    after = sq(vsub(yi0, yj1)) + sq(vsub(yj0, yi1))
    need(after - before == 2 * dot(vsub(yi0, yj0), vsub(yi1, yj1)), "swap identity fails")


def _graph(N, dim):
    g, bv = {}, {}
    for i, j in combinations(range(N), 2):
        g[(i, j)] = g[(j, i)] = P.var("g%d%d" % (i, j))
        bv[(i, j)] = bv[(j, i)] = vec("b%d%d_" % (i, j), dim)
    return g, bv


def item_P08():
    N, dim = 4, 2
    g, bv = _graph(N, dim)
    r = vec("r", N)
    q = vec("q", N)
    v = [vec("v%d_" % i, dim) for i in range(N)]

    def DM(i, rr, vv):
        tot = P()
        for j in range(N):
            if j != i:
                tot = tot + g[(i, j)] * (rr[i] - rr[j])
                if vv is not None:
                    tot = tot + dot(bv[(i, j)], vsub(vv[i], vv[j]))
        return tot

    def DB(i, qq):
        tot = tuple(P() for _ in range(dim))
        for j in range(N):
            if j != i:
                tot = vadd(tot, vscale(qq[i] - qq[j], bv[(i, j)]))
        return tot

    lhs = sum((q[i] * DM(i, r, v) for i in range(N)), P())
    mass_part = sum((g[(i, j)] * (q[i] - q[j]) * (r[i] - r[j]) for i, j in combinations(range(N), 2)), P())
    site_part = sum(((q[i] - q[j]) * dot(bv[(i, j)], vsub(v[i], v[j])) for i, j in combinations(range(N), 2)), P())
    need(lhs == mass_part + site_part, "sum q_i DM_i[r,v] decomposition fails")
    vdb = sum((dot(v[i], DB(i, q)) for i in range(N)), P())
    need(site_part == vdb, "site part != sum v_i . DB_i[q,0]")
    rdm = sum((r[i] * DM(i, q, None) for i in range(N)), P())
    need(rdm + vdb == lhs, "duality identity fails")


def item_P09():
    N = 4
    g, _ = _graph(N, 1)
    q = vec("q", N)
    Gq = [sum((g[(i, j)] * (q[i] - q[j]) for j in range(N) if j != i), P()) for i in range(N)]
    need(dot(q, Gq) == sum((g[(i, j)] * (q[i] - q[j]) ** 2 for i, j in combinations(range(N), 2)), P()),
         "q.Gq identity fails")


def item_P10():
    m, k = sqrt_decompose(CFG["C0"])
    need((m, k) == (9, 2) and m * m * k == 162, "sqrt(C0) != 9 sqrt 2")
    s, kk, R, w, S = (P.var(n) for n in ("s", "k", "R", "w", "S"))
    # E = s^2 <= k s with s >= 0: s^2 - k s = s (s - k); s > 0 forces s <= k, s = 0 trivial
    need(s * s - kk * s == s * (s - kk), "factorization fails")
    need(R * w + S * R * w == (1 + S) * R * w, "R w + sqrt(C0) R w identity fails")


def item_M01():
    R = P.var("R")
    X, Z = vec("X", 3), vec("Z", 3)

    def Phi(u):
        return R * R - dot(u, u)

    mid = vscale(HALF, vadd(X, Z))
    d = vsub(X, Z)
    need(Phi(mid) == (Phi(X) + Phi(Z)) / 2 + dot(d, d) / 4, "midpoint identity fails")


def item_M02():
    al, be, ga, Am, Ap, D = (P.var(n) for n in ("al", "be", "ga", "Am", "Ap", "D"))
    de = al - be
    # rhs(int Phi) - lhs-without-D  ==  bracket
    lhs_rest = HALF * (al * Am + be * Ap) - ga * (Am + Ap) / 2
    bracket = ((al + be) / 2 - ga) * (Am + Ap) / 2 + de / 4 * (Am - Ap)
    need(lhs_rest == bracket, "subtraction identity fails")
    need(ga * ((Am + Ap) / 2 + D / 4) - ga * (Am + Ap) / 2 == ga * D / 4, "A/4 extraction fails")


def item_M03():
    x, y = P.var("x"), P.var("y")   # x = sqrt(alpha), y = sqrt(beta)
    al, be, ga = x * x, y * y, x * y
    de = al - be
    lhs = (al + be) / 2 - ga
    need(lhs * 2 * (x + y) ** 2 == de * de, "(a+b)/2 - g != d^2/(2(sa+sb)^2)")
    # delta^2/(8 gamma) - delta^2/(2 (x+y)^2) = delta^2 ((x+y)^2 - 4xy) / (8 xy (x+y)^2)
    need((x + y) ** 2 - 4 * x * y == (x - y) ** 2, "AM-GM certificate fails")
    need(de * de * 2 * (x + y) ** 2 - de * de * 8 * ga == 2 * de * de * (x - y) ** 2,
         "cross-multiplied comparison fails")


def item_M04():
    X, Z = vec("X", 3), vec("Z", 3)
    R = P.var("R")
    PhiX, PhiZ = R * R - dot(X, X), R * R - dot(Z, Z)
    need(PhiX - PhiZ == dot(vsub(Z, X), vadd(Z, X)), "Phi difference identity fails")
    # |Z + X| <= |Z| + |X| <= R + R
    ST["m04_const"] = F(1) + F(1)
    need(ST["m04_const"] == 2, "constant 2R")


def item_M05():
    u, w = vec("u", 4), vec("w", 4)
    lag = sum((((u[i] * w[j] - u[j] * w[i]) ** 2) for i, j in combinations(range(4), 2)), P())
    need(dot(u, u) * dot(w, w) - dot(u, w) ** 2 == lag, "Lagrange identity fails")
    c_rb = F(1, 8) * 1          # delta^2/(8 gamma) * (A^- + A^+)/2 <= delta^2/(8 gamma) * R^2
    c_sq = F(1, 4) * ST["m04_const"]   # |delta|/4 * 2R sqrt(D)
    need(c_rb == F(1, 8) and c_sq == HALF, "coefficients R^2/8, R/2 fail")
    ST["m05"] = (c_rb, c_sq)


def item_M06():
    x, y, R = P.var("x"), P.var("y"), P.var("R")   # x = sqrt A, y = sqrt B
    c_rb, c_sq = ST["m05"]
    gap = x * x / 8 + R * R * y * y / 2 - c_sq * R * x * y
    need(gap == (x - 2 * R * y) ** 2 / 8, "SOS certificate fails")
    const = (c_rb + HALF) / (F(1, 4) - F(1, 8))
    need(const == 5, "rearranged constant != 5")
    ST["A_const"] = const
    VAL["moment_A_const"] = [const]


def item_M07():
    c_rb, c_sq = ST["m05"]
    # lambda/4 <= c_rb + c_sq sqrt(lambda); s = sqrt(lambda): s^2/4 - c_sq s - c_rb <= 0
    qa, qb, qc = F(1, 4), -c_sq, -c_rb
    disc = qb * qb - 4 * qa * qc
    num, dnm = disc.numerator, disc.denominator
    m, k = sqrt_decompose(num * dnm)
    root = QS(-qb / (2 * qa), F(m) / dnm / (2 * qa), k)      # larger root
    small = QS(-qb / (2 * qa), -F(m) / dnm / (2 * qa), k)
    need((root * root * qa + root * qb + qc).is_zero(), "larger root wrong")
    need(small.sign() < 0, "smaller root not negative")
    lam = root * root
    need(lam.k == 6 and lam.p == F(5, 2) and lam.q == 1, "lambda != 5/2 + sqrt 6")
    need((QS(ST["A_const"], 0, 6) - lam).sign() > 0, "5/2 + sqrt 6 >= 5")
    VAL["moment_sharp_const"] = [lam.p, lam.q]


def item_M08():
    X, Z = vec("X", 3), vec("Z", 3)
    al, be = P.var("al"), P.var("be")
    lhs = vsub(vscale(al, X), vscale(be, Z))
    rhs = vadd(vscale(al - be, Z), vscale(al, vsub(X, Z)))
    need(all(l == r for l, r in zip(lhs, rhs)), "alpha X - beta Z identity fails")


def item_M09():
    # normalize M = 1 (both sides are homogeneous of degree 1 in the masses)
    lo, hi = HALF, F(2)
    max_a2 = max(lo * lo, hi * hi)    # alpha^2 increasing for alpha > 0
    min_8g = 8 * lo                   # gamma >= M/2
    need(max_a2 <= min_8g, "alpha^2/M <= 8 gamma fails")
    k_b = 1 / lo                      # delta^2/gamma <= delta^2 * 2/M
    need(k_b == 2, "B <= 2E fails")
    ST["m09"] = (F(8), k_b)


def item_M10():
    u, v = P.var("u"), P.var("v")
    need(2 * u * u + 2 * v * v - (u + v) ** 2 == (u - v) ** 2, "(u+v)^2 SOS fails")
    k8, k2 = ST["m09"]
    chain = 2 + 2 * k8 * ST["A_const"] * k2
    need(chain == 162, "chain constant != 162")
    need(chain == CFG["C0"], "chain constant != stated C0")
    VAL["C0"] = [chain]


def _cube_cells(eps, q):
    """Symbolic cells in x1 for sites -e1, e1, 0 and intercepts (eps q1, eps q2, a + eps q3),
    valid for small |eps| (left-to-right order: cell 0, cell 2, cell 1)."""
    slopes = [F(-1), F(1), F(0)]
    cs = [eps * q[0], eps * q[1], a + eps * q[2]]

    def cut(i, j):   # x where line i = line j
        return (cs[j] - cs[i]) * (1 / (slopes[i] - slopes[j]))

    x02 = cut(0, 2)
    x21 = cut(2, 1)
    return {0: (P.const(-1), x02), 2: (x02, x21), 1: (x21, P.const(1))}


def item_E01():
    den = CFG["den"]
    s = P.var("s")
    q = vec("q", 3)
    sites = [(-1,), (1,), (0,)]
    # faces at s = 0: adjacent pairs (0,2) at x1 = -a and (2,1) at x1 = a
    cells0 = _cube_cells(P(), q)
    need(cells0[0][1] == -a and cells0[2][1] == a, "face positions")
    g, bb = {}, {}
    for i, j in combinations(range(3), 2):
        dist = abs(sites[i][0] - sites[j][0])
        adj = (i, j) in ((0, 2), (1, 2))
        if adj:
            pos = cells0[0][1] if (i, j) == (0, 2) else cells0[2][1]
            g[(i, j)] = g[(j, i)] = P.const(den / dist)
            bb[(i, j)] = bb[(j, i)] = den * pos / dist
        else:
            # tie plane x1 = 0: line 2 (value a) beats lines 0, 1 (value 0) there
            need(pos_on(a - 0, "a", 0, HALF), "outer cells touch")
            g[(i, j)] = g[(j, i)] = P()
            bb[(i, j)] = bb[(j, i)] = P()
    need(g[(0, 2)] == HALF and g[(1, 2)] == HALF and g[(0, 1)].is_zero(), "g != 1/2")
    need(bb[(0, 2)] == HALF * (-a) and bb[(1, 2)] == HALF * a, "b != (face position)/2 e1")

    def mass(cells, i):
        lo, hi = cells[i]
        return (P.const(den)).integrate("x1", lo, hi)

    def mom(cells, i):
        lo, hi = cells[i]
        return (den * x1).integrate("x1", lo, hi)

    cm, cp = _cube_cells(-s, q), _cube_cells(s, q)
    for i in range(3):
        DM = sum((g[(i, j)] * (q[i] - q[j]) for j in range(3) if j != i), P())
        DB = sum((bb[(i, j)] * (q[i] - q[j]) for j in range(3) if j != i), P())
        lm = ((mass(cm, i) - mass(cp, i)) * HALF).div_var("s").subs("s", 0)
        lb = ((mom(cm, i) - mom(cp, i)) * HALF).div_var("s").subs("s", 0)
        need(lm == -DM, "mass derivative limit fails for cell %d" % i)
        need(lb == -DB, "moment derivative limit fails for cell %d" % i)
    # transverse moment components vanish: int over [-1,1] of x2 = 0
    need(P.var("x2").integrate("x2", -1, 1).is_zero(), "transverse moment")
    # exact envelope cross-check of the small-s case analysis
    for av, qv, sv in ((F(1, 5), (1, -2, 3), F(1, 1000)), (F(2, 5), (-3, 1, 2), F(1, 500)),
                       (F(1, 9), (0, 5, -1), F(1, 2000))):
        for eps in (sv, -sv):
            lines = [(-1, eps * qv[0]), (1, eps * qv[1]), (0, av + eps * qv[2])]
            ms, mo = [F(0)] * 3, [F(0)] * 3
            for l, r, idx in envelope(lines, -1, 1):
                ms[idx] += den * (r - l)
                mo[idx] += den * (r * r - l * l) / 2
            cells = _cube_cells(P.const(eps), q)
            env = {"a": av, "q0": qv[0], "q1": qv[1], "q2": qv[2]}
            for i in range(3):
                need(ms[i] == mass(cells, i).evaluate(env) and mo[i] == mom(cells, i).evaluate(env),
                     "envelope cell masses/moments disagree")
    ST["E01"] = (g, bb, [mass(cells0, i) for i in range(3)])


def item_E02():
    g, bb, M = ST["E01"]
    need(M[2] == ST["nu"][2][0] and M[0] == ST["nu"][0][0], "cell masses differ from S02")
    u, w = P.var("u"), P.var("w")
    lam = P.var("lam")

    def forms(qv):
        DM = [sum((g[(i, j)] * (qv[i] - qv[j]) for j in range(3) if j != i), P()) for i in range(3)]
        DB = [sum((bb[(i, j)] * (qv[i] - qv[j]) for j in range(3) if j != i), P()) for i in range(3)]
        return DM, DB

    DM1, DB1 = forms([P.const(1)] * 3)
    need(all(x.is_zero() for x in DM1 + DB1), "constants not in kernel")
    DM, DB = forms([u, w, P()])
    # clear denominators: multiply sum X_i^2 / M_i by M_0 M_1 M_2
    def qform(X):
        tot = P()
        for i in range(3):
            prod = P.const(1)
            for k in range(3):
                if k != i:
                    prod = prod * M[k]
            tot = tot + X[i] * X[i] * prod
        return tot

    QM, QB = qform(DM), qform(DB)

    def coeff_uw(Q, mono):
        out = P()
        for m, cf in Q.t.items():
            d = dict(m)
            if d.get("u", 0) == mono.get("u", 0) and d.get("w", 0) == mono.get("w", 0):
                rest = {n: e for n, e in d.items() if n not in ("u", "w")}
                out = out + P({tuple(sorted(rest.items())): cf})
        return out

    def matrix(Q):
        return (coeff_uw(Q, {"u": 2}), coeff_uw(Q, {"u": 1, "w": 1}) / 2, coeff_uw(Q, {"w": 2}))

    pm, qm = matrix(QB), matrix(QM)
    char = (pm[0] - lam * qm[0]) * (pm[2] - lam * qm[2]) - (pm[1] - lam * qm[1]) ** 2
    detq = qm[0] * qm[2] - qm[1] * qm[1]
    need(char == detq * (lam - a) * (lam - a ** 3), "eigenvalues are not a, a^3")
    need(pos_on(qm[0], "a", 0, HALF) and pos_on(detq, "a", 0, HALF), "mass form not definite")
    need(pos_on(a - a ** 3, "a", 0, HALF), "a^3 >= a")
    # lambda = a < C0 R^2 with R^2 = d >= 2
    need(pos_on(CFG["C0"] * 2 - a, "a", 0, HALF), "a >= 162 R^2")
    need(CFG["C0"] == C0_PRINTED, "stated C0 differs from the moment lemma")
    VAL["cube_moment_eigs"] = ["a", "a^3"]


def item_G01():
    tt, al, be, h, L = (P.var(n) for n in ("tt", "al", "be", "h", "L"))
    gc = vec("gc", 5)
    g = sum((gc[k] * tt ** k for k in range(5)), P())
    gs = g.subs("tt", tt + h)
    lhs = (gs - g).integrate("tt", al, be - h)
    rhs = g.integrate("tt", be - h, be) - g.integrate("tt", al, al + h)
    need(lhs == rhs, "telescoping identity fails")
    need((L * h) + (L * h) == 2 * L * h, "2Lh")


def item_G02():
    dl, L, h = P.var("dl"), P.var("L"), P.var("h")
    need(2 * L * dl - dl * dl == dl * (2 * L - dl), "delta(2L - delta) factorization")
    need((2 * L) * (2 * L * h) == 4 * L * L * h, "per-slice 4L^2 h")
    ST["G02"] = F(2) * F(2)


def item_G03():
    L = P.var("L")
    need((2 * L) ** 2 == 4 * L * L, "(2L)^2")
    ST["G03"] = F(4)


def item_G04():
    x, y = P.var("x"), P.var("y")
    need(2 * x * x + 2 * y * y - (x - y) ** 2 == (x + y) ** 2, "(a-b)^2 SOS fails")
    ST["G04"] = F(2) + F(2)


def item_G05():
    x, y, z = P.var("x"), P.var("y"), P.var("z")
    need(3 * (x * x + y * y + z * z) - (x + y + z) ** 2 == (x - y) ** 2 + (y - z) ** 2 + (z - x) ** 2,
         "(a+b+c)^2 SOS fails")
    allowed = 3 * ST["G04"]
    quot = 3 * (ST["G02"] + ST["G02"])
    strip = ST["G03"]
    need((allowed, quot, strip) == (12, 24, 4), "slice coefficients")
    need(quot + strip == CFG["slice_c"], "24 + 4 != slice constant")
    ST["slice_total"] = quot + strip
    VAL["slice_consts"] = [allowed, quot, strip]


def item_G06():
    per_allowed, per_rest = F(12), ST["slice_total"]
    for d in range(2, 6):
        vol, pk, proj = cube_geometry(d)
        need(sum(per_allowed for _ in range(d)) == 12 * d, "12d")
        need(sum(per_rest * Aj / vol for Aj in proj) == CFG["slice_c"] * pk / vol, "28 L^2 P_K/|K|")
        need(pk / vol == F(d, 2), "P_K/|K| != d/2")


def item_G07():
    dd = P.var("d")
    m = ST["map_sq"]
    Acoef = 12 * dd * ST["pot_sq"]                 # A = 12 d ||f||^2
    Bcoef = CFG["slice_c"] * 1 * F(1, 2) * dd      # B = slice L^2 P_K/|K|, L = 1
    # map^2 <= A/h^2 + B h for all h > 0  <=>  27 A B^2 - 4 m^3 >= 0 (cubic in h minimized at h=2m/(3B))
    hh = P.var("hh")
    cubic = Bcoef * hh ** 3 - m * hh * hh + Acoef
    need(cubic.diff("hh") == hh * (3 * Bcoef * hh - 2 * m), "cubic derivative")
    # min_h (A/h^2 + B h): h^3 = 2A/B gives value 3A/h^2, and (3A)^3 B^2 = (27AB^2/4) (2A)^2
    min3 = 27 * Acoef * Bcoef * Bcoef / 4
    need((3 * Acoef) ** 3 * Bcoef * Bcoef == min3 * (2 * Acoef) ** 2, "min formula")
    X = (min3.div_var("d", 3))                     # min^3 = d^3 X(a)
    need(not ({"d"} & X.vars()), "min^3 not d^3 X(a)")
    need(nonneg_on(X, "a", 0, HALF), "X negative")
    Y = m ** 3
    need(pos_on(8 * X - Y, "a", 0, HALF), "slice bound fails on the cube family at d = 2")
    need((8 * X - Y).subs("a", HALF).evaluate({}) > 0, "slice bound fails at a = 1/2")
    Xc, Yc = X.coeffs("a"), Y.coeffs("a")
    need(all(v == 0 for v in Xc[:3]) and all(v == 0 for v in Yc[:3]) and Xc[3] != 0, "lowest degree")
    c = Yc[3] / Xc[3]
    need(c < 1, "c >= 1")
    VAL["slice_saturation_cubed"] = [c]


def item_C01():
    d, R2, L2, PKK, S, w = (P.var(n) for n in ("d", "R2", "L2", "PKK", "S", "w"))
    th = CFG["theta"]
    fsq_coef = (1 + S) ** 2 * R2           # ||f||^2 <= (1+sqrt C0)^2 R^2 w^2
    # terms: (12 d / h^2) * fsq_coef * w^2 and slice * L^2 * PKK * h, with h = w^theta
    t1_coef, t1_exp = 12 * d * fsq_coef, 2 - 2 * th
    t2_coef, t2_exp = CFG["slice_c"] * L2 * PKK, th
    need(t1_exp == F(2, 3) and t2_exp == F(2, 3), "w exponents are not both 2/3")
    cstar2 = 12 * d * R2 * (1 + S) ** 2 + CSTAR_PRINTED_SLICE * L2 * PKK
    need(t1_coef + t2_coef == cstar2, "coefficient != C_*^2")


def item_C02():
    # order w^min(2-2th, th): increasing line th, decreasing line 2-2th meet at th*
    th = F(2, 2 + 1)
    need(2 - 2 * th == th, "intersection")
    for eps in (F(1, 10), F(1, 1000)):
        need(min(2 - 2 * (th - eps), th - eps) < th and min(2 - 2 * (th + eps), th + eps) < th,
             "not maximal at 2/3")
    need(th / 2 == ST.get("root", None), "map exponent th/2 != sharp exponent 1/3")
    VAL["h_exponent"] = [th]


ITEMS = [
    ("S01", item_S01), ("S02", item_S02), ("S03", item_S03), ("S04", item_S04),
    ("S05", item_S05), ("S06", item_S06), ("S07", item_S07), ("S08", item_S08),
    ("S09", item_S09), ("S10", item_S10), ("S11", item_S11), ("S12", item_S12),
    ("P01", item_P01), ("P02", item_P02), ("P03", item_P03), ("P04", item_P04),
    ("P05", item_P05), ("P06", item_P06), ("P07", item_P07), ("P08", item_P08),
    ("P09", item_P09), ("P10", item_P10),
    ("M01", item_M01), ("M02", item_M02), ("M03", item_M03), ("M04", item_M04),
    ("M05", item_M05), ("M06", item_M06), ("M07", item_M07), ("M08", item_M08),
    ("M09", item_M09), ("M10", item_M10),
    ("E01", item_E01), ("E02", item_E02),
    ("G01", item_G01), ("G02", item_G02), ("G03", item_G03), ("G04", item_G04),
    ("G05", item_G05), ("G06", item_G06), ("G07", item_G07),
    ("C01", item_C01), ("C02", item_C02),
]

VALUE_LINES = [   # (name, gating item)
    ("map_sq", "S07"), ("w2_sq", "S03"), ("w1", "S04"), ("symdiff_over_b", "S05"),
    ("pot_sq", "P04"), ("pot_over_w2sq", "P04"), ("ratio6_at_third", "S11"),
    ("moment_A_const", "M06"), ("moment_sharp_const", "M07"), ("C0", "M10"),
    ("cube_moment_eigs", "E02"), ("slice_consts", "G05"),
    ("slice_saturation_cubed", "G07"), ("cstar_sq_cube", "S12"), ("h_exponent", "C02"),
]


def fmt(x):
    if isinstance(x, str):
        return x
    x = F(x)
    return str(x.numerator) if x.denominator == 1 else "%d/%d" % (x.numerator, x.denominator)


def run(control):
    if control == "b-equals-a":
        CFG["bfac"] = F(1)
    elif control == "lebesgue-slice":
        CFG["den"] = F(1)
    elif control == "C0-160":
        CFG["C0"] = 160
    elif control == "slice-24":
        CFG["slice_c"] = 24
    elif control == "h-exponent-half":
        CFG["theta"] = F(1, 2)
    verdicts = {}
    for name, fn in ITEMS:
        try:
            fn()
            verdicts[name] = "holds"
        except ItemFail as e:
            verdicts[name] = "fails"
            print("FAIL %s: %s" % (name, e))
        except KeyError as e:    # a prerequisite item did not record its value
            verdicts[name] = "skipped"
            print("SKIP %s: prerequisite value %s missing" % (name, e))
        except Exception as e:   # arithmetic errors
            verdicts[name] = "fails"
            print("FAIL %s: %s: %s" % (name, type(e).__name__, e))
    lines = ["family374 canonical summary v1", "source_commit " + SOURCE_COMMIT]
    for name, _ in ITEMS:
        lines.append("%s %s" % (name, verdicts[name]))
    for vname, gate in VALUE_LINES:
        if verdicts[gate] == "holds" and vname in VAL:
            lines.append("value %s %s" % (vname, " ".join(fmt(x) for x in VAL[vname])))
        else:
            lines.append("value %s missing" % vname)
    lines.append("end")
    block = "".join(l + "\n" for l in lines)
    digest = hashlib.sha256(block.encode("ascii")).hexdigest()
    sys.stdout.write(block)
    print("summary_sha256 = %s" % digest)
    ok = all(v == "holds" for v in verdicts.values())
    if ok and digest != PINNED_SUMMARY_SHA256:
        print("summary hash differs from pinned %s" % PINNED_SUMMARY_SHA256)
        ok = False
    print("RESULT: holds" if ok else "RESULT: fails")
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--negative-control", choices=CONTROLS, default=None)
    args = ap.parse_args()
    try:
        code = run(args.negative_control)
    except Exception as e:  # never a traceback
        print("internal error: %s: %s" % (type(e).__name__, e))
        print("RESULT: fails")
        code = 1
    sys.exit(code)


if __name__ == "__main__":
    main()

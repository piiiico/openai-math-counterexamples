#!/usr/bin/env python3
"""Independent exact checker for row 195 (family195).

Subject: the numerical content of "A Complete Local Domain without a Small
Cohen-Macaulay Module", openai/math commit
fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb, directory
preprints/A-Complete-Local-Domain-Without-a-Small-Cohen-Macaulay-Module-September-23-2026/build/
(files paper.tex and surface.tex, copied next to this program).

Written with Anthropic Claude (Claude Code) from TASK.md and the two TeX files
only.  Standard library only.  Exact arithmetic only (int and
fractions.Fraction); a float anywhere in the algebra raises TypeError, which is
reported as an error, never as a verdict.  There are no assert statements:
every check records an explicit mismatch, so the program behaves identically
under python -O.

Usage (from this directory):
    python independent_check.py
    python independent_check.py --negative-control NAME

Exit status: 0 when every item holds and the summary hash equals
PINNED_SUMMARY_SHA256; 1 otherwise.  Under a negative control the result is
always "fails"; the exit status is 1 when the named item fails through a
recorded mathematical mismatch, and 2 when it does not (an ineffective
control).
"""

import hashlib
import itertools
import sys
from fractions import Fraction
from functools import reduce
from math import gcd

SOURCE_COMMIT = "fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb"
PINNED_SUMMARY_SHA256 = "cf3fb197b7e5f67275ae190210fbcd850710a4c662a87acd07b968fce3fc87bb"

CONTROL_TARGETS = {
    "collinear-triple": "B05",
    "no-exceptional-branch": "B06",
    "full-ramification": "C01",
    "stratum-degree": "C04",
    "todd-P2": "O04",
    "interval-two": "O09",
    "exponent-five": "P01",
}

CONTROL = None  # set by main() from --negative-control
MAX_MESSAGES = 6
HALF = Fraction(1, 2)


def control_is(name):
    return CONTROL == name


def evaluation_n():
    """The value of n at which the paper's n = 7 numbers are evaluated (paper.tex:634)."""
    return 5 if control_is("exponent-five") else 7


def fmt_q(value):
    value = Fraction(value)
    if value.denominator == 1:
        return str(value.numerator)
    return f"{value.numerator}/{value.denominator}"


def exact(value):
    """Coerce an int or Fraction to Fraction; reject floats and anything else."""
    if isinstance(value, bool):
        raise TypeError("bool is not an exact coefficient")
    if isinstance(value, (int, Fraction)):
        return Fraction(value)
    raise TypeError(f"non-exact coefficient of type {type(value).__name__}")


# ---------------------------------------------------------------------------
# Laurent polynomials in n (Q[n, 1/n]).  A "polynomial in n" is one with only
# nonnegative exponents; a "polynomial in t = 1/n" is one with only
# nonpositive exponents (t^k is stored as n^(-k)).
# ---------------------------------------------------------------------------


class LPoly:
    __slots__ = ("c",)

    def __init__(self, coeffs=None):
        c = {}
        if coeffs:
            for e, v in coeffs.items():
                v = exact(v)
                if v != 0:
                    c[int(e)] = v
        self.c = c

    @staticmethod
    def lift(x):
        if isinstance(x, LPoly):
            return x
        return LPoly({0: exact(x)})

    def __add__(self, other):
        other = LPoly.lift(other)
        r = dict(self.c)
        for e, v in other.c.items():
            r[e] = r.get(e, 0) + v
        return LPoly(r)

    __radd__ = __add__

    def __neg__(self):
        return LPoly({e: -v for e, v in self.c.items()})

    def __sub__(self, other):
        return self + (-LPoly.lift(other))

    def __rsub__(self, other):
        return LPoly.lift(other) + (-self)

    def __mul__(self, other):
        other = LPoly.lift(other)
        r = {}
        for e1, v1 in self.c.items():
            for e2, v2 in other.c.items():
                r[e1 + e2] = r.get(e1 + e2, 0) + v1 * v2
        return LPoly(r)

    __rmul__ = __mul__

    def __pow__(self, k):
        if not isinstance(k, int) or k < 0:
            raise ValueError("LPoly power must be a nonnegative int")
        r = LPoly({0: 1})
        for _ in range(k):
            r = r * self
        return r

    def __eq__(self, other):
        if isinstance(other, (LPoly, int, Fraction)) and not isinstance(other, bool):
            return self.c == LPoly.lift(other).c
        return NotImplemented

    __hash__ = None

    def is_zero(self):
        return not self.c

    def div_term(self, other):
        """Exact division by a nonzero single-term Laurent polynomial."""
        other = LPoly.lift(other)
        if len(other.c) != 1:
            raise ValueError("divisor is not a single nonzero term")
        (e0, v0), = other.c.items()
        return LPoly({e - e0: v / v0 for e, v in self.c.items()})

    def evaluate(self, x):
        x = exact(x)
        total = Fraction(0)
        for e, v in self.c.items():
            total += v * x ** e
        return total

    def token_n(self):
        if not self.c:
            return "0"
        if min(self.c) < 0:
            return None
        return ",".join(fmt_q(self.c.get(e, 0)) for e in range(max(self.c) + 1))

    def token_t(self):
        if not self.c:
            return "0"
        if max(self.c) > 0:
            return None
        return ",".join(fmt_q(self.c.get(-k, 0)) for k in range(-min(self.c) + 1))

    def __repr__(self):
        if not self.c:
            return "0"
        out = ""
        for e in sorted(self.c, reverse=True):
            v = self.c[e]
            mag = fmt_q(abs(v))
            body = mag if e == 0 else (f"n^{e}" if mag == "1" else f"{mag}*n^{e}")
            if not out:
                out = ("-" if v < 0 else "") + body
            else:
                out += (" - " if v < 0 else " + ") + body
        return out


N_ = LPoly({1: 1})        # n
T_ = LPoly({-1: 1})       # t = 1/n
D_ = LPoly({5: 1})        # d = n^5 (TASK.md conventions; surface.tex:118)


# ---------------------------------------------------------------------------
# Multivariate polynomials with named variables and Fraction coefficients.
# A monomial is a sorted tuple of (variable, exponent) pairs.
# ---------------------------------------------------------------------------


def _mono_mul(m1, m2):
    if not m1:
        return m2
    if not m2:
        return m1
    d = dict(m1)
    for var, e in m2:
        d[var] = d.get(var, 0) + e
    return tuple(sorted(d.items()))


def _mono_gcd(m1, m2):
    d2 = dict(m2)
    out = []
    for var, e in m1:
        if var in d2:
            k = min(e, d2[var])
            if k > 0:
                out.append((var, k))
    return tuple(out)


def _mono_div(m, g):
    dg = dict(g)
    out = []
    for var, e in m:
        k = e - dg.get(var, 0)
        if k < 0:
            raise ValueError("monomial does not divide")
        if k:
            out.append((var, k))
    for var in dg:
        if var not in dict(m):
            raise ValueError("monomial does not divide")
    return tuple(out)


def _mono_lcm(m1, m2):
    d = dict(m1)
    for var, e in m2:
        d[var] = max(d.get(var, 0), e)
    return tuple(sorted(d.items()))


class MPoly:
    __slots__ = ("t",)

    def __init__(self, terms=None):
        t = {}
        if terms:
            for m, v in terms.items():
                v = exact(v)
                if v != 0:
                    t[m] = v
        self.t = t

    @staticmethod
    def var(name):
        return MPoly({((name, 1),): 1})

    @staticmethod
    def const(value):
        return MPoly({(): exact(value)})

    @staticmethod
    def lift(x):
        if isinstance(x, MPoly):
            return x
        return MPoly.const(x)

    def __add__(self, other):
        if isinstance(other, RatFunc):
            return NotImplemented
        other = MPoly.lift(other)
        r = dict(self.t)
        for m, v in other.t.items():
            r[m] = r.get(m, 0) + v
        return MPoly(r)

    __radd__ = __add__

    def __neg__(self):
        return MPoly({m: -v for m, v in self.t.items()})

    def __sub__(self, other):
        if isinstance(other, RatFunc):
            return NotImplemented
        return self + (-MPoly.lift(other))

    def __rsub__(self, other):
        return MPoly.lift(other) + (-self)

    def __mul__(self, other):
        if isinstance(other, RatFunc):
            return NotImplemented
        other = MPoly.lift(other)
        r = {}
        for m1, v1 in self.t.items():
            for m2, v2 in other.t.items():
                m = _mono_mul(m1, m2)
                r[m] = r.get(m, 0) + v1 * v2
        return MPoly(r)

    __rmul__ = __mul__

    def __pow__(self, k):
        if not isinstance(k, int) or k < 0:
            raise ValueError("MPoly power must be a nonnegative int")
        r = MPoly.const(1)
        for _ in range(k):
            r = r * self
        return r

    def __eq__(self, other):
        if isinstance(other, RatFunc):
            return NotImplemented
        if isinstance(other, (MPoly, int, Fraction)) and not isinstance(other, bool):
            return self.t == MPoly.lift(other).t
        return NotImplemented

    __hash__ = None

    def is_zero(self):
        return not self.t

    def single_term(self):
        if len(self.t) == 1:
            (m, v), = self.t.items()
            return m, v
        return None

    def coeff(self, name, e):
        out = {}
        for mono, v in self.t.items():
            k = 0
            rest = []
            for var, x in mono:
                if var == name:
                    k = x
                else:
                    rest.append((var, x))
            if k == e:
                key = tuple(rest)
                out[key] = out.get(key, 0) + v
        return MPoly(out)

    def degree_in(self, name):
        best = 0
        for mono in self.t:
            for var, x in mono:
                if var == name and x > best:
                    best = x
        return best

    def variables(self):
        return sorted({var for mono in self.t for var, _ in mono})

    def subs(self, name, value):
        """Substitute name := value (number, MPoly or RatFunc); returns RatFunc."""
        value = RatFunc.lift(value)
        result = RatFunc(MPoly.const(0))
        top = self.degree_in(name)
        power = RatFunc(MPoly.const(1))
        for e in range(top + 1):
            part = self.coeff(name, e)
            if not part.is_zero():
                result = result + RatFunc(part) * power
            power = power * value
        return result

    def evaluate(self, env):
        total = Fraction(0)
        for mono, v in self.t.items():
            term = v
            for var, x in mono:
                if var not in env:
                    raise ValueError(f"no value for symbol {var}")
                term *= exact(env[var]) ** x
            total += term
        return total

    def __repr__(self):
        if not self.t:
            return "0"
        parts = []
        for mono in sorted(self.t):
            name = "*".join(f"{var}^{x}" if x > 1 else var for var, x in mono)
            coef = fmt_q(self.t[mono])
            parts.append(f"{coef}*{name}" if name else coef)
        return " + ".join(parts)


def V(name):
    return MPoly.var(name)


def _normalize(num, den):
    if num.is_zero():
        return MPoly.const(0), MPoly.const(1)
    single = den.single_term()
    if single is None:
        return num, den
    mono, coef = single
    g = mono
    for m in num.t:
        if not g:
            break
        g = _mono_gcd(g, m)
    new_num = MPoly({_mono_div(m, g): v / coef for m, v in num.t.items()})
    new_den = MPoly({_mono_div(mono, g): 1})
    return new_num, new_den


class RatFunc:
    """A quotient num/den of MPolys; equality is the polynomial identity num1*den2 = num2*den1."""

    __slots__ = ("num", "den")

    def __init__(self, num, den=None):
        num = MPoly.lift(num)
        den = MPoly.const(1) if den is None else MPoly.lift(den)
        if den.is_zero():
            raise ZeroDivisionError("zero denominator")
        self.num, self.den = _normalize(num, den)

    @staticmethod
    def lift(x):
        if isinstance(x, RatFunc):
            return x
        return RatFunc(MPoly.lift(x))

    def __add__(self, other):
        other = RatFunc.lift(other)
        if self.den == other.den:
            return RatFunc(self.num + other.num, self.den)
        a = self.den.single_term()
        b = other.den.single_term()
        if a is not None and b is not None:
            (ma, ca), (mb, cb) = a, b
            lcm = _mono_lcm(ma, mb)
            num = (self.num * MPoly({_mono_div(lcm, ma): 1 / ca})
                   + other.num * MPoly({_mono_div(lcm, mb): 1 / cb}))
            return RatFunc(num, MPoly({lcm: 1}))
        return RatFunc(self.num * other.den + other.num * self.den, self.den * other.den)

    __radd__ = __add__

    def __neg__(self):
        return RatFunc(-self.num, self.den)

    def __sub__(self, other):
        return self + (-RatFunc.lift(other))

    def __rsub__(self, other):
        return RatFunc.lift(other) + (-self)

    def __mul__(self, other):
        other = RatFunc.lift(other)
        return RatFunc(self.num * other.num, self.den * other.den)

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = RatFunc.lift(other)
        if other.num.is_zero():
            raise ZeroDivisionError("division by the zero rational function")
        return RatFunc(self.num * other.den, self.den * other.num)

    def __rtruediv__(self, other):
        return RatFunc.lift(other) / self

    def __pow__(self, k):
        if not isinstance(k, int) or k < 0:
            raise ValueError("RatFunc power must be a nonnegative int")
        r = RatFunc(MPoly.const(1))
        for _ in range(k):
            r = r * self
        return r

    def __eq__(self, other):
        if isinstance(other, (RatFunc, MPoly, int, Fraction)) and not isinstance(other, bool):
            other = RatFunc.lift(other)
            return (self.num * other.den - other.num * self.den).is_zero()
        return NotImplemented

    __hash__ = None

    def subs(self, name, value):
        return self.num.subs(name, value) / self.den.subs(name, value)

    def evaluate(self, env):
        d = self.den.evaluate(env)
        if d == 0:
            raise ZeroDivisionError("denominator vanishes at the sample point")
        return self.num.evaluate(env) / d

    def __repr__(self):
        return f"({self.num!r})/({self.den!r})"


# ---------------------------------------------------------------------------
# Chow ring of a smooth projective surface with Q-coefficients, truncated:
# an element is (rank part, divisor part as {basis name: scalar}, degree of the
# zero-cycle part).  Scalars are MPolys.  The intersection pairing on the
# divisor basis is a symmetric "gram" dict keyed by sorted name pairs.
# ---------------------------------------------------------------------------


class Chow:
    __slots__ = ("r", "d", "p")

    def __init__(self, r, d, p):
        self.r = MPoly.lift(r)
        self.d = {k: MPoly.lift(v) for k, v in d.items()}
        self.p = MPoly.lift(p)

    def __add__(self, other):
        keys = set(self.d) | set(other.d)
        return Chow(self.r + other.r,
                    {k: self.d.get(k, MPoly.const(0)) + other.d.get(k, MPoly.const(0)) for k in keys},
                    self.p + other.p)

    def __sub__(self, other):
        return self + other.scale(-1)

    def scale(self, c):
        c = MPoly.lift(c)
        return Chow(self.r * c, {k: v * c for k, v in self.d.items()}, self.p * c)

    def divisor(self, name):
        return self.d.get(name, MPoly.const(0))


def gram_entry(gram, b1, b2):
    key = (b1, b2) if b1 <= b2 else (b2, b1)
    return MPoly.lift(gram[key])


def chow_pair(d1, d2, gram):
    total = MPoly.const(0)
    for b1, v1 in d1.items():
        for b2, v2 in d2.items():
            total = total + v1 * v2 * gram_entry(gram, b1, b2)
    return total


def chow_mul(x, y, gram):
    keys = set(x.d) | set(y.d)
    d = {}
    for k in keys:
        d[k] = x.r * y.d.get(k, MPoly.const(0)) + y.r * x.d.get(k, MPoly.const(0))
    p = x.r * y.p + y.r * x.p + chow_pair(x.d, y.d, gram)
    return Chow(x.r * y.r, d, p)


def chow_exp(divisor, gram):
    """ch of the line bundle O(D) = exp(D) = 1 + D + D^2/2."""
    dpart = Chow(0, divisor, 0)
    square = chow_mul(dpart, dpart, gram)
    return Chow(1, {}, 0) + dpart + square.scale(HALF)


P2_GRAM = {("h", "h"): 1}  # h^2 = 1 on P^2


def p2_exp(a):
    return chow_exp({"h": MPoly.lift(a)}, P2_GRAM)


def todd_p2():
    """td(P^2) as used in O04 (TASK.md O04): 1 + (3/2) h + h^2; the todd-P2 control uses 1 + h + h^2."""
    if control_is("todd-P2"):
        return Chow(1, {"h": 1}, 1)
    return Chow(1, {"h": Fraction(3, 2)}, 1)


def todd_p2_from_series():
    """Independent derivation: td(P^2) = Q(h)^3 with Q(x) = x/(1 - e^(-x)) (Euler sequence)."""
    # f(x) = (1 - e^(-x))/x = sum_k (-1)^k x^k/(k+1)!
    f = []
    fact = 1
    for k in range(3):
        fact *= (k + 1)
        f.append(Fraction((-1) ** k, fact))
    g = [Fraction(1)]
    for k in range(1, 3):
        g.append(-sum(f[i] * g[k - i] for i in range(1, k + 1)))
    q = Chow(1, {"h": g[1]}, g[2])
    return chow_mul(chow_mul(q, q, P2_GRAM), q, P2_GRAM)


def x_gram():
    """Symbolic Gram matrix on (A = c_1(G), K = K_X, H) on the surface X (TASK.md O04, O06)."""
    u, h, mu = V("u"), V("h"), V("mu")
    return {
        ("A", "A"): V("gAA"),
        ("A", "H"): u * h * mu,      # c_1(G).H = u h mu (definition of mu, paper.tex:178-179)
        ("A", "K"): V("s"),          # c_1(G).K_X = s
        ("H", "H"): h,               # H^2 = h
        ("H", "K"): V("k"),          # K_X.H = k
        ("K", "K"): V("gKK"),        # K_X^2
    }


def rpair(d1, d2, gram):
    total = RatFunc(MPoly.const(0))
    for b1, v1 in d1.items():
        for b2, v2 in d2.items():
            total = total + RatFunc.lift(v1) * RatFunc.lift(v2) * RatFunc(gram_entry(gram, b1, b2))
    return total


# ---------------------------------------------------------------------------
# The Picard lattice of B and the configuration of four points.
# ---------------------------------------------------------------------------

FORM = (1, -1, -1, -1, -1)                                    # surface.tex:30-32
POINTS = (1, 2, 3, 4)
LINES = ((1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4))      # TASK.md numbering


def basis_vector(j):
    return tuple(1 if k == j else 0 for k in range(5))


L_VEC = basis_vector(0)
E_VEC = {i: basis_vector(i) for i in POINTS}
BASIS = tuple(basis_vector(j) for j in range(5))


def vadd(*vectors):
    out = [0] * 5
    for v in vectors:
        for k in range(5):
            out[k] = out[k] + v[k]
    return tuple(out)


def vscale(c, v):
    return tuple(c * x for x in v)


def vneg(v):
    return tuple(-x for x in v)


def pic_dot(u, v):
    total = 0
    for f, a, b in zip(FORM, u, v):
        total = total + f * (a * b)
    return total


def line_class(pair):
    """Strict transform of the line through the points of `pair`: l minus e_k for each blown-up point on it."""
    v = list(L_VEC)
    for k in POINTS:
        if k in pair:
            v[k] -= 1
    return tuple(v)


def opposite_pairs():
    out = []
    for a in range(1, 7):
        for b in range(a + 1, 7):
            if set(LINES[a - 1]).isdisjoint(LINES[b - 1]):
                out.append((a, b))
    return out


def components():
    return [("L", a) for a in range(1, 7)] + [("e", i) for i in POINTS]


def branch_components():
    """Components of Delta (surface.tex:46); the no-exceptional-branch control drops the e_i."""
    comps = [("L", a) for a in range(1, 7)]
    if not control_is("no-exceptional-branch"):
        comps += [("e", i) for i in POINTS]
    return comps


def comp_name(comp):
    return f"L_{comp[1]}" if comp[0] == "L" else f"e_{comp[1]}"


def incidence_meeting(c1, c2):
    """Number of meeting points predicted by the incidence description (surface.tex:48-53)."""
    if c1[0] == "e" and c2[0] == "e":
        return 0
    if c1[0] == "L" and c2[0] == "L":
        return 1 if set(LINES[c1[1] - 1]).isdisjoint(LINES[c2[1] - 1]) else 0
    lc, ec = (c1, c2) if c1[0] == "L" else (c2, c1)
    return 1 if ec[1] in LINES[lc[1] - 1] else 0


def nodes_from_incidence():
    comps = components()
    out = []
    for x in range(len(comps)):
        for y in range(x + 1, len(comps)):
            if incidence_meeting(comps[x], comps[y]) == 1:
                out.append((comps[x], comps[y]))
    return out


def order_along(comp, line_pair):
    """Order of vanishing of the pulled-back form of the line `line_pair` along a component of B."""
    if comp[0] == "L":
        return 1 if LINES[comp[1] - 1] == line_pair else 0
    return 1 if comp[1] in line_pair else 0


def valuation_vector(comp, numbering):
    """(ord_C r_1, ..., ord_C r_5) with r_b = l_{numbering[b]}/l_{numbering[6]}."""
    den = numbering[5]
    return tuple(order_along(comp, numbering[b]) - order_along(comp, den) for b in range(5))


def list_gcd(values):
    return reduce(gcd, (abs(v) for v in values), 0)


def minors_gcd(u, v):
    return list_gcd(u[i] * v[j] - u[j] * v[i] for i in range(len(u)) for j in range(i + 1, len(u)))


def det_exact(matrix):
    a = [[Fraction(x) for x in row] for row in matrix]
    size = len(a)
    det = Fraction(1)
    for col in range(size):
        piv = next((r for r in range(col, size) if a[r][col] != 0), None)
        if piv is None:
            return Fraction(0)
        if piv != col:
            a[col], a[piv] = a[piv], a[col]
            det = -det
        det *= a[col][col]
        for r in range(col + 1, size):
            factor = a[r][col] / a[col][col]
            if factor:
                for c in range(col, size):
                    a[r][c] -= factor * a[col][c]
    return det


def rank_exact(rows):
    a = [[Fraction(x) for x in row] for row in rows]
    rank = 0
    ncols = len(a[0]) if a else 0
    for col in range(ncols):
        piv = next((r for r in range(rank, len(a)) if a[r][col] != 0), None)
        if piv is None:
            continue
        a[rank], a[piv] = a[piv], a[rank]
        for r in range(len(a)):
            if r != rank and a[r][col] != 0:
                factor = a[r][col] / a[rank][col]
                for c in range(col, ncols):
                    a[r][c] -= factor * a[rank][c]
        rank += 1
    return rank


def cross(u, v):
    return (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])


def dot3(u, v):
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def det3(a, b, c):
    return dot3(a, cross(b, c))


def primitive(v):
    """Primitive integer representative with first nonzero entry positive; None for the zero vector."""
    g = list_gcd(v)
    if g == 0:
        return None
    w = [x // g for x in v]
    first = next(x for x in w if x != 0)
    if first < 0:
        w = [-x for x in w]
    return tuple(w)


def point_coordinates():
    """TASK.md conventions: p1 = (1:0:0), p2 = (0:1:0), p3 = (0:0:1), p4 = (1:1:1)."""
    pts = {1: (1, 0, 0), 2: (0, 1, 0), 3: (0, 0, 1), 4: (1, 1, 1)}
    if control_is("collinear-triple"):
        pts[4] = (1, 1, 0)
    return pts


def line_forms(pts):
    return {a: cross(pts[i], pts[j]) for a, (i, j) in enumerate(LINES, 1)}


def is_prime(n):
    if n < 2:
        return False
    k = 2
    while k * k <= n:
        if n % k == 0:
            return False
        k += 1
    return True


def as_integer(value):
    value = Fraction(value)
    return value.numerator if value.denominator == 1 else None


def show(value):
    """Readable rendering of a computed or target value for diagnostic comment lines."""
    if isinstance(value, Fraction):
        return fmt_q(value)
    if isinstance(value, tuple):
        return "(" + ", ".join(show(x) for x in value) + ")"
    if isinstance(value, list):
        return "[" + ", ".join(show(x) for x in value) + "]"
    return repr(value)


# ---------------------------------------------------------------------------
# Item bookkeeping.
# ---------------------------------------------------------------------------


class Item:
    def __init__(self, ident, func, prereqs):
        self.ident = ident
        self.func = func
        self.prereqs = prereqs
        self.mismatches = []
        self.error = None
        self.skipped_by = None

    def fail(self, message):
        self.mismatches.append(" ".join(str(message).split()))

    def equal(self, computed, target, what):
        if computed == target:
            return True
        self.fail(f"{what}: computed {show(computed)}, target {show(target)}")
        return False

    def require(self, condition, message):
        if condition:
            return True
        self.fail(message)
        return False

    @property
    def holds(self):
        return self.skipped_by is None and self.error is None and not self.mismatches

    @property
    def rejected_by_mismatch(self):
        return self.skipped_by is None and self.error is None and bool(self.mismatches)


def poly_equal(it, computed, target, what):
    """Exact identity of Laurent polynomials in n, then evaluation of both sides at n = 7."""
    computed = LPoly.lift(computed)
    target = LPoly.lift(target)
    if not (computed == target):
        it.fail(f"{what}: computed {computed!r}, target {target!r}")
        return False
    n = evaluation_n()
    if computed.evaluate(n) != target.evaluate(n):
        it.fail(f"{what}: values at n = {n} differ")
        return False
    return True


class Context:
    def __init__(self):
        self.values = {}


# ---------------------------------------------------------------------------
# B items: the blown-up plane B and the branch divisor.
# ---------------------------------------------------------------------------

K_B_TEX = (-3, 1, 1, 1, 1)   # surface.tex:33  K_B = -3l + e_1 + e_2 + e_3 + e_4
K_B_SQUARED_TEX = 5          # surface.tex:62  K_B^2 = 5


def item_B01(ctx, it):
    # surface.tex:30-32: l^2 = 1, l.e_i = 0, e_i.e_j = -delta_ij (our FORM).
    it.equal(pic_dot(L_VEC, L_VEC), 1, "l^2")
    for i in POINTS:
        it.equal(pic_dot(L_VEC, E_VEC[i]), 0, f"l.e_{i}")
        for j in POINTS:
            it.equal(pic_dot(E_VEC[i], E_VEC[j]), -1 if i == j else 0, f"e_{i}.e_{j}")
    # Derive K_B independently by adjunction: a general line (class l) and each e_i
    # are smooth rational curves, so C^2 + K.C = -2; K.b_j = FORM[j] * x_j.
    derived = []
    for j, b in enumerate(BASIS):
        derived.append(Fraction(-2 - pic_dot(b, b), FORM[j]))
    if any(x.denominator != 1 for x in derived):
        it.fail(f"adjunction gives a non-integral canonical class {derived}")
        return
    derived = tuple(x.numerator for x in derived)
    it.equal(derived, K_B_TEX, "K_B from adjunction vs surface.tex:33")
    kb = K_B_TEX
    k2 = pic_dot(kb, kb)
    it.equal(k2, K_B_SQUARED_TEX, "K_B^2 (surface.tex:62)")
    for i in POINTS:
        e2 = pic_dot(E_VEC[i], E_VEC[i])
        ke = pic_dot(kb, E_VEC[i])
        it.equal(e2, -1, f"e_{i}^2")
        it.equal(ke, -1, f"K_B.e_{i}")
        it.equal(e2 + ke, -2, f"e_{i}^2 + K_B.e_{i}")
    for j, b in enumerate(BASIS):
        it.require((pic_dot(b, b) - pic_dot(kb, b)) % 2 == 0,
                   f"K_B not characteristic on basis vector {j}")
    ctx.K_B = kb
    ctx.values["K_B"] = " ".join(str(x) for x in derived)
    ctx.values["K_B_squared"] = str(k2)


OPPOSITE_PAIRS_TEX = ((1, 6), (2, 5), (3, 4))  # TASK.md B02; surface.tex:41-42 (three opposite pairs)


def item_B02(ctx, it):
    # surface.tex:35-43: T_a = L_a + e_i + e_j ~ l; surface.tex:59: each point on three lines.
    classes = {}
    for a, pair in enumerate(LINES, 1):
        la = line_class(pair)
        ta = vadd(la, *[E_VEC[k] for k in POINTS if k in pair])
        it.equal(ta, L_VEC, f"class of T_{a} (surface.tex:39)")
        it.equal(pic_dot(la, la), -1, f"L_{a}^2")
        it.equal(pic_dot(ctx.K_B, la), -1, f"K_B.L_{a}")
        classes[a] = la
    for i in POINTS:
        count = sum(1 for pair in LINES if i in pair)
        it.equal(count, 3, f"number of joining lines through p_{i} (surface.tex:59)")
    opp = tuple(opposite_pairs())
    it.equal(len(opp), 3, "number of opposite pairs (surface.tex:42)")
    it.equal(opp, OPPOSITE_PAIRS_TEX, "opposite pairs")
    ctx.line_class = classes
    ctx.opposite = opp
    ctx.values["line_classes"] = " ".join(",".join(str(x) for x in classes[a]) for a in range(1, 7))
    ctx.values["opposite_pairs"] = " ".join(f"{a}-{b}" for a, b in opp)


# surface.tex:55 (each component meets the others in three points; fifteen nodes),
# surface.tex:96-99 (twelve e-L edges, three L-L edges, degree three).
NODES_TEX = 15
EL_NODES_TEX = 12
LL_NODES_TEX = 3
DEGREE_TEX = 3


def item_B03(ctx, it):
    comps = components()
    cls = {}
    for comp in comps:
        cls[comp] = ctx.line_class[comp[1]] if comp[0] == "L" else E_VEC[comp[1]]
    edges = set()
    degree = {comp: 0 for comp in comps}
    el = ll = 0
    for x in range(len(comps)):
        for y in range(x + 1, len(comps)):
            c1, c2 = comps[x], comps[y]
            number = pic_dot(cls[c1], cls[c2])
            it.equal(number, incidence_meeting(c1, c2),
                     f"{comp_name(c1)}.{comp_name(c2)} vs incidence (surface.tex:48-53)")
            it.require(number in (0, 1), f"{comp_name(c1)}.{comp_name(c2)} = {number} is not 0 or 1")
            if number == 1:
                edges.add(frozenset((c1, c2)))
                degree[c1] += 1
                degree[c2] += 1
                if c1[0] == "L" and c2[0] == "L":
                    ll += 1
                elif c1[0] != c2[0]:
                    el += 1
    for comp in comps:
        row = sum(pic_dot(cls[comp], cls[other]) for other in comps if other != comp)
        it.equal(row, DEGREE_TEX, f"sum of intersection numbers of {comp_name(comp)} with the others")
        it.equal(degree[comp], DEGREE_TEX, f"number of components meeting {comp_name(comp)}")
    it.equal(len(comps), 10, "number of components (surface.tex:54)")
    it.equal(len(edges), NODES_TEX, "number of nodes")
    it.equal(el, EL_NODES_TEX, "number of e-L nodes")
    it.equal(ll, LL_NODES_TEX, "number of L-L nodes")
    ctx.comp_class = cls
    ctx.meet_graph = edges
    common = set(degree.values())
    deg_token = str(common.pop()) if len(common) == 1 else None
    if deg_token is None:
        it.fail("components do not all have the same degree")
        return
    ctx.values["incidence"] = f"{len(comps)} {len(edges)} {el} {ll} {deg_token}"


# Hand transcription of the TikZ figure, surface.tex:65-102.
FIGURE_COORDINATES = (           # surface.tex:69-78 (\coordinate names)
    "outerone", "outertwo", "outerthree", "outerfour", "outerfive",
    "innerone", "innertwo", "innerthree", "innerfour", "innerfive",
)
FIGURE_PATHS = (                 # surface.tex:79-83 (\draw commands): (vertices, closed by --cycle)
    (("outerone", "outertwo", "outerthree", "outerfour", "outerfive"), True),     # line 79
    (("outerone", "innerone"), False),                                            # line 80
    (("outertwo", "innertwo"), False),                                            # line 80
    (("outerthree", "innerthree"), False),                                        # line 81
    (("outerfour", "innerfour"), False),                                          # line 81
    (("outerfive", "innerfive"), False),                                          # line 82
    (("innerone", "innerthree", "innerfive", "innertwo", "innerfour"), True),     # line 83
)
FIGURE_LABELS = (                # surface.tex:84-93 (\node labels); ("L", (i, j)) is L_{ij}
    ("outerone", ("e", 1)),          # line 84  $e_1$
    ("outertwo", ("L", (1, 2))),     # line 85  $L_{12}$
    ("outerthree", ("e", 2)),        # line 86  $e_2$
    ("outerfour", ("L", (2, 3))),    # line 87  $L_{23}$
    ("outerfive", ("L", (1, 4))),    # line 88  $L_{14}$
    ("innerone", ("L", (1, 3))),     # line 89  $L_{13}$
    ("innertwo", ("L", (3, 4))),     # line 90  $L_{34}$
    ("innerthree", ("L", (2, 4))),   # line 91  $L_{24}$
    ("innerfour", ("e", 3)),         # line 92  $e_3$
    ("innerfive", ("e", 4)),         # line 93  $e_4$
)


def item_B04(ctx, it):
    it.equal(len(set(FIGURE_COORDINATES)), 10, "number of distinct figure coordinates")
    labeled = [name for name, _ in FIGURE_LABELS]
    it.equal(sorted(labeled), sorted(FIGURE_COORDINATES), "each coordinate carries exactly one label")
    vertex = {}
    for name, label in FIGURE_LABELS:
        if label[0] == "e":
            vertex[name] = ("e", label[1])
        else:
            pair = tuple(sorted(label[1]))
            if pair not in LINES:
                it.fail(f"label L_{label[1]} is not a joining line")
                continue
            vertex[name] = ("L", LINES.index(pair) + 1)
    it.equal(sorted(vertex.values()), sorted(components()), "labels are the ten components")
    segments = []
    for path, closed in FIGURE_PATHS:
        for k in range(len(path) - 1):
            segments.append((path[k], path[k + 1]))
        if closed:
            segments.append((path[-1], path[0]))
    drawn = set()
    for a, b in segments:
        if a not in vertex or b not in vertex:
            it.fail(f"segment {a}--{b} uses an unlabeled coordinate")
            continue
        it.require(a != b, f"loop at {a}")
        edge = frozenset((vertex[a], vertex[b]))
        it.require(edge not in drawn, f"edge {a}--{b} drawn twice")
        drawn.add(edge)
    it.equal(len(segments), NODES_TEX, "number of drawn segments (surface.tex:97)")
    missing = ctx.meet_graph - drawn
    extra = drawn - ctx.meet_graph
    it.require(not missing and not extra,
               f"drawn graph differs from the meeting graph: missing "
               f"{sorted(sorted(comp_name(c) for c in e) for e in missing)}, extra "
               f"{sorted(sorted(comp_name(c) for c in e) for e in extra)}")
    for comp in set(vertex.values()):
        deg = sum(1 for e in drawn if comp in e)
        it.equal(deg, DEGREE_TEX, f"degree of {comp_name(comp)} in the figure (surface.tex:99)")
    ctx.values["figure"] = f"{len(set(vertex.values()))} {len(drawn)}"


def item_B05(ctx, it):
    pts = point_coordinates()
    # surface.tex:27-28: no three of p_1..p_4 collinear.
    for triple in itertools.combinations(POINTS, 3):
        d = det3(*(pts[i] for i in triple))
        it.require(d != 0, f"p{triple[0]}, p{triple[1]}, p{triple[2]} are collinear (determinant 0)")
    forms = line_forms(pts)
    for a, pair in enumerate(LINES, 1):
        zeros = {k for k in POINTS if dot3(forms[a], pts[k]) == 0}
        it.require(any(forms[a]), f"line {a} has the zero form")
        it.equal(zeros, set(pair), f"points of p1..p4 on line {a}")
    # Lines through each p_i are pairwise non-proportional; lines with a common
    # endpoint meet only there (surface.tex:50).
    point_prims = {k: primitive(pts[k]) for k in POINTS}
    for i in POINTS:
        through = [a for a, pair in enumerate(LINES, 1) if i in pair]
        for a, b in itertools.combinations(through, 2):
            meet = primitive(cross(forms[a], forms[b]))
            if meet is None:
                it.fail(f"lines {a} and {b} through p{i} are proportional")
                continue
            it.equal(meet, point_prims[i], f"meeting point of lines {a} and {b}")
    # surface.tex:50-54: opposite pairs meet away from p1..p4, in three distinct points.
    diag = []
    for a, b in opposite_pairs():
        meet = primitive(cross(forms[a], forms[b]))
        if meet is None:
            it.fail(f"opposite lines {a} and {b} coincide")
            continue
        for k in POINTS:
            it.require(meet != point_prims[k], f"opposite lines {a}, {b} meet at p{k}")
        diag.append(meet)
    it.equal(len(set(diag)), 3, "number of distinct opposite-pair points")
    # surface.tex:287-289: no point lies on all six lines (the 6 x 3 form matrix has rank 3).
    it.equal(rank_exact([forms[a] for a in range(1, 7)]), 3, "rank of the 6 x 3 matrix of line forms")
    ctx.diagonal_points = diag
    ctx.values["diagonal_points"] = " ".join(",".join(str(x) for x in p) for p in diag)


DELTA_TEX = (6, -2, -2, -2, -2)   # surface.tex:61  Delta ~ 6l - 2 sum e_i = -2 K_B


def item_B06(ctx, it):
    comps = branch_components()
    it.equal(len(comps), 10, "number of components of Delta (surface.tex:46, 54)")
    classes = [ctx.line_class[c[1]] if c[0] == "L" else E_VEC[c[1]] for c in comps]
    delta = vadd(*classes)
    it.equal(delta, DELTA_TEX, "class of Delta (surface.tex:61)")
    it.equal(delta, vscale(-2, ctx.K_B), "Delta vs -2 K_B (surface.tex:61)")
    ctx.Delta_class = delta
    ctx.values["Delta"] = ",".join(str(x) for x in delta)


# ---------------------------------------------------------------------------
# K items: the Kummer cover.
# ---------------------------------------------------------------------------


def item_K01(ctx, it):
    # surface.tex:136-147: valuations of r_b = l_b/l_6 along L_a, a = 1..5.
    matrix = [list(valuation_vector(("L", a), LINES)) for a in range(1, 6)]
    identity = [[1 if a == b else 0 for b in range(5)] for a in range(5)]
    it.equal(matrix, identity, "valuation matrix along L_1..L_5 (surface.tex:140)")
    det = det_exact(matrix)
    it.require(abs(det) == 1, f"valuation determinant {det} is not a unit modulo every prime")
    # Independent radicands modulo n-th powers for every prime n: rank 5, so [K':K] = n^5.
    rank = rank_exact(matrix) if abs(det) == 1 else None
    if rank is None:
        return
    degree = N_ ** rank
    poly_equal(it, degree, D_, "deg pi (surface.tex:118)")
    # Local model (surface.tex:120-130): at a point where s components meet, the s exponent
    # columns have rank s modulo every prime, leaving 5 - s radicands that split.
    reps = {0: [[]],
            1: [[valuation_vector(c, LINES)] for c in components()],
            2: [[valuation_vector(c1, LINES), valuation_vector(c2, LINES)]
                for c1, c2 in nodes_from_incidence()]}
    strata = {}
    for s in (0, 1, 2):
        ranks = set()
        for cols in reps[s]:
            if len(cols) == 0:
                ranks.add(0)
            elif len(cols) == 1:
                ranks.add(1 if list_gcd(cols[0]) == 1 else None)
            else:
                ranks.add(2 if minors_gcd(cols[0], cols[1]) == 1 else None)
        if ranks != {s}:
            it.fail(f"exponent columns at s = {s} do not have rank {s} modulo every prime: {ranks}")
            continue
        sheets = N_ ** (5 - s)                       # n^(5-s) copies (surface.tex:122)
        local_degree = N_ ** s                       # (t_1^n, ..., t_s^n, ...) has degree n^s
        poly_equal(it, sheets * local_degree, degree, f"sheets x local degree at s = {s}")
        poly_equal(it, sheets, D_ * T_ ** s, f"reduced inverse image degree d/n^{s} (surface.tex:249)")
        strata[s] = D_ * T_ ** s
    it.equal(len(reps[2]), NODES_TEX, "number of nodes")
    ctx.degree = degree
    ctx.stratum_degree = strata
    token = degree.token_n()
    if token is None:
        it.fail("degree is not a polynomial in n")
        return
    ctx.values["degree"] = token


def paper_valuation_vector(comp, numbering):
    """The paper's prediction (surface.tex:155-163): epsilon_a along L_a, w_i = sum_{a in I_i} epsilon_a."""
    number_of = {pair: k + 1 for k, pair in enumerate(numbering)}

    def eps(a):
        if a == 6:
            return (-1,) * 5
        return tuple(1 if b == a else 0 for b in range(1, 6))

    if comp[0] == "L":
        return eps(number_of[LINES[comp[1] - 1]])
    incident = [number_of[pair] for pair in numbering if comp[1] in pair]
    return vadd(*[eps(a) for a in incident])


def item_K02(ctx, it):
    nodes = nodes_from_incidence()
    it.equal(len(nodes), NODES_TEX, "number of nodes")
    count = 0
    largest = 0
    standard_e = None
    for numbering in itertools.permutations(LINES):
        count += 1
        vec = {}
        for comp in components():
            computed = valuation_vector(comp, numbering)
            predicted = paper_valuation_vector(comp, numbering)
            if computed != predicted:
                it.fail(f"numbering {numbering}: valuation along {comp_name(comp)} {computed} "
                        f"!= paper's vector {predicted}")
            if list_gcd(computed) != 1:
                it.fail(f"numbering {numbering}: vector along {comp_name(comp)} has entry gcd "
                        f"{list_gcd(computed)}")
            vec[comp] = computed
        for c1, c2 in nodes:
            g = minors_gcd(vec[c1], vec[c2])
            largest = max(largest, g)
            if g != 1:
                it.fail(f"numbering {numbering}: node {comp_name(c1)} x {comp_name(c2)} has minor gcd {g}")
        if numbering == LINES:
            standard_e = [vec[("e", i)] for i in POINTS]
    it.equal(count, 720, "number of numberings")
    it.equal(largest, 1, "largest 2 x 2 minor gcd at a node")
    if standard_e is None:
        it.fail("standard numbering not visited")
        return
    ctx.values["valuations_e"] = " ".join(",".join(str(x) for x in v) for v in standard_e)
    ctx.values["independence"] = f"{count} {len(nodes)} {largest}"


# ---------------------------------------------------------------------------
# C items: Chern numbers of X.
# ---------------------------------------------------------------------------


def ramification_coefficient():
    """Coefficient of Delta in K_X (surface.tex:231): 1 - 1/n; the full-ramification control uses 1."""
    if control_is("full-ramification"):
        return LPoly.lift(1)
    return 1 - T_


def item_C01(ctx, it):
    # surface.tex:228-233: K_X ~_Q pi^*(K_B + (1 - 1/n) Delta) ~_Q (1 - 2/n) pi^*(-K_B).
    c = ramification_coefficient()
    kb = tuple(LPoly.lift(x) for x in ctx.K_B)
    kx = tuple(kb[j] + c * ctx.Delta_class[j] for j in range(5))
    minus_kb = vneg(kb)
    j0 = next(j for j in range(5) if not minus_kb[j].is_zero())
    mult = kx[j0].div_term(minus_kb[j0])
    it.require(all(kx[j] == mult * minus_kb[j] for j in range(5)),
               "K_B + c Delta is not proportional to -K_B")
    target = 1 - 2 * T_                                   # surface.tex:232
    poly_equal(it, mult, target, "K_X multiplier (surface.tex:232)")
    it.equal(kx, tuple(target * x for x in minus_kb), "K_B + (1 - 1/n) Delta vs (1 - 2/n)(-K_B)")
    ctx.KX_class = kx
    ctx.KX_multiplier = mult
    token = mult.token_t()
    if token is None:
        it.fail("K_X multiplier is not a polynomial in t")
        return
    ctx.values["K_X_multiplier"] = token


def item_C02(ctx, it):
    # surface.tex:234-237: K_X^2 = d (K_B + (1 - 1/n) Delta)^2 = 5 d (1 - 2/n)^2.
    k2_over_d = pic_dot(ctx.KX_class, ctx.KX_class)
    target = 5 * (1 - 2 * T_) ** 2                         # surface.tex:236
    poly_equal(it, k2_over_d, target, "K_X^2 / d (surface.tex:236)")
    ctx.K2_over_d = k2_over_d
    ctx.K2 = D_ * k2_over_d
    token = k2_over_d.token_t()
    if token is None:
        it.fail("K_X^2/d is not a polynomial in t")
        return
    ctx.values["K_X_squared_over_d"] = token


E_P2 = 3            # premise: e(P^2) = 3 (surface.tex:241)
E_B_TEX = 7         # surface.tex:241  3 + 4 = 7
E_ONE_BRANCH_TEX = -10   # surface.tex:243  10(2 - 3) = -10
E_COMPLEMENT_TEX = 2     # surface.tex:246  7 - (-10) - 15 = 2


def item_C03(ctx, it):
    e_b = E_P2 + len(POINTS)          # each point blowup replaces a point by a P^1
    it.equal(e_b, E_B_TEX, "e(B) (surface.tex:241)")
    comps = branch_components()
    comp_set = set(comps)
    edges = [e for e in ctx.meet_graph if e <= comp_set]
    one_branch = 0
    for comp in comps:
        cls = ctx.comp_class[comp]
        e_c = -(pic_dot(cls, cls) + pic_dot(ctx.K_B, cls))   # adjunction: e = 2 - 2g = -(C^2 + K.C)
        nodes_on = sum(1 for e in edges if comp in e)
        it.equal(e_c, 2, f"e({comp_name(comp)}) (rational component)")
        it.equal(nodes_on, DEGREE_TEX, f"nodes on {comp_name(comp)} (surface.tex:242)")
        one_branch += e_c - nodes_on
    it.equal(one_branch, E_ONE_BRANCH_TEX, "e_c of the one-branch stratum (surface.tex:243)")
    it.equal(len(edges), NODES_TEX, "number of nodes (surface.tex:243-244)")
    complement = e_b - one_branch - len(edges)
    it.equal(complement, E_COMPLEMENT_TEX, "e_c(B minus Delta) (surface.tex:246)")
    ctx.e_B = e_b
    ctx.euler_strata = {0: complement, 1: one_branch, 2: len(edges)}
    ctx.values["euler"] = f"{e_b} {one_branch} {len(edges)} {complement}"


def item_C04(ctx, it):
    # surface.tex:248-255: c_2(X) = e_c(X) = sum_s (degree over the s-stratum) e_c(stratum).
    degrees = dict(ctx.stratum_degree)
    if control_is("stratum-degree"):
        degrees[2] = degrees[1]
    c2 = LPoly()
    for s in (0, 1, 2):
        c2 = c2 + degrees[s] * ctx.euler_strata[s]
    c2_over_d = c2.div_term(D_)
    target = 2 - 10 * T_ + 15 * T_ ** 2                    # surface.tex:254
    poly_equal(it, c2_over_d, target, "c_2(X) / d (surface.tex:254)")
    ctx.c2 = c2
    ctx.c2_over_d = c2_over_d
    token = c2_over_d.token_t()
    if token is None:
        it.fail("c_2/d is not a polynomial in t")
        return
    ctx.values["c2_over_d"] = token


def item_C05(ctx, it):
    # surface.tex:256-260: K_X^2 - 2 c_2(X) = d (1 - 10/n^2).
    gap_over_d = ctx.K2_over_d - 2 * ctx.c2_over_d
    target = 1 - 10 * T_ ** 2                              # surface.tex:259
    poly_equal(it, gap_over_d, target, "(K_X^2 - 2 c_2)/d (surface.tex:259)")
    ctx.gap_over_d = gap_over_d
    ctx.gap = D_ * gap_over_d
    token = gap_over_d.token_t()
    if token is None:
        it.fail("gap/d is not a polynomial in t")
        return
    ctx.values["gap_over_d"] = token


# ---------------------------------------------------------------------------
# H items: the polarization.
# ---------------------------------------------------------------------------


def f_add(*sums):
    out = {}
    for s in sums:
        for comp, v in s.items():
            out[comp] = LPoly.lift(out.get(comp, 0)) + v
    return {c: v for c, v in out.items() if not LPoly.lift(v).is_zero()}


def f_scale(c, s):
    out = {comp: LPoly.lift(c) * v for comp, v in s.items()}
    return {k: v for k, v in out.items() if not v.is_zero()}


def f_equal(s1, s2):
    diff = f_add(s1, f_scale(-1, s2))
    return not diff


def f_class(ctx, s):
    total = (LPoly(),) * 5
    for comp, v in s.items():
        cls = ctx.line_class[comp[1]] if comp[0] == "L" else E_VEC[comp[1]]
        total = vadd(total, vscale(LPoly.lift(v), cls))
    return total


def f_unit(comp):
    return {comp: LPoly.lift(1)}


def total_transform(a):
    """T_a as a formal sum: the strict transform plus each exceptional curve over a point of line a."""
    return f_add(f_unit(("L", a)), *[f_unit(("e", k)) for k in POINTS if k in LINES[a - 1]])


def item_H01(ctx, it):
    zero_class = (LPoly(),) * 5
    t6 = total_transform(6)
    big_j = f_scale(T_, t6)                                   # J = (1/n) pi^* T_6 (surface.tex:273)
    big_e = f_add(*[f_scale(T_, f_unit(("e", i))) for i in POINTS])   # E = F_1 + ... + F_4
    for a, (i, j) in enumerate(LINES, 1):
        ta = total_transform(a)
        ja = f_scale(T_, ta)
        ra = f_scale(T_, f_unit(("L", a)))
        fi = f_scale(T_, f_unit(("e", i)))
        fj = f_scale(T_, f_unit(("e", j)))
        it.require(f_equal(ja, f_add(ra, fi, fj)), f"J_{a} != R_{a} + F_{i} + F_{j} (surface.tex:278)")
        diff = f_class(ctx, f_add(ta, f_scale(-1, t6)))
        it.equal(diff, zero_class, f"class of T_{a} - T_6 (surface.tex:282-284)")
    for a, b in ctx.opposite:
        lhs = f_add(f_scale(T_, total_transform(a)), f_scale(T_, total_transform(b)))
        rhs = f_add(f_scale(T_, f_unit(("L", a))), f_scale(T_, f_unit(("L", b))), big_e)
        it.require(f_equal(lhs, rhs), f"J_{a} + J_{b} != R_{a} + R_{b} + E (surface.tex:297)")
    big_h = f_add(f_scale(3, big_j), f_scale(-1, big_e))      # H = 3J - E (surface.tex:307)
    n_h = f_scale(N_, big_h)
    expected_nh = f_add(f_scale(3, t6), *[f_scale(-1, f_unit(("e", i))) for i in POINTS])
    it.require(f_equal(n_h, expected_nh), "n H != 3 T_6 - (e_1 + ... + e_4) as formal sums")
    nh_class = f_class(ctx, n_h)
    target = (3, -1, -1, -1, -1)                              # surface.tex:327  3l - sum e_i
    it.equal(nh_class, target, "class of n H (surface.tex:327)")
    it.equal(nh_class, vneg(ctx.K_B), "class of n H vs -K_B (surface.tex:327)")
    ctx.nH_class = nh_class
    ctx.H_class = vscale(T_, nh_class)


def item_H02(ctx, it):
    for i in POINTS:
        off = sum(1 for pair in LINES if i not in pair)
        it.equal(off, 3, f"number of lines missing p{i}")
        # surface.tex:289-290: the total transform of a line missing p_i is disjoint from e_i.
        for a, pair in enumerate(LINES, 1):
            if i in pair:
                continue
            for comp, _ in total_transform(a).items():
                cls = ctx.line_class[comp[1]] if comp[0] == "L" else E_VEC[comp[1]]
                it.equal(pic_dot(cls, E_VEC[i]), 0, f"{comp_name(comp)}.e_{i} for line {a} missing p{i}")
    for (a, b), (c, d) in itertools.combinations(ctx.opposite, 2):
        s1 = vadd(ctx.line_class[a], ctx.line_class[b])
        s2 = vadd(ctx.line_class[c], ctx.line_class[d])
        it.equal(pic_dot(s1, s2), 0, f"(L_{a} + L_{b}).(L_{c} + L_{d}) (surface.tex:301-304)")
        for x in (a, b):
            for y in (c, d):
                shared = len(set(LINES[x - 1]) & set(LINES[y - 1]))
                it.equal(shared, 1, f"common endpoints of lines {x} and {y} (surface.tex:303)")


def item_H03(ctx, it):
    conic = (2, -1, -1, -1, -1)                    # surface.tex:311  2l - sum e_i
    for a, b in ctx.opposite:
        it.equal(vadd(ctx.line_class[a], ctx.line_class[b]), conic,
                 f"class of L_{a} + L_{b} (surface.tex:312-314)")
    for j in POINTS:
        it.equal(pic_dot(conic, E_VEC[j]), 1, f"(2l - sum e).e_{j} (surface.tex:317)")
        it.equal(pic_dot(L_VEC, E_VEC[j]), 0, f"l.e_{j}")
    minus_kb = vneg(ctx.K_B)
    it.equal(minus_kb, vadd(L_VEC, conic), "-K_B = l + (2l - sum e) (surface.tex:320)")
    it.equal(pic_dot(minus_kb, minus_kb), 5, "(-K_B)^2 (surface.tex:322)")
    for comp in components():
        cls = ctx.line_class[comp[1]] if comp[0] == "L" else E_VEC[comp[1]]
        it.equal(pic_dot(minus_kb, cls), 1, f"(-K_B).{comp_name(comp)}")


def item_H04(ctx, it):
    # surface.tex:331-337 and 12-18: H^2 = 5d/n^2 = 5n^3, K_X^2 - 2c_2 = n^3(n^2 - 10).
    h2 = D_ * pic_dot(ctx.H_class, ctx.H_class)
    poly_equal(it, h2, 5 * D_ * T_ ** 2, "H^2 vs 5d/n^2 (surface.tex:266, 333)")
    poly_equal(it, h2, 5 * N_ ** 3, "H^2 vs 5n^3 (surface.tex:16)")
    poly_equal(it, ctx.gap, N_ ** 3 * (N_ ** 2 - 10), "K_X^2 - 2c_2 vs n^3(n^2 - 10) (surface.tex:16)")
    ctx.H2 = h2
    t1 = h2.token_n()
    t2 = ctx.gap.token_n()
    if t1 is None or t2 is None:
        it.fail("H^2 or the gap is not a polynomial in n")
        return
    ctx.values["H_squared"] = t1
    ctx.values["gap"] = t2


# ---------------------------------------------------------------------------
# P items: the numbers at n = 7.
# ---------------------------------------------------------------------------

PRINTED_N = 7            # paper.tex:634  "with n = 7"
H2_N7_TEX = 1715         # paper.tex:636  H^2 = 5 * 7^3 = 1715
GAP_FACTOR_TEX = 39      # paper.tex:637  39 * 7^3
GAP_N7_TEX = 13377       # paper.tex:637  = 13377
SIX_H2_N7_TEX = 10290    # paper.tex:637  10290 = 6 H^2


def item_P01(ctx, it):
    # Internal arithmetic of the printed line.
    it.equal(5 * PRINTED_N ** 3, H2_N7_TEX, "printed 5 * 7^3")
    it.equal(GAP_FACTOR_TEX * PRINTED_N ** 3, GAP_N7_TEX, "printed 39 * 7^3")
    it.equal(6 * H2_N7_TEX, SIX_H2_N7_TEX, "printed 6 * 1715")
    it.require(GAP_N7_TEX > SIX_H2_N7_TEX, "printed 13377 > 10290")
    # Our formulas evaluated at n = 7.
    n = evaluation_n()
    h2 = ctx.H2.evaluate(n)
    k2 = ctx.K2.evaluate(n)
    c2 = ctx.c2.evaluate(n)
    gap = ctx.gap.evaluate(n)
    six = 6 * h2
    it.equal(k2 - 2 * c2, gap, "K_X^2 - 2 c_2 consistency")
    it.equal(h2, H2_N7_TEX, f"H^2 at n = {n}")
    it.equal(gap, GAP_N7_TEX, f"K_X^2 - 2c_2 at n = {n}")
    it.equal(gap / Fraction(n) ** 3, GAP_FACTOR_TEX, f"(K_X^2 - 2c_2)/n^3 at n = {n}")
    it.equal(n ** 2 - 10, GAP_FACTOR_TEX, f"n^2 - 10 at n = {n}")
    it.equal(six, SIX_H2_N7_TEX, f"6 H^2 at n = {n}")
    it.require(gap > six, f"K_X^2 - 2c_2 > 6H^2 fails at n = {n}")
    vals = [h2, k2, c2, gap, six]
    ctx.values["n7"] = " ".join(fmt_q(v) for v in vals)


K_OVER_H_N7_TEX = 5      # paper.tex:162-163  K_X equiv 5H for the exponent-seven polarization


def item_P02(ctx, it):
    kx = ctx.KX_class
    h = ctx.H_class
    j0 = next(j for j in range(5) if not h[j].is_zero())
    ratio = kx[j0].div_term(h[j0])
    it.require(all(kx[j] == ratio * h[j] for j in range(5)), "K_X is not proportional to H")
    diff = tuple(kx[j] - (N_ - 2) * h[j] for j in range(5))
    it.require(all(x.is_zero() for x in diff), "K_X - (n - 2) H is not 0")
    poly_equal(it, ratio, N_ - 2, "K_X / H")
    n = evaluation_n()
    it.equal(ratio.evaluate(n), K_OVER_H_N7_TEX, f"K_X / H at n = {n} (paper.tex:163)")
    token = ratio.token_n()
    if token is None:
        it.fail("K_X/H is not a polynomial in n")
        return
    ctx.values["K_over_H"] = f"{token} {fmt_q(ratio.evaluate(n))}"


# ---------------------------------------------------------------------------
# O items: the obstruction (paper.tex sections 4 to 6).
# ---------------------------------------------------------------------------

IDEAL_POINT_V_TEX = -2   # TASK.md O01 (paper.tex:464 "need not be nonnegative")


def item_O01(ctx, it):
    # paper.tex:457-465.
    for size in range(1, 7):
        a = [V(f"a{i}") for i in range(1, size + 1)]
        ch = Chow(0, {}, 0)
        for ai in a:
            ch = ch + p2_exp(ai)                     # ch(O(a_i)) = exp(a_i h)
        c1 = ch.divisor("h")
        ch2 = ch.p
        it.equal(ch.r, MPoly.const(size), f"rank, N = {size}")
        it.equal(c1, sum(a, MPoly.const(0)), f"c_1 = sum a_i, N = {size}")
        it.equal(ch2, sum((x * x for x in a), MPoly.const(0)) * HALF, f"ch_2 = sum a_i^2/2, N = {size}")
        inv = Fraction(1, size)
        v = ch2 * (2 * inv) - (c1 * inv) ** 2
        mean = c1 * inv
        variance = sum(((x - mean) ** 2 for x in a), MPoly.const(0)) * inv
        it.equal(v, variance, f"v(F) vs population variance, N = {size}")
    # Twisting by O(b): derive ch(F(b)) = ch(F) exp(b h) and compare with TASK.md's formulas.
    big_n, b, c1, ch2 = V("N"), V("b"), V("c1"), V("ch2")
    twisted = chow_mul(Chow(big_n, {"h": c1}, ch2), p2_exp(b), P2_GRAM)
    it.equal(twisted.r, big_n, "rank after twist")
    it.equal(twisted.divisor("h"), c1 + big_n * b, "c_1 after twist")
    it.equal(twisted.p, ch2 + b * c1 + big_n * b * b * HALF, "ch_2 after twist")
    before = RatFunc(2 * ch2) / big_n - (RatFunc(c1) / big_n) ** 2
    after = RatFunc(2 * twisted.p) / twisted.r - (RatFunc(twisted.divisor("h")) / twisted.r) ** 2
    it.equal(after, before, "v unchanged by twisting (paper.tex:465)")
    it.equal(2 * big_n * twisted.p - twisted.divisor("h") ** 2, 2 * big_n * ch2 - c1 ** 2,
             "N^2 v unchanged by twisting")
    # Ideal sheaf of a point: ch(I_p) = ch(O) - ch(O_p) = 1 - [pt].
    ideal = Chow(1, {"h": 0}, 0) - Chow(0, {}, 1)
    rank = ideal.r.evaluate({})
    v_ideal = 2 * ideal.p.evaluate({}) / rank - (ideal.divisor("h").evaluate({}) / rank) ** 2
    it.equal((rank, ideal.divisor("h").evaluate({}), ideal.p.evaluate({})), (1, 0, -1),
             "rank, c_1, ch_2 of the ideal sheaf of a point")
    it.equal(v_ideal, IDEAL_POINT_V_TEX, "v of the ideal sheaf of a point")
    it.require(v_ideal < 0, "v of the ideal sheaf of a point is not negative (paper.tex:464)")
    ctx.values["ideal_point_v"] = fmt_q(v_ideal)


def item_O02(ctx, it):
    # paper.tex:493-522.
    big_n = V("N")
    for layers in range(1, 7):
        ch = Chow(big_n, {}, 0)
        for j in range(layers):
            q = Chow(V(f"n{j}"), {"h": V(f"c{j}")}, V(f"k{j}"))
            q1 = chow_mul(q, p2_exp(1), P2_GRAM)        # ch(Q_j(1)) = ch(Q_j)(1 + h + h^2/2)
            ch = ch + q1 - q
        it.equal(ch.r, big_n, f"rank of F, J = {layers}")
        it.equal(ch.divisor("h"), sum((V(f"n{j}") for j in range(layers)), MPoly.const(0)),
                 f"c_1(F) = sum n_j, J = {layers} (paper.tex:512)")
        it.equal(2 * ch.p, sum((2 * V(f"c{j}") + V(f"n{j}") for j in range(layers)), MPoly.const(0)),
                 f"2 ch_2(F) = sum (2c_j + n_j), J = {layers} (paper.tex:513)")
        for j in range(layers):
            it.equal(ch.p.degree_in(f"k{j}"), 0, f"k_{j} cancels, J = {layers}")
    for layers in range(1, 9):
        n = [V(f"n{j}") for j in range(layers)]
        total = sum(n, MPoly.const(0))
        lhs = big_n * sum(((2 * j + 1) * n[j] for j in range(layers)), MPoly.const(0)) - total ** 2
        rhs = sum((n[j] * (big_n - n[j]) for j in range(layers)), MPoly.const(0))
        rhs = rhs + 2 * sum((n[j] * (big_n - n[l]) for j in range(layers) for l in range(j)), MPoly.const(0))
        it.equal(lhs, rhs, f"layer identity, J = {layers} (paper.tex:518-520)")
    cases = 0
    for size in range(1, 5):
        for layers in range(1, 4):
            for ns in itertools.product(range(size + 1), repeat=layers):
                for extra in itertools.product((0, 1), repeat=layers):
                    cs = [j * ns[j] + extra[j] for j in range(layers)]
                    c1 = sum(ns)
                    two_ch2 = sum(2 * cs[j] + ns[j] for j in range(layers))
                    lower = sum((2 * j + 1) * ns[j] for j in range(layers))
                    v = Fraction(two_ch2, size) - Fraction(c1, size) ** 2
                    cases += 1
                    if two_ch2 < lower:
                        it.fail(f"2ch_2 < sum (2j+1) n_j for N = {size}, n = {ns}, c = {cs}")
                    if v < 0:
                        it.fail(f"v(F) = {v} < 0 for N = {size}, n = {ns}, c = {cs}")
    it.require(cases > 0, "no exhaustive cases")
    ctx.o02_cases = cases


def item_O03(ctx, it):
    # paper.tex:380-381 and 419-441.
    g, b, x, y, h = V("g"), V("b"), V("x"), V("y"), V("h")
    gram = {("AG", "H"): x, ("AB", "H"): y, ("H", "H"): h,
            ("AG", "AG"): V("gGG"), ("AB", "AB"): V("gBB"), ("AB", "AG"): V("gBG")}
    ch_g = Chow(g, {"AG": 1}, V("chG"))
    ch_gh = chow_mul(ch_g, chow_exp({"H": 1}, gram), gram)       # ch(G(H)) = ch(G) exp(H)
    c1gh_h = chow_pair(ch_gh.d, {"H": MPoly.const(1)}, gram)
    it.equal(ch_gh.r, g, "rank of G(H)")
    it.equal(c1gh_h, x + g * h, "c_1(G(H)).H = c_1(G).H + rk(G) h")
    mu_g = RatFunc(x) / (g * h)
    mu_gh = RatFunc(c1gh_h) / (ch_gh.r * h)
    it.equal(mu_gh, mu_g + 1, "mu(G(H)) = mu(G) + 1 (paper.tex:381)")
    ch_b = Chow(b, {"AB": 1}, V("chB"))
    ch_p = ch_b + ch_g          # 0 -> B -> P -> G -> 0
    ch_e = ch_gh + ch_b         # 0 -> G(H) -> E'|_X -> B -> 0 (paper.tex:420)
    r = ch_p.r
    it.equal(ch_e.r, r, "rank of E'|_X equals rank of P (paper.tex:428)")
    mu_p = RatFunc(chow_pair(ch_p.d, {"H": MPoly.const(1)}, gram)) / (r * h)
    mu_e = RatFunc(chow_pair(ch_e.d, {"H": MPoly.const(1)}, gram)) / (ch_e.r * h)
    it.equal(mu_e, mu_p + RatFunc(g) / r, "mu(E'|_X) = mu(P) + rk(G)/r (paper.tex:437)")
    it.equal(mu_e - (mu_p + RatFunc(1) / r), RatFunc(g - 1) / r, "mu(E'|_X) - mu(P) - 1/r = (rk G - 1)/r")
    for gv in range(1, 6):
        for bv in range(0, 6):
            val = (RatFunc(g - 1) / r).evaluate({"g": gv, "b": bv})
            it.require(val >= 0, f"(rk G - 1)/r < 0 at rk G = {gv}, rk B = {bv}")


M_FORMULA_TEX = None  # built in item_O04: mu - k/(2h) - 3/2 (paper.tex:563-564)


def item_O04(ctx, it):
    # paper.tex:563-580.
    t, m, q = V("t"), V("m"), V("q")
    u, h, mu, k, s, chi, ch2 = V("u"), V("h"), V("mu"), V("k"), V("s"), V("chi"), V("ch2")
    big_r = u * h                                     # rank of f_*G is u h (paper.tex:571)
    td = todd_p2()
    derived_td = todd_p2_from_series()
    it.require(derived_td.r == td.r and derived_td.divisor("h") == td.divisor("h") and derived_td.p == td.p,
               f"td(P^2) used ({td.r!r}, {td.divisor('h')!r}, {td.p!r}) differs from x/(1-e^-x) cubed "
               f"({derived_td.r!r}, {derived_td.divisor('h')!r}, {derived_td.p!r})")
    ch_f = Chow(big_r, {"h": m * big_r}, q * big_r)
    chi_p2 = chow_mul(chow_mul(ch_f, p2_exp(t), P2_GRAM), td, P2_GRAM).p
    lhs_target = (RatFunc(t * t) * HALF + (Fraction(3, 2) + RatFunc(m)) * t
                  + 1 + RatFunc(m) * Fraction(3, 2) + q)                 # paper.tex:575
    it.equal(RatFunc(chi_p2) / big_r, lhs_target, "HRR on P^2 divided by R (paper.tex:575)")
    gram = x_gram()
    ch_g = Chow(u, {"A": 1}, ch2)
    td_x = Chow(1, {"K": -HALF}, chi)
    chi_x = chow_mul(chow_mul(ch_g, chow_exp({"H": t}, gram), gram), td_x, gram).p
    rhs_target = (RatFunc(t * t) * HALF + (RatFunc(mu) - RatFunc(k) / (2 * h)) * t
                  + RatFunc(chi) / h + RatFunc(ch2) / (u * h) - RatFunc(s) / (2 * u * h))   # paper.tex:576-578
    it.equal(RatFunc(chi_x) / (u * h), rhs_target, "Riemann-Roch on X divided by u h (paper.tex:576-578)")
    # Equate the linear coefficients and solve for m.
    lin_p2 = chi_p2.coeff("t", 1)
    if lin_p2.degree_in("m") > 1:
        it.fail("linear coefficient is not linear in m")
        return
    a_m = RatFunc(lin_p2.coeff("m", 1)) / big_r
    b_m = RatFunc(lin_p2.coeff("m", 0)) / big_r
    rhs_lin = RatFunc(chi_x.coeff("t", 1)) / (u * h)
    if a_m == 0:
        it.fail("linear coefficient does not involve m")
        return
    m_solved = (rhs_lin - b_m) / a_m
    m_target = RatFunc(mu) - RatFunc(k) / (2 * h) - Fraction(3, 2)        # paper.tex:563-564
    it.equal(m_solved, m_target, "m = mu - k/(2h) - 3/2 (paper.tex:563-564)")
    ctx.o_chi_p2 = chi_p2
    ctx.o_chi_x = chi_x
    ctx.o_big_r = big_r
    ctx.m_solved = m_solved


def item_O05(ctx, it):
    # paper.tex:580-586.
    u, h, mu, k, s, chi, ch2, m = V("u"), V("h"), V("mu"), V("k"), V("s"), V("chi"), V("ch2"), V("m")
    const_p2 = ctx.o_chi_p2.coeff("t", 0)
    if const_p2.degree_in("q") != 1:
        it.fail("constant coefficient is not linear in q")
        return
    a_q = RatFunc(const_p2.coeff("q", 1)) / ctx.o_big_r
    b_q = RatFunc(const_p2.coeff("q", 0)) / ctx.o_big_r
    rhs_const = RatFunc(ctx.o_chi_x.coeff("t", 0)) / (u * h)
    q_solved = ((rhs_const - b_q) / a_q).subs("m", ctx.m_solved)
    v_factor = 2 * q_solved - ctx.m_solved ** 2
    target = (Fraction(1, 4) + RatFunc(2 * chi) / h
              + (RatFunc(2 * ch2) / u - RatFunc(s) / u) / h
              - (RatFunc(mu) - RatFunc(k) / (2 * h)) ** 2)               # paper.tex:583-585
    it.equal(v_factor, target, "eq:RR-variance (paper.tex:583-585)")
    # Completing the square: -m^2 - 3m - 2 = 1/4 - (m + 3/2)^2.
    it.equal(RatFunc(-m * m - 3 * m - 2), Fraction(1, 4) - (RatFunc(m) + Fraction(3, 2)) ** 2,
             "completing the square")
    ctx.v_factor = v_factor


def item_O06(ctx, it):
    # paper.tex:588-601.
    u, h, mu, k, s, ch2 = V("u"), V("h"), V("mu"), V("k"), V("s"), V("ch2")
    g_aa, g_kk = V("gAA"), V("gKK")
    gram = x_gram()
    big_c = {"A": RatFunc(1) / u, "K": RatFunc(-HALF)}           # C = c_1(G)/u - K_X/2
    hdiv = {"H": RatFunc(1)}
    cc = rpair(big_c, big_c, gram)
    ch = rpair(big_c, hdiv, gram)
    it.equal(RatFunc(g_aa) / (u * u) - RatFunc(s) / u, cc - RatFunc(g_kk) / 4,
             "c_1^2/u^2 - c_1.K/u = C^2 - K^2/4")
    it.equal(RatFunc(mu) - RatFunc(k) / (2 * h), ch / h, "mu - k/(2h) = C.H/h")
    last_two = (RatFunc(2 * ch2) / u - RatFunc(s) / u) / h - (RatFunc(mu) - RatFunc(k) / (2 * h)) ** 2
    middle = (cc - RatFunc(g_kk) / 4) / h - ch ** 2 / (h * h)                  # paper.tex:598
    bound = -RatFunc(g_kk) / (4 * h)                                            # paper.tex:599
    bogomolov_defect = RatFunc(g_aa - 2 * u * ch2)       # >= 0 by Bogomolov (paper.tex:591)
    hodge_defect = ch ** 2 - cc * h                      # >= 0 by Hodge index (paper.tex:601)
    it.equal(middle - last_two, bogomolov_defect / (u * u * h),
             "middle - last two terms = (c_1^2 - 2u ch_2)/(u^2 h)")
    it.equal(bound - middle, hodge_defect / (h * h), "bound - middle = ((C.H)^2 - C^2 h)/h^2")
    ctx.last_two = last_two
    ctx.lt_bound = bound


def item_O07(ctx, it):
    # paper.tex:560 and 602.
    h, chi, g_kk, c2 = V("h"), V("chi"), V("gKK"), V("c2")
    bfac = ctx.v_factor - ctx.last_two + ctx.lt_bound
    it.equal(bfac, Fraction(1, 4) + RatFunc(2 * chi) / h - RatFunc(g_kk) / (4 * h),
             "1/4 + 2 chi/h - K^2/(4h)")
    lemma = bfac.subs("chi", RatFunc(g_kk + c2) / 12)               # Noether 12 chi = K^2 + c_2
    target = Fraction(1, 4) - RatFunc(g_kk - 2 * c2) / (12 * h)     # paper.tex:560
    it.equal(lemma, target, "lemma bound 1/4 - (K^2 - 2c_2)/(12h) (paper.tex:560)")
    ctx.lemma_bound = lemma


def item_O08(ctx, it):
    # paper.tex:609-615.
    for k in range(1, 7):
        ws = [V(f"w{i}") for i in range(1, k)]
        w = ws + [1 - sum(ws, MPoly.const(0))]
        m = [V(f"m{i}") for i in range(1, k + 1)]
        q = [V(f"q{i}") for i in range(1, k + 1)]
        mbar = sum((w[i] * m[i] for i in range(k)), MPoly.const(0))
        lhs = 2 * sum((w[i] * q[i] for i in range(k)), MPoly.const(0)) - mbar ** 2
        rhs = (sum((w[i] * (2 * q[i] - m[i] ** 2) for i in range(k)), MPoly.const(0))
               + sum((w[i] * (m[i] - mbar) ** 2 for i in range(k)), MPoly.const(0)))
        it.equal(lhs, rhs, f"mixture identity with weights, k = {k} (paper.tex:615)")
    h = V("h")
    for k in range(1, 7):
        u = [V(f"u{i}") for i in range(1, k + 1)]
        m = [V(f"m{i}") for i in range(1, k + 1)]
        q = [V(f"q{i}") for i in range(1, k + 1)]
        r = sum(u, MPoly.const(0))
        big_n = sum((ui * h for ui in u), MPoly.const(0))               # N = sum u_i h = r h
        c1 = sum((m[i] * u[i] * h for i in range(k)), MPoly.const(0))   # c_1(f_*G_i) = m_i u_i h
        ch2 = sum((q[i] * u[i] * h for i in range(k)), MPoly.const(0))  # ch_2(f_*G_i) = q_i u_i h
        it.equal(big_n, r * h, f"N = r h, k = {k} (paper.tex:611)")
        w = [RatFunc(ui) / r for ui in u]
        mbar = sum((w[i] * m[i] for i in range(k)), RatFunc(0))
        qbar = sum((w[i] * q[i] for i in range(k)), RatFunc(0))
        it.equal(RatFunc(c1) / big_n, mbar, f"normalized c_1 is the weighted average, k = {k}")
        it.equal(RatFunc(ch2) / big_n, qbar, f"normalized ch_2 is the weighted average, k = {k}")
        v_f = RatFunc(2 * ch2) / big_n - (RatFunc(c1) / big_n) ** 2
        rhs = (sum((w[i] * (2 * RatFunc(q[i]) - RatFunc(m[i]) ** 2) for i in range(k)), RatFunc(0))
               + sum((w[i] * (RatFunc(m[i]) - mbar) ** 2 for i in range(k)), RatFunc(0)))
        it.equal(v_f, rhs, f"mixture identity with ranks, k = {k} (paper.tex:615)")


VARIANCE_BOUND_TEX = Fraction(1, 4)   # paper.tex:619  "at most 1/4"


def interval_width():
    """Width of the slope interval in O09 (paper.tex:619): 1; the interval-two control uses 2."""
    return Fraction(2) if control_is("interval-two") else Fraction(1)


def weighted_variance(ws, xs):
    mean = sum(w * x for w, x in zip(ws, xs))
    return sum(w * (x - mean) ** 2 for w, x in zip(ws, xs))


def item_O09(ctx, it):
    # paper.tex:616-621.
    c = V("c")
    for k in range(1, 7):
        ws = [V(f"w{i}") for i in range(1, k)]
        w = ws + [1 - sum(ws, MPoly.const(0))]
        x = [V(f"x{i}") for i in range(1, k + 1)]
        xbar = sum((w[i] * x[i] for i in range(k)), MPoly.const(0))
        lhs = sum((w[i] * (x[i] - xbar) ** 2 for i in range(k)), MPoly.const(0))
        rhs = sum((w[i] * (x[i] - c) ** 2 for i in range(k)), MPoly.const(0)) - (xbar - c) ** 2
        it.equal(lhs, rhs, f"variance about c identity, k = {k}")
    a = Fraction(0)
    width = interval_width()
    mid = a + width / 2
    # (x - c)^2 is convex in x, so its maximum on [a, a + width] is at an endpoint.
    half_sq = max((a - mid) ** 2, (a + width - mid) ** 2)
    it.equal(half_sq, VARIANCE_BOUND_TEX, "squared distance to the midpoint bound (paper.tex:619-620)")
    grid = [a + width * Fraction(j, 4) for j in range(5)]
    best = None
    count = 0
    for k in range(1, 4):
        compositions = [comp for comp in itertools.product(range(5), repeat=k) if sum(comp) == 4]
        for comp in compositions:
            ws = [Fraction(j, 4) for j in comp]
            for xs in itertools.product(grid, repeat=k):
                var = weighted_variance(ws, xs)
                count += 1
                if best is None or var > best:
                    best = var
                if var > half_sq:
                    it.fail(f"weighted variance {var} exceeds the endpoint bound {half_sq}")
    it.equal(best, VARIANCE_BOUND_TEX, "maximum weighted variance on the grid")
    attained = weighted_variance([HALF, HALF], [a, a + width])
    it.equal(attained, VARIANCE_BOUND_TEX, "variance of two endpoints with weights 1/2")
    ctx.variance_max = best
    ctx.values["variance_bound"] = fmt_q(best)


OBSTRUCTION_CONSTANT_TEX = 6   # paper.tex:124  K_X^2 - 2c_2(X) <= 6 H^2


def item_O10(ctx, it):
    # paper.tex:622-626, 123-125, 195-199.
    h, c2, big_x = V("h"), V("c2"), V("X")
    total = ctx.lemma_bound + ctx.variance_max
    bound = total.subs("gKK", big_x + 2 * c2)          # X = K^2 - 2c_2
    target = HALF - RatFunc(big_x) / (12 * h)           # paper.tex:198, 624
    it.equal(bound, target, "v(F) <= 1/2 - (K^2 - 2c_2)/(12h)")
    env0 = {"X": 0, "h": 1, "c2": 0}
    env1 = {"X": 1, "h": 1, "c2": 0}
    alpha = bound.evaluate(env0)
    slope = bound.evaluate(env1) - alpha
    if slope == 0:
        it.fail("bound does not depend on X")
        return
    constant = -alpha / slope
    it.equal(constant, OBSTRUCTION_CONSTANT_TEX, "constant c in X <= c h (paper.tex:124)")
    it.equal(bound, RatFunc(alpha) * (RatFunc(constant * h) - big_x) / (constant * h),
             "bound = alpha (c h - X)/(c h)")
    it.require(alpha > 0 and constant > 0, "rearrangement needs alpha > 0 and c > 0")
    samples = 0
    for hv in (Fraction(1, 3), HALF, Fraction(1), Fraction(2), Fraction(7), Fraction(1715)):
        for num in range(-30, 91, 3):
            xv = Fraction(num, 3) * hv
            env = {"X": xv, "h": hv, "c2": 0}
            lhs_ok = bound.evaluate(env) >= 0
            rhs_ok = xv <= constant * hv
            samples += 1
            if lhs_ok != rhs_ok:
                it.fail(f"0 <= bound and X <= {constant} h disagree at X = {xv}, h = {hv}")
    ctx.values["obstruction_constant"] = fmt_q(constant)


# ---------------------------------------------------------------------------
# A items: added consistency checks.
# ---------------------------------------------------------------------------

CHI_O_B = 1   # premise: B is rational, chi(O_B) = 1


def item_A01(ctx, it):
    k2 = pic_dot(ctx.K_B, ctx.K_B)
    noether = 12 * CHI_O_B - k2
    it.equal(noether, 7, "12 chi(O_B) - K_B^2")
    it.equal(noether, ctx.e_B, "Noether's formula vs e(B) from C03")
    ctx.values["c2_B"] = str(noether)


def item_A02(ctx, it):
    pts = point_coordinates()
    forms = line_forms(pts)
    meets = set()
    for a, b in itertools.combinations(range(1, 7), 2):
        meet = primitive(cross(forms[a], forms[b]))
        if meet is None:
            it.fail(f"lines {a} and {b} coincide")
            continue
        meets.add(meet)
    mult = {pt: sum(1 for a in range(1, 7) if dot3(forms[a], pt) == 0) for pt in meets}
    triple = sorted(pt for pt, k in mult.items() if k == 3)
    double = sorted(pt for pt, k in mult.items() if k == 2)
    other = sorted(pt for pt, k in mult.items() if k not in (2, 3))
    it.equal(len(triple), 4, "number of triple points")
    it.equal(len(double), 3, "number of double points")
    it.equal(other, [], "points of other multiplicity")
    it.equal(set(triple), {primitive(pts[k]) for k in POINTS}, "triple points are p1..p4")
    it.equal(set(double), set(ctx.diagonal_points), "double points are the opposite-pair points")
    e_lines = 6 * 2 - sum(k - 1 for k in mult.values())
    it.equal(e_lines, 1, "e(union of the six lines)")
    e_complement = E_P2 - e_lines
    it.equal(e_complement, 2, "e(P^2 minus the lines)")
    it.equal(e_complement, ctx.euler_strata[0], "e(P^2 minus the lines) vs e_c(B minus Delta) of C03")
    ctx.values["complement_euler"] = f"{len(triple)} {len(double)} {e_lines} {e_complement}"


CHI_N7_TASK = 4802    # TASK.md A03
TAU_N7_TASK = 4459    # TASK.md A03


def item_A03(ctx, it):
    chi = (ctx.K2 + ctx.c2) * Fraction(1, 12)
    tau = (ctx.K2 - 2 * ctx.c2) * Fraction(1, 3)
    poly_equal(it, chi, N_ ** 3 * (7 * N_ ** 2 - 30 * N_ + 35) * Fraction(1, 12), "chi(O_X)")
    poly_equal(it, tau, N_ ** 3 * (N_ ** 2 - 10) * Fraction(1, 3), "tau")
    hk = D_ * pic_dot(ctx.H_class, ctx.KX_class)
    diff = ctx.H2 - hk
    poly_equal(it, diff, 5 * N_ ** 3 * (3 - N_), "H^2 - H.K_X")
    for n in range(3, 200, 2):
        if as_integer(chi.evaluate(n)) is None:
            it.fail(f"chi(O_X) is not an integer at n = {n}")
        if as_integer(tau.evaluate(n)) is None:
            it.fail(f"tau is not an integer at n = {n}")
        value = as_integer(diff.evaluate(n))
        if value is None or value % 2 != 0:
            it.fail(f"H^2 - H.K_X is not even at n = {n}")
    n = evaluation_n()
    it.equal(chi.evaluate(n), CHI_N7_TASK, f"chi(O_X) at n = {n}")
    it.equal(tau.evaluate(n), TAU_N7_TASK, f"tau at n = {n}")
    ctx.values["chi_tau_n7"] = f"{fmt_q(chi.evaluate(n))} {fmt_q(tau.evaluate(n))}"


def item_A04(ctx, it):
    my_over_d = 3 * ctx.c2_over_d - ctx.K2_over_d
    poly_equal(it, my_over_d, (1 - 5 * T_) ** 2, "(3c_2 - K_X^2)/d")
    my = D_ * my_over_d
    poly_equal(it, my, N_ ** 3 * (N_ - 5) ** 2, "3c_2 - K_X^2 = n^3 (n - 5)^2")
    poly_equal(it, ctx.K2, 5 * N_ ** 3 * (N_ - 2) ** 2, "K_X^2 = 5 n^3 (n - 2)^2")
    zeros = []
    for n in range(3, 200):
        value = my.evaluate(n)
        if value < 0:
            it.fail(f"3c_2 - K_X^2 < 0 at n = {n}")
        if value == 0:
            zeros.append(n)
        if not ctx.K2.evaluate(n) > 0:
            it.fail(f"K_X^2 <= 0 at n = {n}")
    it.equal(zeros, [5], "integers 3 <= n < 200 with 3c_2 = K_X^2")
    token = my_over_d.token_t()
    if token is None or len(zeros) != 1:
        it.fail("Miyaoka-Yau value not representable")
        return
    ctx.values["miyaoka_yau_over_d"] = f"{token} {zeros[0]}"


THRESHOLD_N7_TASK = 3087    # TASK.md A05  3087 = 9 * 7^3


def item_A05(ctx, it):
    thr = ctx.gap - 6 * ctx.H2
    poly_equal(it, thr, N_ ** 3 * (N_ ** 2 - 40), "K_X^2 - 2c_2 - 6H^2")
    positive = [n for n in range(3, 200) if thr.evaluate(n) > 0]
    it.equal(positive, list(range(7, 200)), "integers 3 <= n < 200 with K_X^2 - 2c_2 > 6H^2")
    if not positive:
        it.fail("no n with K_X^2 - 2c_2 > 6H^2")
        return
    least = positive[0]
    least_prime = next((n for n in positive if is_prime(n)), None)
    it.equal(least, PRINTED_N, "least such integer (paper.tex:634 uses n = 7)")
    it.equal(least_prime, PRINTED_N, "least such prime")
    it.equal(9 * PRINTED_N ** 3, THRESHOLD_N7_TASK, "printed 9 * 7^3")
    n = evaluation_n()
    it.equal(thr.evaluate(n), THRESHOLD_N7_TASK, f"K_X^2 - 2c_2 - 6H^2 at n = {n}")
    token = thr.token_n()
    if token is None:
        it.fail("threshold is not a polynomial in n")
        return
    ctx.values["threshold"] = f"{token} {least}"


# ---------------------------------------------------------------------------
# Driver.
# ---------------------------------------------------------------------------

ITEMS = (
    ("B01", item_B01, ()),
    ("B02", item_B02, ("B01",)),
    ("B03", item_B03, ("B01", "B02")),
    ("B04", item_B04, ("B03",)),
    ("B05", item_B05, ()),
    ("B06", item_B06, ("B01", "B02")),
    ("K01", item_K01, ()),
    ("K02", item_K02, ()),
    ("C01", item_C01, ("B01", "B02", "B06")),
    ("C02", item_C02, ("C01",)),
    ("C03", item_C03, ("B01", "B03")),
    ("C04", item_C04, ("K01", "C03")),
    ("C05", item_C05, ("C02", "C04")),
    ("H01", item_H01, ("B01", "B02")),
    ("H02", item_H02, ("B02",)),
    ("H03", item_H03, ("B01", "B02")),
    ("H04", item_H04, ("H01", "H03", "C05")),
    ("P01", item_P01, ("C02", "C04", "C05", "H04")),
    ("P02", item_P02, ("C01", "H01")),
    ("O01", item_O01, ()),
    ("O02", item_O02, ()),
    ("O03", item_O03, ()),
    ("O04", item_O04, ()),
    ("O05", item_O05, ("O04",)),
    ("O06", item_O06, ()),
    ("O07", item_O07, ("O05", "O06")),
    ("O08", item_O08, ()),
    ("O09", item_O09, ()),
    ("O10", item_O10, ("O05", "O06", "O07", "O08", "O09")),
    ("A01", item_A01, ("B01", "C03")),
    ("A02", item_A02, ("B05", "C03")),
    ("A03", item_A03, ("C01", "C02", "C04", "H01", "H04")),
    ("A04", item_A04, ("C02", "C04")),
    ("A05", item_A05, ("C05", "H04")),
)

VALUE_LINES = (
    ("K_B", "B01"),
    ("K_B_squared", "B01"),
    ("line_classes", "B02"),
    ("opposite_pairs", "B02"),
    ("incidence", "B03"),
    ("figure", "B04"),
    ("diagonal_points", "B05"),
    ("Delta", "B06"),
    ("degree", "K01"),
    ("valuations_e", "K02"),
    ("independence", "K02"),
    ("K_X_multiplier", "C01"),
    ("K_X_squared_over_d", "C02"),
    ("euler", "C03"),
    ("c2_over_d", "C04"),
    ("gap_over_d", "C05"),
    ("H_squared", "H04"),
    ("gap", "H04"),
    ("n7", "P01"),
    ("K_over_H", "P02"),
    ("ideal_point_v", "O01"),
    ("variance_bound", "O09"),
    ("obstruction_constant", "O10"),
    ("c2_B", "A01"),
    ("complement_euler", "A02"),
    ("chi_tau_n7", "A03"),
    ("miyaoka_yau_over_d", "A04"),
    ("threshold", "A05"),
)


def run_items():
    ctx = Context()
    items = []
    by_id = {}
    owned = {}
    for name, owner in VALUE_LINES:
        owned.setdefault(owner, []).append(name)
    for ident, func, prereqs in ITEMS:
        it = Item(ident, func, prereqs)
        items.append(it)
        by_id[ident] = it
        blocked = [p for p in prereqs if not by_id[p].holds]
        if blocked:
            it.skipped_by = blocked
            continue
        try:
            func(ctx, it)
        except Exception as exc:  # reported as an error, never as a mathematical rejection
            it.error = f"{type(exc).__name__}: {exc}"
            continue
        if it.holds:
            absent = [name for name in owned.get(ident, []) if not ctx.values.get(name)]
            if absent:
                it.error = f"values not produced: {', '.join(absent)}"
    return items, by_id, ctx


def summary_block(items, by_id, ctx):
    lines = ["family195 canonical summary v1", f"source_commit {SOURCE_COMMIT}"]
    for it in items:
        lines.append(f"{it.ident} {'holds' if it.holds else 'fails'}")
    for name, owner in VALUE_LINES:
        value = ctx.values.get(name) if by_id[owner].holds else None
        lines.append(f"value {name} {value if value else 'missing'}")
    lines.append("end")
    return lines


def diagnostics(items):
    out = []
    for it in items:
        if it.skipped_by is not None:
            out.append(f"# {it.ident} skipped: prerequisite {', '.join(it.skipped_by)} did not hold")
        if it.error is not None:
            out.append(f"# {it.ident} error (not a mathematical rejection): {' '.join(it.error.split())}")
        for msg in it.mismatches[:MAX_MESSAGES]:
            out.append(f"# {it.ident} mismatch: {msg}")
        if len(it.mismatches) > MAX_MESSAGES:
            out.append(f"# {it.ident} ... and {len(it.mismatches) - MAX_MESSAGES} more mismatches")
    return out


def parse_args(argv):
    if not argv:
        return None, None
    if len(argv) == 2 and argv[0] == "--negative-control":
        if argv[1] in CONTROL_TARGETS:
            return argv[1], None
        return None, f"unknown negative control {argv[1]!r}; known: {', '.join(CONTROL_TARGETS)}"
    if len(argv) == 1 and argv[0].startswith("--negative-control="):
        name = argv[0].split("=", 1)[1]
        if name in CONTROL_TARGETS:
            return name, None
        return None, f"unknown negative control {name!r}; known: {', '.join(CONTROL_TARGETS)}"
    return None, "usage: independent_check.py [--negative-control NAME]"


def main(argv):
    global CONTROL
    name, problem = parse_args(argv)
    if problem is not None:
        print(f"# error: {problem}")
        print("RESULT: fails")
        return 2
    CONTROL = name
    items, by_id, ctx = run_items()
    for line in diagnostics(items):
        print(line)
    block = summary_block(items, by_id, ctx)
    payload = "".join(line + "\n" for line in block).encode("utf-8")
    digest = hashlib.sha256(payload).hexdigest()
    for line in block:
        print(line)
    print(f"summary_sha256 = {digest}")
    print(f"# negative control: {CONTROL}")
    all_hold = all(it.holds for it in items)
    hash_ok = digest == PINNED_SUMMARY_SHA256
    if CONTROL is not None:
        target = by_id[CONTROL_TARGETS[CONTROL]]
        if target.rejected_by_mismatch:
            print(f"# intended rejection: {target.ident} fails")
            status = 1
        else:
            reason = ("skipped" if target.skipped_by is not None
                      else "error" if target.error is not None else "holds")
            print(f"# intended rejection: {target.ident} DID NOT FAIL ({reason})")
            status = 2
        if not hash_ok:
            print("# summary hash differs from PINNED_SUMMARY_SHA256 (expected under a control)")
        print("RESULT: fails")
        return status
    if not hash_ok:
        print(f"# summary hash differs from PINNED_SUMMARY_SHA256 = {PINNED_SUMMARY_SHA256}")
    if all_hold and hash_ok:
        print("RESULT: holds")
        return 0
    print("RESULT: fails")
    return 1


if __name__ == "__main__":
    try:
        code = main(sys.argv[1:])
    except Exception as exc:  # never a traceback
        print(f"# internal error: {type(exc).__name__}: {' '.join(str(exc).split())}")
        print("RESULT: fails")
        code = 2 if CONTROL is not None else 1
    sys.exit(code)

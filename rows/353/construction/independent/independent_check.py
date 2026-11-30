#!/usr/bin/env python3
"""Independent exact checker for family 353: the dimension-ten construction core.

Written only from ``main.tex`` (openai/math commit fd4aeeb, build/source/main.tex)
and ``TASK.md`` in this directory.  It is a second implementation: it does not
use sympy ``Function`` objects anywhere.

Run:
    uv run --no-project --python 3.13 --with sympy==1.14.0 python independent_check.py
    ... python independent_check.py --negative-control NAME

Methods (see NOTES.md):
  * Section 2 (R items): generic second-order Taylor polynomials of F and P with
    symbolic coefficients at the base point x = 0, t a symbol.  The square root
    u = sqrt(F^2 + t^2) is a symbol U with the derivation rule
    dU = (F dF + t dt)/U; after differentiation and evaluation at the base point,
    t = F0 (s^2 - 1)/(2 s), U = F0 (s^2 + 1)/(2 s) (s > 0) makes everything
    rational.  An arbitrary h enters through its 2-jet (h0, h1, h2) at zeta0.
  * Radial / autonomous items (Q, L, T, S): independent symbols for the state
    (r, F, y, P, Z = P'), a hand-written derivation X = d/dr, and a normaliser
    for sums of power products of positive symbols with symbolic exponents.
  * Box items (B, G, X): fractions.Fraction and a small dict-of-monomials
    polynomial class; inequalities by exact Bernstein coefficients on boxes;
    quadratic roots in exact Q(sqrt d) arithmetic.
No floating point is used anywhere, and no ``assert`` is used for verification.
"""

import hashlib
import sys
from fractions import Fraction
from itertools import product
from math import comb, gcd, isqrt

import sympy as sp
from sympy.polys.matrices import DomainMatrix

SOURCE_COMMIT = "fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb"
CONTROLS = ("k-m-plus-1", "gamma-inverse", "corner-perturbed", "d-bound-12", "m-eight")
ITEMS = (
    "R01", "R02", "R03", "R04", "R05", "R06", "R07", "R08", "R09", "R10",
    "Q01", "Q02", "Q03", "Q04", "L01", "L02",
    "T01", "T02", "T03", "T04", "T05", "T06", "S01",
    "B01", "B02", "B03", "B04", "B05", "B06",
    "G01", "G02", "G03", "G04", "G05", "X01",
)
SEC2_MS = (1, 2, 3)

# ---------------------------------------------------------------------------
# Constants as printed in main.tex (used only as comparison targets).
# ---------------------------------------------------------------------------
PRINTED_M, PRINTED_K, PRINTED_GAMMA = 9, 11, Fraction(12, 11)   # line 213
PRINTED_PS0 = Fraction(-11, 9)                                  # lines 227, 293
PRINTED_ALPHA = Fraction(9, 2)                                  # lines 98, 373
PRINTED_A_SING, PRINTED_B_SING = Fraction(9, 2), Fraction(7, 2)  # line 373
PRINTED_P_EXPONENT = Fraction(11, 12)                           # line 374
PRINTED_BETA = Fraction(-33, 2)                                 # line 375
PRINTED_C_SING, PRINTED_D_SING = Fraction(33, 2), Fraction(33, 7)  # line 375
PRINTED_C_BOUND = Fraction(33, 2)                               # lines 439, 447, 449
PRINTED_LOWER_FACE_D = Fraction(11)                             # line 403
PRINTED_N10_EXPONENT = Fraction(11, 12)                         # line 58
PRINTED_LOGBOUNDS = {                                           # lines 445-447
    "F": (Fraction(0), Fraction(9, 2)),     # F(r0) <= F <= F(r0) (R/r0)^(9/2)
    "y": (Fraction(0), Fraction(7, 2)),     # y(r0) <= y <= y(r0) (R/r0)^(7/2)
    "P": (Fraction(-33, 2), Fraction(0)),   # P(r0) (r0/R)^(33/2) <= P <= P(r0)
}


class Config:
    """The hypotheses that a negative control may mutate."""

    def __init__(self, control):
        self.control = control
        self.k_shift = 1 if control == "k-m-plus-1" else 2            # k = m + shift
        self.g_num, self.g_den = (2, 3) if control == "gamma-inverse" else (3, 2)
        self.m_fix = 8 if control == "m-eight" else 9
        d_hi = {"corner-perturbed": Fraction(34, 7), "d-bound-12": Fraction(12)}.get(
            control, Fraction(33, 7))
        self.lo = (Fraction(0), Fraction(0), Fraction(0))
        self.hi = (Fraction(9, 2), Fraction(7, 2), d_hi)
        self.a_star = self.hi

    def k_of(self, m):
        return m + self.k_shift

    def gamma_of(self, m):
        if isinstance(m, int):
            return Fraction(m + self.g_num, m + self.g_den)
        return (m + self.g_num) / (m + self.g_den)

    @property
    def k_fix(self):
        return self.k_of(self.m_fix)

    @property
    def gamma_fix(self):
        return self.gamma_of(self.m_fix)


def rat(x):
    """Fraction -> sympy Rational."""
    x = Fraction(x)
    return sp.Rational(x.numerator, x.denominator)


def frac(x):
    """int / Fraction / sympy Rational -> Fraction; raises if not rational."""
    if isinstance(x, (int, Fraction)):
        return Fraction(x)
    x = sp.sympify(x)
    if not x.is_Rational:
        raise ValueError("not rational")
    return Fraction(int(x.p), int(x.q))


def is_zero_rat(expr):
    return sp.cancel(sp.together(expr)) == 0


# ---------------------------------------------------------------------------
# Power-product normaliser for symbolic exponents (Q, L, T, R04, R05 items).
# ---------------------------------------------------------------------------
MS = sp.Symbol("m", positive=True)
GS = sp.Symbol("gamma", positive=True)
KS = sp.Symbol("k", positive=True)
NS = sp.Symbol("n", nonnegative=True)
EXP_GENS = (MS, GS, KS, NS)

r_, F_, y_, P_ = sp.symbols("r F y P", positive=True)
Z_ = sp.Symbol("Z", real=True)          # P' (sign not assumed)
yp_ = sp.Symbol("yp", positive=True)     # a free y'
Zp_ = sp.Symbol("Zp", real=True)         # a free P''
STATE_BASES = frozenset({r_, F_, y_, P_, Z_, yp_, Zp_})


def exp_key(e):
    e = sp.cancel(sp.together(e))
    if e == 0:
        return None
    if not e.free_symbols <= set(EXP_GENS):
        raise ValueError("unexpected symbol in exponent")
    num, den = sp.fraction(e)
    pn = sp.Poly(num, *EXP_GENS, domain=sp.QQ)
    pd = sp.Poly(den, *EXP_GENS, domain=sp.QQ)
    lc = pd.LC()
    pn, pd = pn.quo_ground(lc), pd.quo_ground(lc)
    return (tuple(sorted(pn.terms())), tuple(sorted(pd.terms())))


def split_monomial(term, bases):
    """term = coeff * prod b**e (b in bases).  Bases are positive symbols, or
    symbols carrying only integer exponents."""
    coeff = [sp.Integer(1)]
    exps = {}

    def acc(f, mult):
        if f in bases:
            exps[f] = exps.get(f, 0) + mult
            return
        if f.is_Pow:
            b, e = f.args
            if b in bases:
                exps[b] = exps.get(b, 0) + e * mult
                return
            if (b.is_Mul or b.is_Pow) and (b.free_symbols & bases):
                if b.is_Mul:
                    for g in b.args:
                        if g.is_number and not g.is_positive:
                            raise ValueError("non-positive factor under a power")
                        acc(g, e * mult)
                else:
                    acc(b, e * mult)
                return
        if f.is_Mul:
            for g in f.args:
                acc(g, mult)
            return
        if f.free_symbols & bases:
            raise ValueError("cannot split monomial")
        coeff[0] = coeff[0] * f ** mult

    acc(term, sp.Integer(1))
    return coeff[0], exps


def _terms(expr, bases):
    """Yield (coeff, exps) for the power-product terms of expr."""
    try:
        return [split_monomial(t, bases) for t in sp.Add.make_args(sp.expand(expr, force=True))]
    except ValueError:
        pass
    # Fallback: numerator / denominator, the denominator must be one power product.
    num, den = sp.fraction(sp.together(expr))
    dc, dexps = split_monomial(sp.factor_terms(den), bases)
    out = []
    for t in sp.Add.make_args(sp.expand(num, force=True)):
        c, exps = split_monomial(t, bases)
        for b, e in dexps.items():
            exps[b] = exps.get(b, 0) - e
        out.append((c / dc, exps))
    return out


def canon(expr, bases=STATE_BASES):
    """Canonical dict {exponent key: coefficient} of a sum of power products."""
    acc = {}
    for coeff, exps in _terms(expr, bases):
        key = []
        for b in sorted(exps, key=lambda q: q.name):
            ek = exp_key(exps[b])
            if ek is not None:
                if b in (Z_, Zp_) and not sp.cancel(exps[b]).is_integer:
                    raise ValueError("non-integer power of a signed symbol")
                key.append((b.name, ek))
        key = tuple(key)
        acc[key] = acc.get(key, 0) + coeff
    out = {}
    for key, c in acc.items():
        c = sp.cancel(sp.together(c))
        if c != 0:
            out[key] = c
    return out


def canon_zero(expr, bases=STATE_BASES):
    return not canon(expr, bases)


def positive_monomial(expr, bases):
    """True if expr is one power product of positive bases with a positive
    numeric coefficient."""
    terms = sp.Add.make_args(sp.expand(expr, force=True))
    if len(terms) != 1:
        return False
    coeff, exps = split_monomial(terms[0], bases)
    if any(not b.is_positive for b in exps):
        return False
    return bool(coeff.is_number and coeff.is_positive)


def X_der(e, yprime, zprime):
    """The derivation d/dr on functions of the state (r, F, y, P, Z)."""
    return (sp.diff(e, r_) + sp.diff(e, F_) * y_ + sp.diff(e, y_) * yprime
            + sp.diff(e, P_) * Z_ + sp.diff(e, Z_) * zprime)


def radial_field(m, g, k):
    """y' and Z' = P'' solved from eq. (radial)."""
    G = r_ ** (m - 1) * F_ * P_ ** (-g) * y_ ** (1 - m)
    Zp = -(m - 1) * G / y_ * Z_ - k * r_ ** (m - 1) * P_ ** (1 - g) * y_ ** (1 - m)
    return G, Zp


# Right-hand sides of Lemma autonomous (lines 350-352, 359), shared by T and B.
def rhs_A(A, B, C, m, g, k):
    return A * (1 + B - A)


def rhs_B(A, B, C, m, g, k):
    return B * (m + A + g * C - m * B)


def rhs_C(A, B, C, m, g, k):
    return C * (1 + C - (m - 1) * B) + k * A * B


def rhs_D(A, B, D, m, g, k):
    return (k - D) * A - (m - 1) * D + B * D * (1 + (1 - g) * D)


# ---------------------------------------------------------------------------
# Small exact polynomial class over Q (box items).
# ---------------------------------------------------------------------------
class QPoly:
    __slots__ = ("nv", "t")
    __hash__ = None

    def __init__(self, nv, terms=None):
        self.nv = nv
        acc = {}
        for e, c in (terms or {}).items():
            c = Fraction(c)
            if c:
                e = tuple(e)
                acc[e] = acc.get(e, Fraction(0)) + c
        self.t = {e: c for e, c in acc.items() if c}

    @staticmethod
    def const(nv, c):
        return QPoly(nv, {(0,) * nv: c})

    @staticmethod
    def var(nv, i):
        e = [0] * nv
        e[i] = 1
        return QPoly(nv, {tuple(e): 1})

    def _c(self, o):
        return o if isinstance(o, QPoly) else QPoly.const(self.nv, o)

    def __add__(self, o):
        o = self._c(o)
        d = dict(self.t)
        for e, c in o.t.items():
            d[e] = d.get(e, Fraction(0)) + c
        return QPoly(self.nv, d)

    __radd__ = __add__

    def __neg__(self):
        return QPoly(self.nv, {e: -c for e, c in self.t.items()})

    def __sub__(self, o):
        return self + (-self._c(o))

    def __rsub__(self, o):
        return self._c(o) - self

    def __mul__(self, o):
        o = self._c(o)
        d = {}
        for e1, c1 in self.t.items():
            for e2, c2 in o.t.items():
                e = tuple(a + b for a, b in zip(e1, e2))
                d[e] = d.get(e, Fraction(0)) + c1 * c2
        return QPoly(self.nv, d)

    __rmul__ = __mul__

    def __pow__(self, n):
        out = QPoly.const(self.nv, 1)
        for _ in range(n):
            out = out * self
        return out

    def __eq__(self, o):
        return self.t == self._c(o).t

    def is_zero(self):
        return not self.t

    def diff(self, i):
        d = {}
        for e, c in self.t.items():
            if e[i]:
                f = list(e)
                f[i] -= 1
                d[tuple(f)] = d.get(tuple(f), Fraction(0)) + c * e[i]
        return QPoly(self.nv, d)

    def subs(self, i, q):
        q = self._c(q)
        out = QPoly(self.nv)
        powers = {}
        for e, c in self.t.items():
            d = e[i]
            if d not in powers:
                powers[d] = q ** d
            f = list(e)
            f[i] = 0
            out = out + QPoly(self.nv, {tuple(f): c}) * powers[d]
        return out

    def evaluate(self, pt):
        total = Fraction(0)
        for e, c in self.t.items():
            term = c
            for xi, ei in zip(pt, e):
                if ei:
                    term *= Fraction(xi) ** ei
            total += term
        return total

    def degree(self, i):
        return max((e[i] for e in self.t), default=0)

    def total_degree(self):
        return max((sum(e) for e in self.t), default=0)

    def coeff(self, e):
        return self.t.get(tuple(e), Fraction(0))

    def coeffs_in(self, i):
        """{power of variable i: coefficient polynomial (variable i removed)}."""
        out = {}
        for e, c in self.t.items():
            f = list(e)
            f[i] = 0
            out.setdefault(e[i], {})[tuple(f)] = c
        return {d: QPoly(self.nv, t) for d, t in out.items()}


def unit(nv, i):
    e = [0] * nv
    e[i] = 1
    return tuple(e)


def bernstein_coefficients(p, lo, hi):
    nv = p.nv
    q = p
    for i in range(nv):
        q = q.subs(i, QPoly.const(nv, lo[i]) + QPoly.var(nv, i) * (hi[i] - lo[i]))
    degs = [q.degree(i) for i in range(nv)]
    coeffs = {}
    for I in product(*(range(d + 1) for d in degs)):
        b = Fraction(0)
        for J, a in q.t.items():
            if all(j <= ii for j, ii in zip(J, I)):
                w = Fraction(1)
                for j, ii, n in zip(J, I, degs):
                    w *= Fraction(comb(ii, j), comb(n, j))
                b += w * a
        coeffs[I] = b
    return degs, coeffs


def box_vertices(lo, hi):
    return product(*(((a,) if a == b else (a, b)) for a, b in zip(lo, hi)))


def certify_nonneg(p, lo, hi, depth=0, max_depth=10):
    """('proved', None): Bernstein coefficients >= 0 on every sub-box;
    ('refuted', vertex) with p(vertex) < 0; or ('unknown', None)."""
    for v in box_vertices(lo, hi):
        if p.evaluate(v) < 0:
            return ("refuted", v)
    _, coeffs = bernstein_coefficients(p, lo, hi)
    if min(coeffs.values()) >= 0:
        return ("proved", None)
    if depth >= max_depth:
        return ("unknown", None)
    i = max(range(len(lo)), key=lambda j: hi[j] - lo[j])
    mid = (lo[i] + hi[i]) / 2
    for a, b in ((lo[i], mid), (mid, hi[i])):
        lo2, hi2 = list(lo), list(hi)
        lo2[i], hi2[i] = a, b
        res = certify_nonneg(p, lo2, hi2, depth + 1, max_depth)
        if res[0] != "proved":
            return res
    return ("proved", None)


# Univariate polynomials over Q as coefficient lists (index = power).
def up_trim(a):
    a = [Fraction(c) for c in a]
    while a and a[-1] == 0:
        a.pop()
    return a


def up_add(a, b):
    n = max(len(a), len(b))
    return up_trim([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)])


def up_scale(a, c):
    return up_trim([c * x for x in a])


def up_sub(a, b):
    return up_add(a, up_scale(b, -1))


def up_mul(a, b):
    if not a or not b:
        return []
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return up_trim(out)


def up_divmod(a, b):
    a, b = up_trim(a), up_trim(b)
    if not b:
        raise ZeroDivisionError
    q = [Fraction(0)] * max(len(a) - len(b) + 1, 1)
    r = list(a)
    while len(r) >= len(b) and r:
        c = r[-1] / b[-1]
        k = len(r) - len(b)
        q[k] = c
        r = up_sub(r, up_mul([Fraction(0)] * k + [c], b))
    return up_trim(q), r


def up_gcd(a, b):
    a, b = up_trim(a), up_trim(b)
    while b:
        a, b = b, up_divmod(a, b)[1]
    return up_scale(a, 1 / a[-1]) if a else a


def up_eval(a, x):
    total = Fraction(0)
    for c in reversed(a):
        total = total * x + c
    return total


def up_str(a, var):
    if not a:
        return "0"
    parts = []
    for i in range(len(a) - 1, -1, -1):
        c = a[i]
        if c == 0:
            continue
        mon = "" if i == 0 else (var if i == 1 else f"{var}^{i}")
        mag = abs(c)
        if mon and mag == 1:
            body = mon
        elif mon:
            body = f"{mag}*{mon}"
        else:
            body = f"{mag}"
        sign = "-" if c < 0 else "+"
        parts.append((sign, body))
    s = ("-" if parts[0][0] == "-" else "") + parts[0][1]
    for sign, body in parts[1:]:
        s += f" {sign} {body}"
    return s


def ratfun_str(num, den, var):
    """Print num/den with coprime integer coefficients and positive leading
    denominator coefficient, e.g. (m^2 + 1)/8."""
    g = up_gcd(num, den) if num else [Fraction(1)]
    num, den = up_divmod(num, g)[0], up_divmod(den, g)[0]
    lcm_den = 1
    for cf in num + den:
        lcm_den = lcm_den * cf.denominator // gcd(lcm_den, cf.denominator)
    num, den = up_scale(num, lcm_den), up_scale(den, lcm_den)
    gg = 0
    for cf in num + den:
        gg = gcd(gg, abs(int(cf)))
    sgn = 1 if den[-1] > 0 else -1
    num, den = up_scale(num, Fraction(sgn, gg)), up_scale(den, Fraction(sgn, gg))
    if den == [Fraction(1)]:
        return up_str(num, var), num, den
    dtxt = up_str(den, var) if len(den) == 1 else f"({up_str(den, var)})"
    return f"({up_str(num, var)})/{dtxt}", num, den


def qpoly_to_up(p, i):
    """QPoly depending only on variable i -> univariate list."""
    out = {}
    for e, c in p.t.items():
        if any(x for j, x in enumerate(e) if j != i):
            raise ValueError("unexpected variable")
        out[e[i]] = c
    return up_trim([out.get(d, 0) for d in range(max(out, default=-1) + 1)])


def is_square_frac(x):
    x = Fraction(x)
    if x < 0:
        return False
    a, b = isqrt(x.numerator), isqrt(x.denominator)
    return a * a == x.numerator and b * b == x.denominator


class Surd:
    """Exact p + q*sqrt(d) with d > 0 rational and not a square (or q = 0)."""

    def __init__(self, p, q=0, d=1):
        self.p, self.q, self.d = Fraction(p), Fraction(q), Fraction(d)

    def _c(self, o):
        return o if isinstance(o, Surd) else Surd(o, 0, self.d)

    def __add__(self, o):
        o = self._c(o)
        return Surd(self.p + o.p, self.q + o.q, self.d)

    __radd__ = __add__

    def __mul__(self, o):
        o = self._c(o)
        return Surd(self.p * o.p + self.q * o.q * self.d, self.p * o.q + self.q * o.p, self.d)

    __rmul__ = __mul__

    def sign(self):
        def sg(x):
            return (x > 0) - (x < 0)
        if self.q == 0:
            return sg(self.p)
        a, b = sg(self.p), sg(self.q)
        if a == 0 or a == b:
            return b if a == 0 else a
        return a if self.p * self.p > self.q * self.q * self.d else b

    def rational(self):
        return self.p if self.q == 0 else None


def up_eval_surd(a, x):
    total = Surd(0, 0, x.d)
    for c in reversed(a):
        total = total * x + c
    return total


# ---------------------------------------------------------------------------
# Exact power products with rational exponents (S01).
# ---------------------------------------------------------------------------
def factor_int(n):
    out = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            out[d] = out.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


class PowProd:
    """coef * prod_p p**e_p * r**er, with 0 < e_p < 1 (canonical form)."""

    def __init__(self, coef, rad=None, er=0):
        self.coef = Fraction(coef)
        self.er = Fraction(er)
        self.rad = {}
        for p, e in (rad or {}).items():
            self._addrad(p, Fraction(e))

    def _addrad(self, p, e):
        e = self.rad.get(p, Fraction(0)) + e
        fl = e.numerator // e.denominator
        if fl:
            self.coef *= Fraction(p) ** fl
        e -= fl
        if e:
            self.rad[p] = e
        else:
            self.rad.pop(p, None)

    def __mul__(self, o):
        o = o if isinstance(o, PowProd) else PowProd(o)
        out = PowProd(self.coef * o.coef, self.rad, self.er + o.er)
        for p, e in o.rad.items():
            out._addrad(p, e)
        return out

    def pow(self, q):
        q = Fraction(q)
        if q.denominator == 1:
            out = PowProd(self.coef ** int(q), {}, self.er * q)
        else:
            if self.coef <= 0:
                raise ValueError("fractional power of a non-positive coefficient")
            out = PowProd(1, {}, self.er * q)
            for p, a in factor_int(self.coef.numerator).items():
                out._addrad(p, a * q)
            for p, a in factor_int(self.coef.denominator).items():
                out._addrad(p, -a * q)
        for p, e in self.rad.items():
            out._addrad(p, e * q)
        return out

    def __truediv__(self, o):
        o = o if isinstance(o, PowProd) else PowProd(o)
        return self * o.pow(-1)

    def deriv(self):
        return PowProd(self.coef * self.er, self.rad, self.er - 1)

    def key(self):
        return (self.coef, tuple(sorted(self.rad.items())), self.er)

    def __eq__(self, o):
        return self.key() == o.key()

    __hash__ = None

    def constant(self):
        return self.coef if (self.er == 0 and not self.rad) else None


# ---------------------------------------------------------------------------
# Formal Y-power series for h(zeta) = (1 + zeta^2)^a (R09, R10).
# ---------------------------------------------------------------------------
class YSeries:
    """sum_j c_j(z) Y**(a + j) with Y = 1 + z**2."""

    def __init__(self, a, z, terms):
        self.a, self.z = a, z
        self.terms = {}
        for j, c in terms.items():
            c = sp.expand(c)
            if c != 0:
                self.terms[j] = c

    def diff(self):
        out = {}
        for j, c in self.terms.items():
            out[j] = out.get(j, 0) + sp.diff(c, self.z)
            out[j - 1] = out.get(j - 1, 0) + c * (self.a + j) * 2 * self.z
        return YSeries(self.a, self.z, out)

    def shift(self, n):
        return YSeries(self.a, self.z, {j + n: c for j, c in self.terms.items()})

    def scale(self, p):
        return YSeries(self.a, self.z, {j: p * c for j, c in self.terms.items()})

    def __sub__(self, o):
        out = dict(self.terms)
        for j, c in o.terms.items():
            out[j] = out.get(j, 0) - c
        return YSeries(self.a, self.z, out)

    def normal_poly(self):
        """Polynomial N(z) with self = Y**(a + j0) * N(z), j0 = least index."""
        if not self.terms:
            return sp.Integer(0)
        j0 = min(self.terms)
        return sp.expand(sum(c * (1 + self.z ** 2) ** (j - j0) for j, c in self.terms.items()))

    def value(self, zval, sigma):
        """Evaluate with Y**(1/2) = sigma at z = zval (2a must be an integer)."""
        total = 0
        for j, c in self.terms.items():
            e = 2 * self.a + 2 * j
            if not sp.Integer(e) == e:
                raise ValueError("half-integer exponent expected")
            total += c.subs(self.z, zval) * sigma ** int(e)
        return total


# ---------------------------------------------------------------------------
# Exact linear algebra over a rational function field.
# ---------------------------------------------------------------------------
def kmat_adj_det(K, rows):
    """Adjugate (list of lists of K elements) and determinant of a square matrix
    of sympy rational functions, computed division-free in a polynomial ring."""
    n = len(rows)
    Mk = [[K.from_sympy(sp.cancel(e)) for e in row] for row in rows]
    M = DomainMatrix(Mk, (n, n), K)
    den, num = M.clear_denoms(convert=True)
    R = num.domain
    d = K.convert_from(den.element, den.domain)
    adj_r, det_r = num.adj_det()
    adj = [[K.convert_from(x, R) / d ** (n - 1) for x in row] for row in adj_r.to_list()]
    det = K.convert_from(det_r, R) / d ** n
    # Internal consistency: adj * M = det * I.
    for i in range(n):
        for j in range(n):
            s = K.zero
            for kk in range(n):
                s += adj[i][kk] * Mk[kk][j]
            if s != (det if i == j else K.zero):
                raise ArithmeticError("adjugate identity failed")
    return adj, det, Mk


# ---------------------------------------------------------------------------
# Section 2 context: generic 2-jets at the base point x = 0.
# ---------------------------------------------------------------------------
class Sec2:
    def __init__(self, m):
        self.m = m
        n1 = m + 1
        xs = list(sp.symbols(f"x1:{m + 1}", real=True))
        self.xs = xs
        self.tau = tau = sp.Symbol("tau", real=True)
        self.t = t = sp.Symbol("t", real=True)
        self.U = U = sp.Symbol("U", positive=True)
        self.s = s = sp.Symbol("s", positive=True)
        self.F0 = F0 = sp.Symbol("F0", positive=True)
        self.P0 = P0 = sp.Symbol("P0", positive=True)
        self.Fv = Fv = [sp.Symbol(f"F_{i + 1}", real=True) for i in range(m)]
        self.Pv = Pv = [sp.Symbol(f"P_{i + 1}", real=True) for i in range(m)]
        self.Fm = Fm = [[sp.Symbol(f"F_{min(i, j) + 1}{max(i, j) + 1}", real=True)
                         for j in range(m)] for i in range(m)]
        self.Pm = Pm = [[sp.Symbol(f"P_{min(i, j) + 1}{max(i, j) + 1}", real=True)
                         for j in range(m)] for i in range(m)]
        self.h = h0, h1, h2 = sp.symbols("h0 h1 h2", real=True)

        def taylor(c0, cv, cm):
            return (c0 + sum(cv[i] * xs[i] for i in range(m))
                    + sp.Rational(1, 2) * sum(cm[i][j] * xs[i] * xs[j]
                                              for i in range(m) for j in range(m)))

        self.Fp = Fp = taylor(F0, Fv, Fm)
        self.Pp = Pp = taylor(P0, Pv, Pm)
        self.coords = coords = xs + [tau]
        self.at0 = {c: 0 for c in coords}
        self.zeta0 = t / F0
        self.t_par = F0 * (s ** 2 - 1) / (2 * s)
        self.U_par = F0 * (s ** 2 + 1) / (2 * s)
        self.par = {t: self.t_par, U: self.U_par}
        self.zeta0_par = sp.cancel(self.zeta0.subs(self.par))
        self.sigma = sp.cancel(self.U_par / F0)   # sqrt(1 + zeta0^2)

        # Hessian of u by the derivation dU = (F dF + (t + tau) dtau)/U.
        def Du(e, a):
            if a < m:
                return sp.diff(e, xs[a]) + sp.diff(e, U) * Fp * sp.diff(Fp, xs[a]) / U
            return sp.diff(e, tau) + sp.diff(e, U) * (t + tau) / U

        grad = [Du(U, a) for a in range(n1)]
        self.Mu = [[sp.cancel(Du(grad[a], b).subs(self.at0)) for b in range(n1)]
                   for a in range(n1)]
        self.Mp = [[sp.cancel(e.subs(self.par)) for e in row] for row in self.Mu]

        # Hessian of zeta = (t + tau)/F and of w = P h(zeta) with h a 2-jet at zeta0.
        z = (t + tau) / Fp
        self.Zg = [sp.cancel(sp.diff(z, c).subs(self.at0)) for c in coords]
        self.Zh = [[sp.cancel(sp.diff(z, ca, cb).subs(self.at0)) for cb in coords]
                   for ca in coords]
        dz = z - self.zeta0
        w = Pp * (h0 + h1 * dz + h2 / 2 * dz ** 2)
        self.W = [[sp.cancel(sp.diff(w, ca, cb).subs(self.at0)) for cb in coords]
                  for ca in coords]
        self.Wp = [[sp.cancel(e.subs(t, self.t_par)) for e in row] for row in self.W]

        # Pointwise basis X_i = e_i + zeta F_i e_t, and e_t.
        self.Xv = [[sp.Integer(1) if a == i else sp.Integer(0) for a in range(m)]
                   + [self.zeta0 * Fv[i]] for i in range(m)]
        self.et = [sp.Integer(0)] * m + [sp.Integer(1)]

        sym = lambda mat: sorted({mat[i][j] for i in range(m) for j in range(m)}, key=str)
        gens = [s, F0] + Fv + sym(Fm) + [P0] + Pv + sym(Pm) + [h0, h1, h2]
        self.K = sp.QQ.frac_field(*gens)
        self._cache = {}

    def kel(self, e):
        return self.K.from_sympy(sp.cancel(e))

    def adj_det(self, name, rows):
        if name not in self._cache:
            self._cache[name] = kmat_adj_det(self.K, rows)
        return self._cache[name]


def bilinear(Mat, v, w):
    n = len(v)
    return sum(v[a] * Mat[a][b] * w[b] for a in range(n) for b in range(n))


# ---------------------------------------------------------------------------
# Radial Hessians (Q01) with the derivation d rho = x . dx / rho.
# ---------------------------------------------------------------------------
def stereo(taus):
    q = sum(tt ** 2 for tt in taus)
    return [2 * tt / (q + 1) for tt in taus] + [(q - 1) / (q + 1)]


def radial_hessian(m, nvec, jet, r):
    xs = list(sp.symbols(f"x1:{m + 1}", real=True))
    rho = sp.Symbol("rho", positive=True)
    g0, g1, g2 = jet
    g = g0 + g1 * (rho - r) + g2 / 2 * (rho - r) ** 2

    def D(e, i):
        return sp.diff(e, xs[i]) + sp.diff(e, rho) * xs[i] / rho

    grads = [D(g, i) for i in range(m)]
    pt = {xs[i]: r * nvec[i] for i in range(m)}
    pt[rho] = r
    return [[sp.cancel(D(grads[i], j).xreplace(pt)) for j in range(m)] for i in range(m)]


# ---------------------------------------------------------------------------
# Truncated power series in s (T06).
# ---------------------------------------------------------------------------
def ser_mul(a, b, N):
    c = [sp.Integer(0)] * (N + 1)
    for i, x in enumerate(a[:N + 1]):
        for j, y in enumerate(b[:N + 1 - i]):
            c[i + j] += x * y
    return [sp.expand(x) for x in c]


def ser_inv(a, N):
    if a[0] == 0:
        raise ZeroDivisionError
    b = [sp.Integer(0)] * (N + 1)
    b[0] = 1 / a[0]
    for n in range(1, N + 1):
        b[n] = sp.expand(-sum(a[i] * b[n - i] for i in range(1, n + 1) if i < len(a)) / a[0])
    return b


def ser_shift(a, k, N):
    return ([sp.Integer(0)] * k + list(a))[:N + 1]


def ser_pad(a, N):
    return (list(a) + [sp.Integer(0)] * (N + 1))[:N + 1]


# ---------------------------------------------------------------------------
# The checker.
# ---------------------------------------------------------------------------
class Checker:
    def __init__(self, cfg):
        self.cfg = cfg
        self.notes = []
        self.values = {}
        self._sec2 = {}
        self.q01_ok = {}
        self.l02_ok = {}
        self.C_max = None
        self.nv = 3

    def note(self, msg):
        self.notes.append(msg)

    def sec2(self, m):
        if m not in self._sec2:
            self._sec2[m] = Sec2(m)
        return self._sec2[m]

    def require(self, cond, msg):
        if not cond:
            self.note(msg)
        return bool(cond)

    # ------------------------------------------------------------- Section 2
    def item_R01(self):
        ok = True
        for m in SEC2_MS:
            c = self.sec2(m)
            v = [-c.zeta0 * c.Fv[i] for i in range(m)] + [sp.Integer(1)]
            for a in range(m + 1):
                for b in range(m + 1):
                    Hab = c.Fm[a][b] if (a < m and b < m) else 0
                    rhs = (c.F0 / c.U) * Hab + (c.F0 ** 2 / c.U ** 3) * v[a] * v[b]
                    if not is_zero_rat((c.Mu[a][b] - rhs).subs(c.par)):
                        ok = self.require(False, f"R01: m={m} entry ({a},{b}) differs")
        return ok

    def item_R02(self):
        ok = True
        for m in SEC2_MS:
            c = self.sec2(m)
            cols = c.Xv + [c.et]
            S = sp.Matrix(m + 1, m + 1, lambda a, b: cols[b][a].subs(c.par))
            ok &= self.require(sp.cancel(S.det()) == 1, f"R02: m={m} det S != 1")
            T = S.T * sp.Matrix(c.Mp) * S
            for a in range(m + 1):
                for b in range(m + 1):
                    if a < m and b < m:
                        target = (c.F0 / c.U) * c.Fm[a][b]
                    elif a == m and b == m:
                        target = c.F0 ** 2 / c.U ** 3
                    else:
                        target = 0
                    if not is_zero_rat(T[a, b] - sp.sympify(target).subs(c.par)):
                        ok = self.require(False, f"R02: m={m} block entry ({a},{b}) differs")
            # the block scalars F/u and F^2/u^3 are positive (ratios of polynomials in
            # s, F0 with nonnegative coefficients, s, F0 > 0), so D^2u > 0 when H > 0.
            for scal in (c.F0 / c.U_par, c.F0 ** 2 / c.U_par ** 3):
                num, den = sp.fraction(sp.cancel(scal))
                pos = all(cf >= 0 for part in (num, den)
                          for cf in sp.Poly(part, c.s, c.F0).coeffs()) and num != 0
                ok &= self.require(pos, f"R02: m={m} block scalar not positive")
        return ok

    def item_R03(self):
        ok = True
        for m in SEC2_MS:
            c = self.sec2(m)
            _, detM, _ = c.adj_det("M", c.Mp)
            _, detH, _ = c.adj_det("H", c.Fm)
            target = c.kel(c.F0 ** (m + 2) * c.U_par ** (-(m + 3))) * detH
            ok &= self.require(detM == target, f"R03: m={m} determinant identity fails")
        return ok

    def item_R04(self):
        m = MS
        g = self.cfg.gamma_of(m)
        Fs, Ps, dH = sp.symbols("F_r P_r detH", positive=True)
        bases = frozenset({Fs, Ps, dH})
        a = (m + 2) / (m + 3)                      # exponent printed at line 158
        ok = self.require(sp.cancel(1 / g - a) == 0, "R04: 1/gamma != (m+2)/(m+3)")
        # => : if det H = F P^-gamma then (F/det H)^a = P.
        ok &= self.require(canon_zero((Fs / (Fs * Ps ** (-g))) ** a - Ps, bases),
                           "R04: (F/detH)^((m+2)/(m+3)) != P under detH = F P^-gamma")
        # <= : if P = (F/det H)^a then F P^-gamma = det H.
        ok &= self.require(canon_zero(Fs * ((Fs / dH) ** a) ** (-g) - dH, bases),
                           "R04: F P^-gamma != detH under P = (F/detH)^((m+2)/(m+3))")
        # x -> x^gamma is a bijection of (0, oo): gamma > 0 for m >= 1.
        num, den = sp.fraction(sp.cancel(g))
        ok &= self.require(all(cf > 0 for cf in sp.Poly(num, m).all_coeffs())
                           and all(cf > 0 for cf in sp.Poly(den, m).all_coeffs()),
                           "R04: gamma not visibly positive for m >= 1")
        return ok

    def item_R05(self):
        m = MS
        g = self.cfg.gamma_of(m)
        k = self.cfg.k_of(m)
        Fs, Ps, dH, us, ts = sp.symbols("F_r P_r detH u_r t_r", positive=True)
        bases = frozenset({Fs, Ps, dH, us})
        ok = self.require(is_zero_rat(1 + (ts / Fs) ** 2 - (Fs ** 2 + ts ** 2) / Fs ** 2),
                          "R05: 1 + zeta^2 != u^2/F^2")
        detD2u = Fs ** (m + 2) * us ** (-(m + 3)) * (Fs * Ps ** (-g))   # eq. (det) + det H = F P^-g
        w = detD2u ** (-(m + 2) / (m + 3))
        h = (us ** 2 / Fs ** 2) ** (k / 2)                              # (1 + zeta^2)^(k/2), u/F > 0
        ok &= self.require(canon_zero(w - Ps * h, bases), "R05: w != P h(zeta)")
        n = m + 1
        ok &= self.require(sp.cancel(-(m + 2) / (m + 3) + (n + 1) / (n + 2)) == 0,
                           "R05: exponent mismatch with -(n+1)/(n+2)")
        return ok

    def item_R06(self):
        ok = True
        for m in SEC2_MS:
            c = self.sec2(m)
            for i in range(m):
                dz = sum(c.Zg[a] * c.Xv[i][a] for a in range(m + 1))
                ok &= self.require(is_zero_rat(dz), f"R06: m={m} dzeta(X_{i + 1}) != 0")
                for j in range(m):
                    val = bilinear(c.Zh, c.Xv[i], c.Xv[j])
                    ok &= self.require(is_zero_rat(val + c.zeta0 / c.F0 * c.Fm[i][j]),
                                       f"R06: m={m} D2zeta(X_{i + 1},X_{j + 1}) differs")
        return ok

    def item_R07(self):
        ok = True
        for m in SEC2_MS:
            c = self.sec2(m)
            h0, h1, h2 = c.h
            for i in range(m):
                for j in range(m):
                    val = bilinear(c.W, c.Xv[i], c.Xv[j])
                    target = h0 * c.Pm[i][j] - c.P0 / c.F0 * c.zeta0 * h1 * c.Fm[i][j]
                    ok &= self.require(is_zero_rat(val - target),
                                       f"R07: m={m} D2w(X_{i + 1},X_{j + 1}) differs")
            ok &= self.require(is_zero_rat(c.W[m][m] - c.P0 / c.F0 ** 2 * h2),
                               f"R07: m={m} w_tt differs")
        return ok

    def item_R08(self):
        ok = True
        for m in SEC2_MS:
            c = self.sec2(m)
            K = c.K
            h0, h1, h2 = c.h
            adjM, detM, _ = c.adj_det("M", c.Mp)
            adjH, detH, _ = c.adj_det("H", c.Fm)
            Wk = [[c.kel(e) for e in row] for row in c.Wp]
            Pk = [[c.kel(e) for e in row] for row in c.Pm]
            tr_adjM_W = sum((adjM[a][b] * Wk[b][a] for a in range(m + 1) for b in range(m + 1)),
                            K.zero)
            tr_adjH_P = sum((adjH[a][b] * Pk[b][a] for a in range(m) for b in range(m)), K.zero)
            lhs = c.kel(c.F0 / c.U_par) * tr_adjM_W / detM
            z0 = c.zeta0_par
            rhs = c.kel(h0) * tr_adjH_P / detH + c.kel(
                c.P0 / c.F0 * ((1 + z0 ** 2) * h2 - m * z0 * h1))
            ok &= self.require(lhs == rhs, f"R08: m={m} trace identity fails")
        return ok

    def item_R09(self):
        z = sp.Symbol("zeta", real=True)
        m, k = MS, KS
        h = YSeries(k / 2, z, {0: 1})
        h1 = h.diff()
        h2 = h1.diff()
        L = h2.shift(1) - h1.scale(m * z)                    # (1+z^2) h'' - m z h'
        target = YSeries(k / 2, z, {-1: k * (1 + (k - 1 - m) * z ** 2)})
        ok = self.require((L - target).normal_poly() == 0, "R09: first identity fails")
        Ls = L - h.scale(k)                                  # L - k h = Y^(k/2-1) E(z)
        E = Ls.normal_poly()
        ok &= self.require(min(Ls.terms, default=-1) == -1, "R09: unexpected normalisation of L - k h")
        # E(z) = k (k - m - 2) z^2 exactly, so E == 0 identically in z iff k = 0 or k = m + 2.
        ok &= self.require(sp.expand(E - k * (k - m - 2) * z ** 2) == 0,
                           "R09: L - k h is not k (k - m - 2) z^2 (1 + z^2)^(k/2 - 1)")
        kc = self.cfg.k_of(m)
        ok &= self.require(sp.expand(E.subs(k, kc)) == 0 and sp.simplify(kc) != 0,
                           "R09: (1+z^2)h''-m z h' != k h for the k used (k = m + 2 required)")
        return ok

    def item_R10(self):
        ok = True
        z = sp.Symbol("zeta", real=True)
        for m in SEC2_MS:
            c = self.sec2(m)
            K = c.K
            k = self.cfg.k_of(m)
            hs = YSeries(sp.Rational(k, 2), z, {0: 1})
            hd1 = hs.diff()
            hd2 = hd1.diff()
            z0, sig = c.zeta0_par, c.sigma
            ok &= self.require(is_zero_rat(1 + z0 ** 2 - sig ** 2), "R10: sigma^2 != 1 + zeta0^2")
            vals = [sp.cancel(hs.value(z0, sig)), sp.cancel(hd1.value(z0, sig)),
                    sp.cancel(hd2.value(z0, sig))]
            Wh = [[c.kel(e.subs(dict(zip(c.h, vals)))) for e in row] for row in c.Wp]
            adjM, detM, _ = c.adj_det("M", c.Mp)
            adjH, detH, _ = c.adj_det("H", c.Fm)
            Pk = [[c.kel(e) for e in row] for row in c.Pm]
            lhs = sum((adjM[a][b] * Wh[a][b] for a in range(m + 1) for b in range(m + 1)), K.zero)
            tr_HP = sum((adjH[a][b] * Pk[b][a] for a in range(m) for b in range(m)), K.zero) / detH
            rhs = detM * c.kel(c.U_par / c.F0) * c.kel(vals[0]) * (tr_HP + c.kel(k * c.P0 / c.F0))
            ok &= self.require(lhs == rhs, f"R10: m={m} sum U^ij w_ij identity fails")
            # Positivity of the factor det(D^2u) (u/F) h: (u/F) = sigma and h = sigma^k with
            # sigma = (s^2+1)/(2s) > 0; det(D^2u) > 0 by R03 when det H > 0.
            num, den = sp.fraction(sp.cancel(sig))
            ok &= self.require(all(cf >= 0 for cf in sp.Poly(num, c.s).all_coeffs())
                               and all(cf >= 0 for cf in sp.Poly(den, c.s).all_coeffs())
                               and is_zero_rat(vals[0] - sig ** k),
                               f"R10: m={m} positivity of the factor not established")
        ok &= self.require(Fraction(10 + 1, 10 + 2) == PRINTED_N10_EXPONENT,
                           "R10: (n+1)/(n+2) at n=10 is not 11/12")
        return ok

    # ------------------------------------------------------- radial reduction
    def item_Q01(self):
        ok = True
        y, yp, r, Z, Zp = sp.symbols("y yp r Z Zp", positive=True)
        lam = y / r
        for m in sorted(set(SEC2_MS + (self.cfg.m_fix,))):
            okm = True
            taus = list(sp.symbols(f"tau1:{m}", real=True)) if m >= 2 else []
            generic = []
            if m >= 2:
                generic.append(("generic", stereo(taus)))
            points = [("e1", [sp.Integer(1)] + [sp.Integer(0)] * (m - 1)),
                      ("pole", [sp.Integer(0)] * (m - 1) + [sp.Integer(1)])]
            if m == 1:
                points.append(("minus", [sp.Integer(-1)]))
            if m >= 2:
                points.append(("rational", stereo([sp.Rational(1, i + 2) for i in range(m - 1)])))
            symbolic_det = m <= 3
            for label, nvec in generic + points:
                okm &= is_zero_rat(sum(v ** 2 for v in nvec) - 1)
                HF = radial_hessian(m, nvec, (F_, y, yp), r)
                # spectral form: yp n n^T + (y/r)(I - n n^T)
                for i in range(m):
                    for j in range(m):
                        spec = yp * nvec[i] * nvec[j] + lam * ((1 if i == j else 0) - nvec[i] * nvec[j])
                        okm &= is_zero_rat(HF[i][j] - spec)
                # eigenvalue yp on x, y/r on x-perp (basis n_1 e_j - n_j e_1, or e_j for the pole)
                for i in range(m):
                    okm &= is_zero_rat(sum(HF[i][j] * nvec[j] for j in range(m)) - yp * nvec[i])
                perp = []
                for jj in range(m):
                    if label == "pole":
                        if jj < m - 1:
                            perp.append([sp.Integer(1) if a == jj else sp.Integer(0) for a in range(m)])
                    elif jj >= 1:
                        vv = [sp.Integer(0)] * m
                        vv[jj] = nvec[0]
                        vv[0] = -nvec[jj]
                        perp.append(vv)
                for vv in perp:
                    okm &= is_zero_rat(sum(vv[a] * nvec[a] for a in range(m)))
                    for i in range(m):
                        okm &= is_zero_rat(sum(HF[i][j] * vv[j] for j in range(m)) - lam * vv[i])
                if perp and label != "pole":
                    # v_j = n_1 e_j - n_j e_1 (j >= 2) are independent iff n_1 != 0
                    okm &= not is_zero_rat(nvec[0])
                if label == "generic" and not symbolic_det:
                    continue
                HP = radial_hessian(m, nvec, (P_, Z, Zp), r)
                gens = [y, yp, r, Z, Zp] + sorted(set().union(*[sp.sympify(v).free_symbols for v in nvec]) - {y, yp, r, Z, Zp}, key=str)
                K = sp.QQ.frac_field(*gens)
                adj, det, _ = kmat_adj_det(K, HF)
                okm &= (det == K.from_sympy(yp * lam ** (m - 1)))
                HPk = [[K.from_sympy(e) for e in row] for row in HP]
                tr = sum((adj[a][b] * HPk[b][a] for a in range(m) for b in range(m)), K.zero) / det
                okm &= (tr == K.from_sympy(Zp / yp + (m - 1) * Z / y))
            self.q01_ok[m] = okm
            ok &= self.require(okm, f"Q01: radial Hessian facts fail at m={m}")
        return ok

    def item_Q02(self):
        m, g, k = MS, GS, KS
        E1_red = yp_ * (y_ / r_) ** (m - 1) - F_ * P_ ** (-g)
        E2_red = Zp_ / yp_ + (m - 1) * Z_ / y_ + k * P_ / F_
        E1_rad = y_ ** (m - 1) * yp_ - r_ ** (m - 1) * F_ * P_ ** (-g)
        E2_rad = X_der(y_ ** (m - 1) * Z_, yp_, Zp_) + k * r_ ** (m - 1) * P_ ** (1 - g)
        ok = self.require(canon_zero(E1_rad - r_ ** (m - 1) * E1_red),
                          "Q02: first equations not proportional")
        ok &= self.require(canon_zero(E2_rad - (yp_ * y_ ** (m - 1) * E2_red - k * P_ / F_ * E1_rad)),
                           "Q02: second equations not equivalent modulo the first")
        ok &= self.require(positive_monomial(r_ ** (m - 1), STATE_BASES)
                           and positive_monomial(yp_ * y_ ** (m - 1), STATE_BASES),
                           "Q02: multipliers not positive")
        return ok

    def item_Q03(self):
        cfg = self.cfg
        ok = self.require(cfg.m_fix == PRINTED_M, f"Q03: m = {cfg.m_fix} != 9")
        ok &= self.require(Fraction(cfg.k_fix) == PRINTED_K, f"Q03: k = {cfg.k_fix} != 11")
        ok &= self.require(cfg.gamma_fix == PRINTED_GAMMA, f"Q03: gamma = {cfg.gamma_fix} != 12/11")
        return ok

    def item_Q04(self):
        cfg = self.cfg
        m, k, g = cfg.m_fix, cfg.k_fix, rat(cfg.gamma_fix)
        G, Zp = radial_field(sp.Integer(m), g, sp.Integer(k))
        G_pr = r_ ** 8 * F_ * P_ ** sp.Rational(-12, 11) / y_ ** 8              # line 309
        Zp_pr = -8 * G_pr / y_ * Z_ - 11 * r_ ** 8 * P_ ** sp.Rational(-1, 11) / y_ ** 8  # line 314
        ok = self.require(canon_zero(G - G_pr), "Q04: y' = G does not match eq. (radial)")
        ok &= self.require(canon_zero(Zp - Zp_pr), "Q04: Z' does not match eq. (radial)")
        return ok

    # ------------------------------------------------------------ local items
    # Averages of eq. (q) and eq. (j) as structured integrals: an integral is
    # (prefactor, variable, limits, kernel power of the variable, factors), where a
    # factor (name, argument, exponent) stands for name(argument)**exponent with
    # name in {"f", "p"} an arbitrary positive function of one variable.
    @staticmethod
    def l01_averages(m, g, k, mutate_first=False):
        v, s = sp.symbols("v s", positive=True)
        arg_f = s if mutate_first else v ** 2 * s
        first = (r_ ** m * m, v, 0, 1, m - 1, (("f", arg_f, 1), ("p", v ** 2 * s, -g)))   # r^m q^m
        second = (k * r_ ** m, v, 0, 1, m - 1, (("p", v ** 2 * s, 1 - g),))                # k r^m j
        return v, s, first, second

    @staticmethod
    def l01_targets(m, g, k):
        rho = sp.Symbol("rho", positive=True)
        Farg = rho ** 2 / 2                     # F(rho) = f(rho^2/2), P(rho) = p(rho^2/2)
        first = (m, rho, 0, r_, m - 1, (("f", Farg, 1), ("p", Farg, -g)))
        second = (k, rho, 0, r_, m - 1, (("p", Farg, 1 - g),))
        return rho, first, second

    @staticmethod
    def l01_substitute(integral, v, s, rho):
        """Change variables v = rho/r (r > 0) with s = r^2/2."""
        pre, var, lo, hi, power, factors = integral
        vexpr = rho / r_
        sub = {var: vexpr, s: r_ ** 2 / 2}
        jac = sp.diff(vexpr, rho)                          # dv/drho = 1/r > 0
        new_pre = pre * jac * vexpr ** power * rho ** (-power)   # must be free of rho
        new_lo, new_hi = r_ * lo, r_ * hi                  # rho = r v is increasing
        new_factors = tuple((nm, sp.cancel(arg.xreplace(sub)), e) for nm, arg, e in factors)
        return (new_pre, rho, new_lo, new_hi, power, new_factors), jac

    def l01_same(self, got, target, bases):
        pre, var, lo, hi, power, factors = got
        tpre, tvar, tlo, thi, tpower, tfactors = target
        if var != tvar or not is_zero_rat(lo - tlo) or not is_zero_rat(hi - thi):
            return False
        if any(name == var.name for key in canon(pre, bases) for name, _ in key):
            return False                                   # prefactor must not involve rho
        if not canon_zero(pre - tpre, bases):
            return False
        if exp_key(power) != exp_key(tpower) or len(factors) != len(tfactors):
            return False
        for (nm, arg, e), (tnm, targ, te) in zip(factors, tfactors):
            if nm != tnm or not is_zero_rat(arg - targ) or sp.cancel(e - te) != 0:
                return False
        return True

    @staticmethod
    def l01_poly_value(integral, fpoly, ppoly, sigma, m, upper):
        """Exact value of a structured integral for polynomial f, p and integer
        exponents: int_lo^hi var^power * prod factors d var, by the power rule."""
        pre, var, lo, hi, power, factors = integral
        integrand = sp.Integer(1)
        for nm, arg, e in factors:
            base = (fpoly if nm == "f" else ppoly).subs(sigma, arg)
            integrand *= base ** int(e)
        poly = sp.Poly(sp.expand(integrand), var)
        total = 0
        for (n,), c in poly.terms():
            # int_0^upper var^(power + n) d var = upper^(power + n + 1)/(power + n + 1)
            total += c * upper ** (power + n + 1) / (power + n + 1)
        return pre * total

    def item_L01(self):
        m, g, k = MS, GS, KS
        q, j = sp.symbols("q j", positive=True)
        rho_bases = STATE_BASES | {q, j}
        # eq. (fixed-point): f = 1 + int_0^s q, p = 1 - k int_0^s j q^(1-m), so (FTC)
        f_s = q
        p_s = -k * j * q ** (1 - m)
        # F(r) = f(r^2/2), P(r) = p(r^2/2): chain rule with d(r^2/2)/dr = r
        dsdr = sp.diff(r_ ** 2 / 2, r_)
        y = f_s * dsdr                                     # y = r q
        Pd = p_s * dsdr                                    # P' = -k r j q^(1-m)
        ok = self.require(canon_zero(y - r_ * q, rho_bases), "L01: y != r q")
        ok &= self.require(canon_zero(-y ** (m - 1) * Pd / (k * r_ ** m) - j, rho_bases),
                           "L01: j != -y^(m-1) P'/(k r^m) (line 234)")
        ok &= self.require(canon_zero(y / r_ - q, rho_bases), "L01: q != y/r (line 234)")

        # The two averages, carried through the substitution rho = r v.
        rho, t_first, t_second = self.l01_targets(m, g, k)
        bases = STATE_BASES | {rho, q, j}
        for mutate in (False, True):
            v, s, a_first, a_second = self.l01_averages(m, g, k, mutate_first=mutate)
            got1, jac = self.l01_substitute(a_first, v, s, rho)
            got2, _ = self.l01_substitute(a_second, v, s, rho)
            same1 = self.l01_same(got1, t_first, bases)
            same2 = self.l01_same(got2, t_second, bases)
            if not mutate:
                ok &= self.require(positive_monomial(jac, bases), "L01: rho = r v not increasing")
                ok &= self.require(same1, "L01: r^m q^m != m int_0^r rho^(m-1) F P^-gamma")
                ok &= self.require(same2, "L01: k r^m j != k int_0^r rho^(m-1) P^(1-gamma)")
            else:
                ok &= self.require(not same1, "L01: structural check accepts f(s) in place of f(v^2 s)")
        # Semantic cross-check: polynomial f, p, integer gamma in {-1, -2}, symbolic m.
        sig = sp.Symbol("sigma", real=True)
        a1, a2, b1, b2 = sp.symbols("a1 a2 b1 b2", real=True)
        fpoly = 1 + a1 * sig + a2 * sig ** 2
        ppoly = 1 + b1 * sig + b2 * sig ** 2
        for gv in (-1, -2):
            for mutate in (False, True):
                v, s, a_first, a_second = self.l01_averages(m, sp.Integer(gv), k, mutate_first=mutate)
                _, t1, t2 = self.l01_targets(m, sp.Integer(gv), k)
                sub_s = {s: r_ ** 2 / 2}
                lhs1 = self.l01_poly_value(a_first, fpoly, ppoly, sig, m, 1).xreplace(sub_s)
                lhs2 = self.l01_poly_value(a_second, fpoly, ppoly, sig, m, 1).xreplace(sub_s)
                rhs1 = self.l01_poly_value(t1, fpoly, ppoly, sig, m, r_)
                rhs2 = self.l01_poly_value(t2, fpoly, ppoly, sig, m, r_)
                eq1 = canon_zero(lhs1 - rhs1, bases)
                eq2 = canon_zero(lhs2 - rhs2, bases)
                if not mutate:
                    ok &= self.require(eq1 and eq2, f"L01: polynomial test of the averages fails (gamma={gv})")
                else:
                    ok &= self.require(not eq1, f"L01: polynomial test accepts f(s) in place of f(v^2 s) (gamma={gv})")

        # eq. (integral): y^m = r^m q^m = m I1 and y^(m-1) P' = -k r^m j = -k I2, where
        # I1 = int_0^r rho^(m-1) F P^-gamma and I2 = int_0^r rho^(m-1) P^(1-gamma).
        I1, I2 = sp.symbols("I1 I2", positive=True)
        ib = bases | {I1, I2}
        ok &= self.require(canon_zero(y ** m - r_ ** m * q ** m, ib), "L01: y^m != r^m q^m")
        ok &= self.require(canon_zero(y ** (m - 1) * Pd + k * r_ ** m * j, ib), "L01: y^(m-1) P' != -k r^m j")
        E1 = y_ ** m - m * I1                     # first integral equation, as a state function
        E2 = y_ ** (m - 1) * Z_ + k * I2          # second integral equation
        # d/dr with FTC: I1' = r^(m-1) F P^-gamma, I2' = r^(m-1) P^(1-gamma)
        def Xint(e):
            return (X_der(e, yp_, Zp_) + sp.diff(e, I1) * r_ ** (m - 1) * F_ * P_ ** (-g)
                    + sp.diff(e, I2) * r_ ** (m - 1) * P_ ** (1 - g))
        G, Zp_rad = radial_field(m, g, k)
        res1 = y_ ** (m - 1) * yp_ - r_ ** (m - 1) * F_ * P_ ** (-g)    # first equation of eq. (radial)
        ok &= self.require(canon_zero(Xint(E1) - m * res1, ib),
                           "L01: d/dr of the first integral equation is not m * (first radial equation)")
        # second: d/dr(y^(m-1) P') + k r^(m-1) P^(1-gamma) = 0, which with y' = G is
        # y^(m-1) (P'' - Z'_radial) = 0, Z'_radial = eq. (radial) solved for P''.
        ok &= self.require(canon_zero(Xint(E2).subs(yp_, G) - y_ ** (m - 1) * (Zp_ - Zp_rad), ib),
                           "L01: d/dr of the second integral equation is not the second radial equation")
        ok &= self.require(canon_zero(Xint(E2) - (X_der(y_ ** (m - 1) * Z_, yp_, Zp_)
                                                 + k * r_ ** (m - 1) * P_ ** (1 - g)), ib),
                           "L01: second integral equation derivative")
        return ok

    def item_L02(self):
        ok = True
        cfg = self.cfg
        for m in sorted(set(SEC2_MS + (cfg.m_fix,))):
            k = cfg.k_of(m)
            int_v = Fraction(1, m)                 # int_0^1 v^(m-1) dv  (f = p = 1 at s = 0)
            qm = m * int_v
            q0 = Fraction(1) if qm == 1 else None   # (m * 1/m)^(1/m) = 1
            j0 = int_v
            okm = q0 == 1 and j0 == Fraction(1, m)
            fs0 = q0
            ps0 = -k * j0 * q0 ** (1 - m)
            okm &= fs0 == 1 and ps0 == Fraction(-k, m)
            xs = list(sp.symbols(f"x1:{m + 1}", real=True))
            g0, g1, g2 = sp.symbols("g0 g1 g2", real=True)
            S = sum(x ** 2 for x in xs) / 2
            g = g0 + g1 * S + g2 / 2 * S ** 2
            at0 = {x: 0 for x in xs}
            for i in range(m):
                for jj in range(m):
                    okm &= sp.expand(sp.diff(g, xs[i], xs[jj]).subs(at0) - (g1 if i == jj else 0)) == 0
            self.l02_ok[m] = okm
            ok &= self.require(okm, f"L02: local values fail at m={m}")
            if m == cfg.m_fix:
                self.values["local"] = (q0, j0, fs0, ps0)
                ok &= self.require(ps0 == PRINTED_PS0, f"L02: p_s(0) = {ps0} != -11/9 (lines 227, 293)")
        return ok

    # --------------------------------------------------- Lemma autonomous
    def state_ratios(self, m, g):
        G, _ = radial_field(m, g, KS)
        A = r_ * y_ / F_
        B = r_ * G / y_
        C = -r_ * Z_ / P_
        return A, B, C, C / B

    def item_T01(self):
        m, g, k = MS, GS, KS
        A = r_ * y_ / F_
        B_def = r_ * yp_ / y_
        ok = self.require(positive_monomial(A, STATE_BASES) and positive_monomial(B_def, STATE_BASES),
                          "T01: A or B not a positive monomial")
        G, _ = radial_field(m, g, k)
        ok &= self.require(canon_zero(B_def.subs(yp_, G) - r_ ** m * F_ * P_ ** (-g) / y_ ** m),
                           "T01: B != r^m F P^-gamma / y^m")
        return ok

    def item_T02(self):
        m, g, k = MS, GS, KS
        G, Zp = radial_field(m, g, k)
        A, B, C, D = self.state_ratios(m, g)
        ok = self.require(canon_zero(r_ * X_der(A, G, Zp) - rhs_A(A, B, C, m, g, k)), "T02: Adot")
        ok &= self.require(canon_zero(r_ * X_der(B, G, Zp) - rhs_B(A, B, C, m, g, k)), "T02: Bdot")
        return ok

    def item_T03(self):
        m, g, k = MS, GS, KS
        G, Zp = radial_field(m, g, k)
        A, B, C, D = self.state_ratios(m, g)
        ok = self.require(canon_zero(r_ * X_der(C, yp_, Zp_) - (C + C ** 2 - r_ ** 2 * Zp_ / P_)),
                          "T03: Cdot = C + C^2 - r^2 P''/P")
        ok &= self.require(canon_zero(A * B - r_ ** (m + 1) * P_ ** (-g) / y_ ** (m - 1)), "T03: AB")
        ok &= self.require(canon_zero(r_ * X_der(C, G, Zp) - rhs_C(A, B, C, m, g, k)), "T03: Cdot")
        return ok

    def item_T04(self):
        m, g, k = MS, GS, KS
        G, Zp = radial_field(m, g, k)
        A, B, C, D = self.state_ratios(m, g)
        return self.require(canon_zero(r_ * X_der(D, G, Zp) - rhs_D(A, B, D, m, g, k)), "T04: Ddot")

    def V_general(self, m, k, g):
        A, B, D = (QPoly.var(3, i) for i in range(3))
        return (rhs_A(A, B, B * D, m, g, k), rhs_B(A, B, B * D, m, g, k), rhs_D(A, B, D, m, g, k))

    @staticmethod
    def V_printed():
        A, B, D = (QPoly.var(3, i) for i in range(3))
        return (A * (1 + B - A),                                        # line 333
                B * (9 + A + Fraction(12, 11) * B * D - 9 * B),          # line 334
                (11 - D) * A - 8 * D + B * D * (1 - D * Fraction(1, 11)))  # line 335

    def V_fix(self):
        cfg = self.cfg
        return self.V_general(Fraction(cfg.m_fix), Fraction(cfg.k_fix), cfg.gamma_fix)

    def item_T05(self):
        cfg = self.cfg
        Vp = self.V_printed()
        ok = self.require(all(a == b for a, b in zip(self.V_fix(), Vp)),
                          "T05: substituted system differs from eq. (autonomous)")
        As, Bs, Ds = sp.symbols("A B D", real=True)
        m, k, g = sp.Integer(cfg.m_fix), sp.Integer(cfg.k_fix), rat(cfg.gamma_fix)
        sym = (rhs_A(As, Bs, Bs * Ds, m, g, k), rhs_B(As, Bs, Bs * Ds, m, g, k), rhs_D(As, Bs, Ds, m, g, k))
        for e, vp in zip(sym, Vp):
            pd = sp.Poly(e, As, Bs, Ds, domain=sp.QQ).as_dict()
            ok &= self.require(QPoly(3, {mon: frac(cf) for mon, cf in pd.items()}) == vp,
                               "T05: sympy route differs from eq. (autonomous)")
        return ok

    def item_T06(self):
        cfg = self.cfg
        N = 2
        f2, f3, p2, p3 = sp.symbols("f2 f3 p2 p3", real=True)
        p1 = rat(Fraction(-cfg.k_fix, cfg.m_fix))              # p_s(0) = -k/m from L02
        f = [sp.Integer(1), sp.Integer(1), f2 / 2, f3 / 6]
        fs = [sp.Integer(1), f2, f3 / 2]
        fss = [f2, f3]
        p = [sp.Integer(1), p1, p2 / 2, p3 / 6]
        ps = [p1, p2, p3 / 2]
        A = [2 * x for x in ser_shift(ser_mul(fs, ser_inv(f, N), N), 1, N)]     # r y / F = 2 s f_s / f
        num_B = [sp.expand(a + b) for a, b in zip(ser_pad(fs, N), ser_pad([0] + [2 * x for x in fss], N))]
        Bser = ser_mul(num_B, ser_inv(fs, N), N)                                # r y'/y = (f_s + 2 s f_ss)/f_s
        Cser = [-2 * x for x in ser_shift(ser_mul(ps, ser_inv(p, N), N), 1, N)]  # -r P'/P = -2 s p_s / p
        Dser = ser_mul(Cser, ser_inv(Bser, N), N)
        consts = [A[0], A[1], Bser[0], Dser[0], Dser[1], f[0], fs[0], ps[0]]
        ok = self.require(all(not sp.sympify(x).free_symbols for x in consts),
                          "T06: leading coefficients depend on f_ss(0), p_ss(0)")
        ok &= self.require(f[0] == 1 and fs[0] == 1, "T06: F = 1 + O(r^2), y = r + O(r^3), y' = 1 + O(r^2)")
        ok &= self.require(frac(ps[0]) == PRINTED_PS0, "T06: P' = -(11/9) r + O(r^3) fails")
        ok &= self.require(A[0] == 0 and A[1] == 2, "T06: A = r^2 + O(r^4) fails")   # r^2 = 2 s
        ok &= self.require(Bser[0] == 1, "T06: B = 1 + O(r^2) fails")
        ok &= self.require(Dser[0] == 0 and frac(Dser[1]) == 2 * Fraction(11, 9),
                           "T06: D = (11/9) r^2 + O(r^4) fails")
        ok &= self.require(frac(A[1]) > 0 and frac(Dser[1]) > 0, "T06: A, D not positive near 0")
        self.t06_limit = (frac(A[0]), frac(Bser[0]), frac(Dser[0]))
        return ok

    # --------------------------------------------------- profile constants
    def item_S01(self):
        cfg = self.cfg
        m, k, g = cfg.m_fix, Fraction(cfg.k_fix), cfg.gamma_fix
        alpha = PRINTED_ALPHA
        rr = PowProd(1, {}, 1)
        F = PowProd(1, {}, alpha)
        y = F.deriv()
        yp = y.deriv()
        ok = self.require((F * F).key() == PowProd(1, {}, 9).key(), "S01: F^2 != r^9")
        A = (rr * y / F).constant()
        B = (rr * yp / y).constant()
        ok &= self.require(A == PRINTED_A_SING and B == PRINTED_B_SING, "S01: A, B != 9/2, 7/2")
        det = yp * (y / rr).pow(m - 1)                  # Q01: det D^2F = y' (y/r)^(m-1)
        expo = Fraction(m + 2, m + 3)                   # line 158
        ok &= self.require(expo == PRINTED_P_EXPONENT, f"S01: exponent {expo} != 11/12 (line 374)")
        P = (F / det).pow(expo)
        beta = P.er
        ok &= self.require(P.coef > 0, "S01: constant not positive")
        ok &= self.require(beta == PRINTED_BETA, f"S01: P ~ r^{beta}, not r^(-33/2)")
        Pd = P.deriv()
        C = (PowProd(-1) * rr * Pd / P).constant()
        Dv = C / B if (C is not None and B) else None
        ok &= self.require(C == PRINTED_C_SING and Dv == PRINTED_D_SING, "S01: C, D != 33/2, 33/7")
        first = (y.pow(m - 1) * yp) == (rr.pow(m - 1) * F * P.pow(-g))
        second = (y.pow(m - 1) * Pd).deriv() == PowProd(-k) * rr.pow(m - 1) * P.pow(1 - g)
        ok &= self.require(first, "S01: first equation of eq. (radial) fails")
        ok &= self.require(second, "S01: second equation of eq. (radial) fails")
        self.values["singular_exponents"] = (alpha, beta)
        return ok

    # --------------------------------------------------------- Lemma box
    def item_B01(self):
        V = self.V_fix()
        vals = [Vi.evaluate(self.cfg.a_star) for Vi in V]
        self.values["corner"] = self.cfg.a_star
        return self.require(all(x == 0 for x in vals), f"B01: V(a*) = {tuple(str(x) for x in vals)}")

    def item_B02(self):
        A, B, D = (QPoly.var(3, i) for i in range(3))
        V1, V2, V3 = self.V_fix()
        lo, hi = self.cfg.lo, self.cfg.hi
        entries = [
            ("dV1/dB", V1.diff(1), A),
            ("dV1/dD", V1.diff(2), QPoly(3)),
            ("dV2/dA", V2.diff(0), B),
            ("dV2/dD", V2.diff(2), Fraction(12, 11) * B * B),
            ("dV3/dA", V3.diff(0), 11 - D),
            ("dV3/dB", V3.diff(1), D * (1 - D * Fraction(1, 11))),
        ]
        ok = True
        for name, got, printed in entries:
            ok &= self.require(got == printed, f"B02: {name} differs from the printed entry")
            res = certify_nonneg(got, lo, hi)
            ok &= self.require(res[0] == "proved",
                               f"B02: {name} >= 0 on the box: {res[0]}"
                               + (f" at {tuple(str(x) for x in res[1])}" if res[1] else ""))
        ok &= self.require(hi[2] < 11, f"B02: D bound {hi[2]} is not < 11")
        return ok

    FACE_VARS = {0: (1,), 1: (0, 2), 2: (0, 1)}

    def upper_face_form(self, Vi, i):
        hi = self.cfg.hi
        Rst = Vi.subs(i, hi[i])
        if Rst.total_degree() > 1:
            return None
        allowed = self.FACE_VARS[i]
        for j in range(3):
            if j != i and j not in allowed and Rst.coeff(unit(3, j)) != 0:
                return None
        cs = [Rst.coeff(unit(3, j)) for j in allowed]
        if Rst.coeff((0, 0, 0)) != -sum(c * hi[j] for c, j in zip(cs, allowed)):
            return None
        return cs

    def item_B03(self):
        V = self.V_fix()
        lo, hi = self.cfg.lo, self.cfg.hi
        ok = True
        for i, name in enumerate(("face_A", "face_B", "face_D")):
            cs = self.upper_face_form(V[i], i)
            self.values[name] = cs
            ok &= self.require(cs is not None, f"B03: {name}: restricted component is not of the stated affine form")
            if cs is not None:
                ok &= self.require(all(c >= 0 for c in cs), f"B03: {name}: negative coefficient")
            flo, fhi = list(lo), list(hi)
            flo[i] = hi[i]
            res = certify_nonneg(-V[i], flo, fhi)
            ok &= self.require(res[0] == "proved", f"B03: {name}: V_{i + 1} <= 0 on the face: {res[0]}")
        return ok

    def item_B04(self):
        V1, V2, V3 = self.V_fix()
        lo, hi = self.cfg.lo, self.cfg.hi
        ok = self.require(V1.subs(0, 0).is_zero(), "B04: V1|A=0 != 0")
        ok &= self.require(V2.subs(1, 0).is_zero(), "B04: V2|B=0 != 0")
        R3 = V3.subs(2, 0)
        c = R3.coeff(unit(3, 0))
        form = R3 == c * QPoly.var(3, 0)
        ok &= self.require(form and c >= 0, "B04: V3|D=0 is not c A with c >= 0")
        self.values["lower_face_D"] = c if form else None
        ok &= self.require(form and c == PRINTED_LOWER_FACE_D,
                           f"B04: V3|D=0 = {c} A, line 403 prints 11 A")
        for i, Vi in enumerate((V1, V2, V3)):
            flo, fhi = list(lo), list(hi)
            fhi[i] = lo[i]
            res = certify_nonneg(Vi, flo, fhi)
            ok &= self.require(res[0] == "proved", f"B04: V_{i + 1} >= 0 on lower face: {res[0]}")
        return ok

    def item_B05(self):
        V = self.V_fix()
        lo, hi = self.cfg.lo, self.cfg.hi
        ok = True
        bad = 0
        for pat in product(("below", "inside", "above"), repeat=3):
            plo = [lo[i] if p != "above" else hi[i] for i, p in enumerate(pat)]
            phi = [hi[i] if p != "below" else lo[i] for i, p in enumerate(pat)]
            for i, p in enumerate(pat):
                if p == "inside":
                    continue
                # below: (z_i - Pi_i) < 0 needs V_i >= 0; above: > 0 needs V_i <= 0.
                target = V[i] if p == "below" else -V[i]
                if certify_nonneg(target, plo, phi)[0] != "proved":
                    bad += 1
                    ok = False
        return self.require(ok, f"B05: {bad} sign conditions not certified over the 27 patterns")

    def item_B06(self):
        lo, hi = self.cfg.lo, self.cfg.hi
        pt = (Fraction(0), Fraction(1), Fraction(0))
        ok = self.require(all(l <= x < h for l, x, h in zip(lo, pt, hi)), "B06: (0,1,0) not strictly below the upper bounds")
        margin = min(h - x for x, h in zip(pt, hi))
        ok &= self.require(margin > 0, "B06: no margin")
        ok &= self.require(getattr(self, "t06_limit", None) == pt, "B06: limit from T06 is not (0,1,0)")
        return ok

    # ------------------------------------------------ Proposition global
    def item_G01(self):
        A, B, D = (QPoly.var(3, i) for i in range(3))
        lo, hi = self.cfg.lo, self.cfg.hi
        BD = B * D
        ok = self.require(certify_nonneg(BD, lo, hi)[0] == "proved", "G01: BD >= 0 not certified")
        ok &= self.require(certify_nonneg(PRINTED_C_BOUND - BD, lo, hi)[0] == "proved",
                           "G01: BD <= 33/2 fails on the box")
        a = self.cfg.a_star
        self.values["corner_C"] = a[1] * a[2]
        ok &= self.require(a[1] * a[2] == PRINTED_C_BOUND, "G01: equality at a* fails")
        cmax = max(BD.evaluate(v) for v in box_vertices(lo, hi))
        if certify_nonneg(cmax - BD, lo, hi)[0] == "proved":
            self.C_max = cmax
        return ok

    def item_G02(self):
        ok = True
        A = r_ * y_ / F_
        B = r_ * yp_ / y_
        C = -r_ * Z_ / P_
        for name, f, target in (("F", F_, A), ("y", y_, B), ("P", P_, -C)):
            ok &= self.require(canon_zero(r_ * X_der(f, yp_, Zp_) / f - target),
                               f"G02: d log {name}/d log r")
        if self.C_max is None:
            return self.require(False, "G02: no exact maximum of C on the box")
        ranges = {"F": (Fraction(0), self.cfg.hi[0]), "y": (Fraction(0), self.cfg.hi[1]),
                  "P": (-self.C_max, Fraction(0))}
        for name, (lo_l, hi_l) in ranges.items():
            # log(g(r)/g(r0)) = int l d log r with l in [lo, hi] and 0 <= log(r/r0) <= log(R/r0):
            # interval product [lo, hi] x [0, L] = [min(lo,0) L, max(hi,0) L].
            derived = (min(lo_l, 0), max(hi_l, 0))
            ok &= self.require(derived == PRINTED_LOGBOUNDS[name],
                               f"G02: bound exponents for {name}: {derived} vs printed {PRINTED_LOGBOUNDS[name]}")
        # Sanity at exact sample points (r/r0 = 4, R/r0 = 9): 1 <= 4^(9/2) <= 9^(9/2), etc.
        rho, Rr = PowProd(4), PowProd(9)
        e1 = self.cfg.hi[0]
        a1, a2 = rho.pow(e1).constant(), Rr.pow(e1).constant()
        b1, b2 = rho.pow(-PRINTED_C_BOUND).constant(), Rr.pow(-PRINTED_C_BOUND).constant()
        ok &= self.require(None not in (a1, a2, b1, b2) and 1 <= a1 <= a2 and b2 <= b1 <= 1,
                           "G02: sample monotonicity check fails")
        return ok

    def item_G03(self):
        Cs, Ps, P0s, rs, r0s, Cb = sp.symbols("C P P0 r r0 Cb", positive=True)
        ident = (Cb * P0s / r0s - Cs * Ps / rs) - ((Cb - Cs) * P0s / r0s + Cs * (P0s - Ps) / r0s
                                                 + Cs * Ps * (rs - r0s) / (rs * r0s))
        ok = self.require(is_zero_rat(ident), "G03: certificate identity fails")
        ok &= self.require(canon_zero(-(-r_ * Z_ / P_) * P_ / r_ - Z_), "G03: P' = -C P / r")
        ok &= self.require(self.C_max is not None and self.C_max <= PRINTED_C_BOUND,
                           "G03: 0 <= C <= 33/2 does not hold on the box")
        return ok

    def item_G04(self):
        m = self.cfg.m_fix
        ok = self.require(self.q01_ok.get(m, False), f"G04: Q01 failed at m={m}")
        ok &= self.require(self.l02_ok.get(m, False) and self.values.get("local", (None,) * 4)[2] == 1,
                           "G04: D^2F(0) = I not established")
        return ok

    def item_G05(self):
        t = sp.Symbol("t", real=True)
        U = sp.Symbol("U", positive=True)
        F0 = Fraction(1)                                 # F(0) = 1 (Lemma local, line 226)
        e = U
        for _ in range(3):
            e = sp.diff(e, t) + sp.diff(e, U) * t / U
        tq, Uq = sp.Rational(3, 4), sp.Rational(5, 4)
        ok = self.require(Uq ** 2 == rat(F0) ** 2 + tq ** 2 and Uq > 0, "G05: sample point off the curve")
        val = sp.cancel(e.subs({t: tq, U: Uq}))
        ok &= self.require(val.is_Rational and val != 0, "G05: third derivative vanishes")
        self.note(f"G05: d^3/dt^3 sqrt(1+t^2) at t=3/4 equals {frac(val)}")
        return ok

    # ------------------------------------------------------- observation
    def x01_reduction(self):
        cfg = self.cfg
        A, B, D, M = (QPoly.var(4, i) for i in range(4))
        k = M + cfg.k_shift
        gn, gd = M + cfg.g_num, M + cfg.g_den
        P2 = gd * (M + A - M * B) + gn * B * D                    # gd * V2 / B
        P3 = gd * (k - D) * A - gd * (M - 1) * D + gd * B * D + (gd - gn) * B * D * D   # gd * V3
        P2s, P3s = P2.subs(0, 1 + B), P3.subs(0, 1 + B)          # V1 = 0, A != 0  =>  A = 1 + B
        c2, c3 = P2s.coeffs_in(2), P3s.coeffs_in(2)
        if set(c2) - {0, 1} or 1 not in c2 or set(c3) - {0, 1, 2}:
            return None
        zero = QPoly(4)
        a0, a1 = c2.get(0, zero), c2[1]
        p0, p1, p2 = (c3.get(i, zero) for i in range(3))
        R = p2 * a0 * a0 - p1 * a0 * a1 + p0 * a1 * a1           # a1^2 * P3(-a0/a1)
        cB = R.coeffs_in(1)
        if 0 in cB or max(cB, default=0) != 3:
            return None
        r = [qpoly_to_up(cB.get(j + 1, zero), 3) for j in range(3)]
        return {"a0": a0, "a1": a1, "r": r, "P2": P2, "P3": P3}

    def x01_at(self, red, m):
        """Positive stationary points of the general-m system: list of points
        (rational triples, or ('irrational', Surd))."""
        cfg = self.cfg
        if m + cfg.g_den == 0 or m + cfg.g_num == 0:
            return None
        r0, r1, r2 = (up_eval(rj, Fraction(m)) for rj in red["r"])
        if r2 == 0:
            return None
        b, c = r1 / r2, r0 / r2
        disc = b * b - 4 * c

        def at_m(poly):
            out = {}
            for e, cf in poly.t.items():
                out[e[1]] = out.get(e[1], Fraction(0)) + cf * Fraction(m) ** e[3]
            return up_trim([out.get(d, 0) for d in range(max(out, default=-1) + 1)])

        a0, a1 = at_m(red["a0"]), at_m(red["a1"])
        if disc < 0:
            return []
        if is_square_frac(disc):
            sq = Fraction(isqrt(disc.numerator), isqrt(disc.denominator))
            roots = sorted({(-b + sq) / 2, (-b - sq) / 2})
            roots = [Surd(x) for x in roots]
        else:
            roots = [Surd(-b / 2, Fraction(1, 2), disc), Surd(-b / 2, Fraction(-1, 2), disc)]
        pts = []
        for Bv in roots:
            Bv.d = disc if Bv.q else Fraction(1)
            sa1 = up_eval_surd(a1, Bv).sign()
            if sa1 == 0:
                return None
            sD = -up_eval_surd(a0, Bv).sign() * sa1
            if Bv.sign() > 0 and (Bv + 1).sign() > 0 and sD > 0:
                br = Bv.rational()
                if br is not None:
                    pts.append((1 + br, br, -up_eval(a0, br) / up_eval(a1, br)))
                else:
                    pts.append(("irrational", Bv))
        return pts

    def item_X01(self):
        cfg = self.cfg
        red = self.x01_reduction()
        for key in ("disc_m8", "disc_m9", "m_min_interior_stationary", "corner_multiplicity"):
            self.values[key] = None
        if red is None:
            return self.require(False, "X01: elimination does not give B * (quadratic in B)")
        r0, r1, r2 = red["r"]
        for name, part in (("b_m", r1), ("c_m", r0)):
            self.note(f"X01: {name} = {ratfun_str(part, r2, 'm')[0]}")
        txt, num, den = ratfun_str(up_sub(up_mul(r1, r1), up_scale(up_mul(r0, r2), 4)),
                                   up_mul(r2, r2), "m")
        self.note(f"X01: disc_m = b_m^2 - 4 c_m = {txt}")
        fact = up_mul(up_mul([Fraction(-1), Fraction(1)], [Fraction(-9), Fraction(1)]),
                      up_mul([Fraction(3), Fraction(1)], [Fraction(3), Fraction(1)]))
        if den == [Fraction(64)] and num == fact:
            self.note("X01: disc_m = (m - 1)(m - 9)(m + 3)^2/64")
        ok = True
        for m_, key in ((8, "disc_m8"), (9, "disc_m9")):
            dv = up_eval(den, Fraction(m_))
            if dv != 0 and up_eval(r2, Fraction(m_)) != 0:
                self.values[key] = up_eval(num, Fraction(m_)) / dv
        # tie the reduction to the system used by the B items, at m = 9
        m9 = Fraction(9)
        V9 = self.V_general(m9, Fraction(cfg.k_of(9)), cfg.gamma_of(9))
        gd9 = m9 + cfg.g_den
        A3, B3, D3 = (QPoly.var(3, i) for i in range(3))

        def at9(poly):
            out = QPoly(3)
            for e, cf in poly.t.items():
                out = out + QPoly(3, {(e[0], e[1], e[2]): cf * m9 ** e[3]})
            return out

        ok &= self.require(B3 * at9(red["P2"]) == gd9 * V9[1] and at9(red["P3"]) == gd9 * V9[2],
                           "X01: reduced polynomials do not match the general-m system at m=9")
        m_min = None
        for m_ in range(1, 61):
            pts = self.x01_at(red, m_)
            if pts:
                m_min = m_
                break
        self.values["m_min_interior_stationary"] = m_min
        pts9 = self.x01_at(red, 9)
        if cfg.m_fix != 9:
            ptsf = self.x01_at(red, cfg.m_fix)
            self.note(f"X01: m={cfg.m_fix} system has {len(ptsf) if ptsf is not None else 'undetermined'}"
                      " real stationary points with A, B, D > 0")
        # multiplicity of B = a*_B as a root of Q_9
        Q9 = [up_eval(r0, m9) / up_eval(r2, m9), up_eval(r1, m9) / up_eval(r2, m9), Fraction(1)]
        mult, q = 0, Q9
        root = cfg.a_star[1]
        while q and up_eval(q, root) == 0:
            q = up_divmod(q, [-root, Fraction(1)])[0]
            mult += 1
        self.values["corner_multiplicity"] = mult
        ok &= self.require(pts9 is not None and len(pts9) == 1 and pts9[0] == tuple(cfg.a_star),
                           "X01: a* is not the only stationary point with A, B, D > 0 at m=9")
        if pts9:
            for p in pts9:
                if p[0] != "irrational":
                    ok &= self.require(all(Vi.evaluate(p) == 0 for Vi in V9), "X01: point is not stationary")
        return ok

    # ------------------------------------------------------------- run
    def run(self):
        verdicts = {}
        for item in ITEMS:
            try:
                ok = getattr(self, "item_" + item)()
            except Exception as exc:  # report, never trace back
                self.note(f"{item}: exception {type(exc).__name__}: {exc}")
                ok = False
            verdicts[item] = "holds" if ok else "fails"
        return verdicts


def fmt(x):
    return "missing" if x is None else str(Fraction(x))


def value_lines(values):
    def seq(key, n):
        v = values.get(key)
        if v is None:
            return "missing"
        v = list(v)
        if len(v) != n or any(x is None for x in v):
            return "missing"
        return " ".join(fmt(x) for x in v)

    def one(key):
        v = values.get(key)
        return "missing" if v is None else str(v) if isinstance(v, int) else fmt(v)

    return [
        f"value corner {seq('corner', 3)}",
        f"value corner_C {one('corner_C')}",
        f"value face_A {seq('face_A', 1)}",
        f"value face_B {seq('face_B', 2)}",
        f"value face_D {seq('face_D', 2)}",
        f"value lower_face_D {one('lower_face_D')}",
        f"value local {seq('local', 4)}",
        f"value singular_exponents {seq('singular_exponents', 2)}",
        f"value disc_m8 {one('disc_m8')}",
        f"value disc_m9 {one('disc_m9')}",
        f"value m_min_interior_stationary {one('m_min_interior_stationary')}",
        f"value corner_multiplicity {one('corner_multiplicity')}",
    ]


def main(argv):
    control = None
    args = argv[1:]
    if args:
        if len(args) == 2 and args[0] == "--negative-control" and args[1] in CONTROLS:
            control = args[1]
        else:
            sys.stderr.write("usage: independent_check.py [--negative-control {%s}]\n" % "|".join(CONTROLS))
            return 2
    cfg = Config(control)
    checker = Checker(cfg)
    verdicts = checker.run()
    lines = ["family353 canonical summary v1", f"source_commit {SOURCE_COMMIT}"]
    lines += [f"{item} {verdicts[item]}" for item in ITEMS]
    lines += value_lines(checker.values)
    lines.append("end")
    canonical = "".join(line + "\n" for line in lines)
    digest = hashlib.sha256(canonical.encode("ascii")).hexdigest()
    out = [f"# negative control: {control if control else 'None'}"]
    out += [f"# {n}" for n in checker.notes]
    sys.stdout.write("\n".join(out) + "\n")
    sys.stdout.write(canonical)
    sys.stdout.write(f"summary_sha256 = {digest}\n")
    failing = [item for item in ITEMS if verdicts[item] != "holds"]
    if failing:
        sys.stdout.write("# not holding: " + " ".join(failing) + "\n")
        sys.stdout.write("RESULT: fails\n")
        return 1
    sys.stdout.write("RESULT: holds\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))

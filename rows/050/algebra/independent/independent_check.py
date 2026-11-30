#!/usr/bin/env python3
"""Independent exact re-verification of the family 050 algebra ledger.

Paper: "Ample rank-two bundles on the quadric surface without
Griffiths-positive metrics" (openai/math fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb).

Written from the TeX sources in ../source/ and TASK.md only.  All verdicts
use exact arithmetic: a hand-written multiquadratic field Q(i, sqrt2, sqrt3)
(flat 8-dimensional basis over Fraction), integers, and sympy exact
cancellation.  No assert statements carry verification logic, so the
behaviour is identical under ``python -O``.

Usage:
    python independent_check.py [--negative-control NAME]

NAME is one of: b-12, s-conjugate, range-n-ge-3m, drop-gamma-B, twist-P-n.
"""

from __future__ import annotations

import argparse
import hashlib
import itertools
import math
import sys
from fractions import Fraction
from functools import cmp_to_key, reduce

import sympy as sp

SOURCE_COMMIT = "fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb"
ORDER_LIMIT = 200          # orders searched up to this bound ("none" otherwise)
B_LIMIT = 199              # least common b searched up to this bound

# ---------------------------------------------------------------------------
# The field Q(i, sqrt2, sqrt3), basis i^a sqrt2^b sqrt3^c, index a + 2b + 4c.
# ---------------------------------------------------------------------------

_BIT_I, _BIT_R2, _BIT_R3 = 1, 2, 4
_SQUARE = {_BIT_I: -1, _BIT_R2: 2, _BIT_R3: 3}


def _mono_product_sign(p: int, q: int) -> int:
    """Rational factor from multiplying basis monomials p and q."""
    f = 1
    for bit, sq in _SQUARE.items():
        if p & bit and q & bit:
            f *= sq
    return f


class Q8:
    """Element of Q(i, sqrt2, sqrt3) as 8 Fraction coordinates."""

    __slots__ = ("c",)

    def __init__(self, coeffs=None):
        if coeffs is None:
            coeffs = (0,) * 8
        self.c = tuple(Fraction(x) for x in coeffs)

    @staticmethod
    def rat(x) -> "Q8":
        v = [0] * 8
        v[0] = x
        return Q8(v)

    @staticmethod
    def mono(index: int, coeff=1) -> "Q8":
        v = [0] * 8
        v[index] = coeff
        return Q8(v)

    def __add__(self, o):
        o = _lift(o)
        return Q8([x + y for x, y in zip(self.c, o.c)])

    __radd__ = __add__

    def __neg__(self):
        return Q8([-x for x in self.c])

    def __sub__(self, o):
        return self + (-_lift(o))

    def __rsub__(self, o):
        return _lift(o) - self

    def __mul__(self, o):
        o = _lift(o)
        out = [Fraction(0)] * 8
        for p, x in enumerate(self.c):
            if not x:
                continue
            for q, y in enumerate(o.c):
                if y:
                    out[p ^ q] += x * y * _mono_product_sign(p, q)
        return Q8(out)

    __rmul__ = __mul__

    def galois(self, mask: int) -> "Q8":
        """Automorphism flipping the sign of each generator whose bit is in mask."""
        return Q8([x * (-1 if bin(p & mask).count("1") % 2 else 1)
                   for p, x in enumerate(self.c)])

    def conj(self) -> "Q8":  # complex conjugation: i -> -i
        return self.galois(_BIT_I)

    def is_zero(self) -> bool:
        return not any(self.c)

    def __eq__(self, o):
        if not isinstance(o, (Q8, int, Fraction)):
            return NotImplemented
        return (self - _lift(o)).is_zero()

    def __hash__(self):
        return hash(self.c)

    def inv(self) -> "Q8":
        if self.is_zero():
            raise ZeroDivisionError("inverse of 0 in Q8")
        num = Q8.rat(1)
        for mask in range(1, 8):
            num = num * self.galois(mask)
        norm = self * num
        if any(norm.c[1:]):
            raise ArithmeticError("norm not rational")
        return num * Q8.rat(1 / norm.c[0])

    def __truediv__(self, o):
        return self * _lift(o).inv()

    def __rtruediv__(self, o):
        return _lift(o) * self.inv()

    def __pow__(self, k: int):
        if k < 0:
            return self.inv() ** (-k)
        r, b = Q8.rat(1), self
        while k:
            if k & 1:
                r = r * b
            b = b * b
            k >>= 1
        return r

    def re(self) -> "Q8":
        return Q8([x if not p & _BIT_I else 0 for p, x in enumerate(self.c)])

    def im(self) -> "Q8":
        out = [0] * 8
        for p, x in enumerate(self.c):
            if p & _BIT_I:
                out[p ^ _BIT_I] = x
        return Q8(out)

    def abs2(self) -> "Q8":
        return self * self.conj()

    def in_subfield(self, bits: int) -> bool:
        """True if only monomials using generators in `bits` occur."""
        return all(not x or (p & ~bits) == 0 for p, x in enumerate(self.c))

    def __repr__(self):
        names = ["", "i", "r2", "i*r2", "r3", "i*r3", "r6", "i*r6"]
        parts = [f"{x}{('*' + names[p]) if names[p] else ''}"
                 for p, x in enumerate(self.c) if x]
        return "Q8(" + (" + ".join(parts) if parts else "0") + ")"


def _lift(x) -> Q8:
    return x if isinstance(x, Q8) else Q8.rat(x)


I_ = Q8.mono(_BIT_I)
R2 = Q8.mono(_BIT_R2)
R3 = Q8.mono(_BIT_R3)
ZERO, ONE = Q8.rat(0), Q8.rat(1)


def _rational_sqrt(q: Fraction):
    if q < 0:
        return None
    n, d = q.numerator, q.denominator
    rn, rd = math.isqrt(n), math.isqrt(d)
    if rn * rn == n and rd * rd == d:
        return Fraction(rn, rd)
    return None


def q8_sqrt(x: Q8, bits: int = 7):
    """Square root of x inside the subfield generated by `bits`, else None.

    Tower method: K(g) with g^2 = d; for x = p + q g with p, q in K,
    (u + v g)^2 = x forces u^2 - d v^2 = +-sqrt(p^2 - d q^2) and
    u^2 = (p +- w)/2.  Recurse down to Q.
    """
    if not x.in_subfield(bits):
        return None
    if bits == 0:
        r = _rational_sqrt(x.c[0])
        return None if r is None else Q8.rat(r)
    top = max(b for b in (_BIT_R3, _BIT_R2, _BIT_I) if b & bits)
    low = bits & ~top
    g = Q8.mono(top)
    d = _SQUARE[top]
    p = Q8([v if not k & top else 0 for k, v in enumerate(x.c)])
    q = Q8([x.c[k | top] if not k & top else 0 for k in range(8)])
    candidates = []
    if q.is_zero():
        r = q8_sqrt(p, low)
        if r is not None:
            candidates.append(r)
        r = q8_sqrt(p * Q8.rat(Fraction(1, d)), low)
        if r is not None:
            candidates.append(r * g)
    else:
        w = q8_sqrt(p * p - q * q * Q8.rat(d), low)
        if w is not None:
            for sgn in (1, -1):
                u = q8_sqrt((p + w * Q8.rat(sgn)) * Q8.rat(Fraction(1, 2)), low)
                if u is not None and not u.is_zero():
                    candidates.append(u + (q / (u * Q8.rat(2))) * g)
    for y in candidates:
        if y * y == x:
            return y
    return None


def _sqrt_bound(n: int, k: int):
    s = math.isqrt(n * 4 ** k)
    return Fraction(s, 2 ** k), Fraction(s + 1, 2 ** k)


def real_sign(x: Q8) -> int:
    """Exact sign of a real element (i-part zero) of Q(sqrt2, sqrt3)."""
    if not x.in_subfield(_BIT_R2 | _BIT_R3):
        raise ValueError("real_sign of a non-real element")
    if x.is_zero():
        return 0
    p, q, r, t = x.c[0], x.c[2], x.c[4], x.c[6]
    k = 8
    while True:
        lo, hi = Fraction(p), Fraction(p)
        for coef, n in ((q, 2), (r, 3), (t, 6)):
            a, b = _sqrt_bound(n, k)
            vals = (coef * a, coef * b)
            lo += min(vals)
            hi += max(vals)
        if lo > 0:
            return 1
        if hi < 0:
            return -1
        k *= 2


# ---------------------------------------------------------------------------
# 2x2 matrices over Q8
# ---------------------------------------------------------------------------

def mat(a, b, c, d):
    return ((_lift(a), _lift(b)), (_lift(c), _lift(d)))


IDM = mat(1, 0, 0, 1)


def mmul(X, Y):
    return tuple(tuple(sum((X[r][k] * Y[k][c] for k in range(2)), ZERO)
                       for c in range(2)) for r in range(2))


def madd(X, Y):
    return tuple(tuple(X[r][c] + Y[r][c] for c in range(2)) for r in range(2))


def mscale(s, X):
    return tuple(tuple(_lift(s) * X[r][c] for c in range(2)) for r in range(2))


def mdet(X):
    return X[0][0] * X[1][1] - X[0][1] * X[1][0]


def mtr(X):
    return X[0][0] + X[1][1]


def minv(X):
    d = mdet(X)
    return mat(X[1][1] / d, -X[0][1] / d, -X[1][0] / d, X[0][0] / d)


def meq(X, Y):
    return all(X[r][c] == Y[r][c] for r in range(2) for c in range(2))


def mvec(X, v):
    return (X[0][0] * v[0] + X[0][1] * v[1], X[1][0] * v[0] + X[1][1] * v[1])


def is_scalar(X):
    return X[0][1].is_zero() and X[1][0].is_zero() and X[0][0] == X[1][1]


def order_of(X, limit=ORDER_LIMIT, projective=False):
    P = X
    for k in range(1, limit + 1):
        if (is_scalar(P) if projective else meq(P, IDM)):
            return k
        P = mmul(P, X)
    return None


def elem_order(x: Q8, limit=ORDER_LIMIT):
    p = x
    for k in range(1, limit + 1):
        if p == ONE:
            return k
        p = p * x
    return None


def proj_eq(u, v):
    """Same point of P^1 (both nonzero)."""
    return (u[0] * v[1] - u[1] * v[0]).is_zero()


def nonzero_vec(u):
    return not (u[0].is_zero() and u[1].is_zero())


# ---------------------------------------------------------------------------
# Roots of unity in Q8, found by square roots (no trigonometric input)
# ---------------------------------------------------------------------------

def quadratic_roots(a: Q8, b: Q8, c: Q8):
    disc = b * b - Q8.rat(4) * a * c
    r = q8_sqrt(disc)
    if r is None:
        return None
    return ((-b + r) / (Q8.rat(2) * a), (-b - r) / (Q8.rat(2) * a))


def _angle_cmp(u: Q8, v: Q8) -> int:
    def half(z):
        s_im, s_re = real_sign(z.im()), real_sign(z.re())
        return 0 if (s_im > 0 or (s_im == 0 and s_re > 0)) else 1
    hu, hv = half(u), half(v)
    if hu != hv:
        return -1 if hu < hv else 1
    cross = u.re() * v.im() - u.im() * v.re()
    return -real_sign(cross)


def roots_of_unity_24():
    """All 24th roots of unity sorted by argument in [0, 2pi)."""
    sixth = quadratic_roots(ONE, -ONE, ONE)   # roots of u^2 - u + 1
    if sixth is None:
        raise ArithmeticError("no sixth root")
    r1 = q8_sqrt(sixth[0])
    z = q8_sqrt(r1) if r1 is not None else None
    if z is None:
        raise ArithmeticError("no 24th root")
    group = [z ** k for k in range(24)]
    if not (z ** 24 == ONE and len(set(group)) == 24):
        raise ArithmeticError("not a primitive 24th root")
    return sorted(group, key=cmp_to_key(_angle_cmp))


UNITY24 = roots_of_unity_24()


def expi(num: int, den: int) -> Q8:
    """e^{i pi num/den} for 24 | 12*... i.e. angle a multiple of pi/12."""
    k = Fraction(12 * num, den)
    if k.denominator != 1:
        raise ValueError("angle not a multiple of pi/12")
    return UNITY24[int(k) % 24]


# ---------------------------------------------------------------------------
# Configuration (data + hypotheses), mutated by the negative controls
# ---------------------------------------------------------------------------

PRINTED = {"b": 24, "mass_over_pi": 48}


class Config:
    def __init__(self, control=None):
        self.control = control
        self.b = 12 if control == "b-12" else 24
        a = expi(1, 3)
        s = Q8.rat(Fraction(1, 2)) - I_ * (ONE + Q8.rat(2) * R2) * R3 * Q8.rat(Fraction(1, 6))
        if control == "s-conjugate":
            s = s.conj()
        self.a, self.s = a, s
        self.A = mat(a, 0, 0, a.inv())
        self.B = mat(s, 1, R2 * Q8.rat(Fraction(1, 3)), ONE - s)
        graphs = [("I", IDM), ("A", self.A), ("B", self.B)]
        if control == "drop-gamma-B":
            graphs = graphs[:2]
        self.graphs = graphs
        self.hyp_offset = 0 if control == "range-n-ge-3m" else 1   # n - offset >= 3m
        self.twist_extra = 1 if control == "twist-P-n" else 0        # W = Sym^n V (x) P^(n-1+extra)

    def twist(self, n):
        return n - 1 + self.twist_extra

    def hyp(self, n, m):
        return n - self.hyp_offset >= 3 * m


# ---------------------------------------------------------------------------
# Graph intersections
# ---------------------------------------------------------------------------

def fixed_points(M, N):
    """Points x of P^1 with Mx ~ Nx, from the binary quadratic det[Mx, Nx]."""
    def Q(x0, x1):
        u, v = mvec(M, (x0, x1)), mvec(N, (x0, x1))
        return u[0] * v[1] - u[1] * v[0]
    al = Q(ONE, ZERO)
    ga = Q(ZERO, ONE)
    be = Q(ONE, ONE) - al - ga
    if al.is_zero() and be.is_zero() and ga.is_zero():
        return None  # graphs coincide
    pts = []
    if not ga.is_zero():
        roots = quadratic_roots(ga, be, al)       # gamma z^2 + beta z + alpha, x=(1,z)
        if roots is None:
            return None
        pts = [(ONE, z) for z in roots]
    else:
        pts = [(ZERO, ONE)]
        if not be.is_zero():
            pts.append((be, -al))
    out = []
    for p in pts:
        if not any(proj_eq(p, q) for q in out):
            out.append(p)
    for p in out:
        if not Q(*p).is_zero():
            return None
    return out


def mobius_derivative(T, p):
    (a, b), (c, d) = T
    if not p[0].is_zero():
        z = p[1] / p[0]
        den = a + b * z
        return (d * den - b * (c + d * z)) / (den * den)
    w = p[0] / p[1]
    den = c * w + d
    return (a * den - c * (a * w + b)) / (den * den)


def nodes(cfg):
    """All pairwise graph intersections: list of dicts."""
    out = []
    for (nm, M), (nn, N) in itertools.combinations(cfg.graphs, 2):
        fps = fixed_points(M, N)
        out.append({"pair": (nm, nn), "M": M, "N": N, "points": fps})
    return out


def ratio(u, v):
    """lambda with u = lambda v, or None."""
    k = 0 if not v[0].is_zero() else 1
    if v[k].is_zero():
        return None
    lam = u[k] / v[k]
    if (u[0] - lam * v[0]).is_zero() and (u[1] - lam * v[1]).is_zero():
        return lam
    return None


def node_lambdas(cfg):
    lams = []
    for nd in nodes(cfg):
        for x in nd["points"] or []:
            lams.append(ratio(mvec(nd["N"], x), mvec(nd["M"], x)))
    return lams


# ---------------------------------------------------------------------------
# Items
# ---------------------------------------------------------------------------

def it_M01(cfg):
    a, s = cfg.a, cfg.s
    ok = (a * a - a + ONE).is_zero()
    ok &= a.re() == Q8.rat(Fraction(1, 2)) and a.im() == R3 * Q8.rat(Fraction(1, 2))
    ok &= s * (ONE - s) == ONE + R2 * Q8.rat(Fraction(1, 3))
    ok &= a.inv() * s + a * (ONE - s) == -R2
    return ok


def it_M02(cfg):
    return (mdet(cfg.A) == ONE and mdet(cfg.B) == ONE
            and mtr(cfg.A) == ONE and mtr(cfg.B) == ONE)


def it_M03(cfg):
    return mtr(mmul(minv(cfg.A), cfg.B)) == -R2


def it_M04(cfg):
    A, B = cfg.A, cfg.B
    AB = mmul(A, B)
    return (mtr(AB) == ONE + R2 and meq(madd(A, minv(A)), IDM)
            and mtr(AB) == mtr(B) - mtr(mmul(minv(A), B)))


def it_M05(cfg):
    A, B = cfg.A, cfg.B
    C = mmul(minv(A), B)
    def cp(X):
        return (-mtr(X), mdet(X))
    ok = cp(A) == (-ONE, ONE) and cp(B) == (-ONE, ONE) and cp(C) == (R2, ONE)
    for X, roots in ((A, (expi(1, 3), expi(-1, 3))), (B, (expi(1, 3), expi(-1, 3))),
                     (C, (expi(3, 4), expi(-3, 4)))):
        c1, c0 = cp(X)
        ok &= all((r * r + c1 * r + c0).is_zero() for r in roots)
        ok &= not (roots[0] == roots[1])
    return ok


def orders(cfg):
    return (order_of(cfg.A), order_of(cfg.B), order_of(mmul(minv(cfg.A), cfg.B)))


def it_M06(cfg):
    return orders(cfg) == (6, 6, 8)


def it_M07(cfg):
    m1 = mscale(-1, IDM)
    return meq(mmul(mmul(cfg.A, cfg.A), cfg.A), m1) and meq(mmul(mmul(cfg.B, cfg.B), cfg.B), m1)


def proj_orders(cfg):
    return (order_of(cfg.A, projective=True), order_of(cfg.B, projective=True))


def it_M08(cfg):
    return proj_orders(cfg) == (3, 3)


def it_M09(cfg):
    AB = mmul(cfg.A, cfg.B)
    t = mtr(AB)
    if mdet(AB) != ONE or not t.im().is_zero():
        return False
    disc = t * t - Q8.rat(4)
    return (real_sign(t - Q8.rat(2)) > 0 and disc == Q8.rat(2) * R2 - ONE
            and real_sign(disc) > 0 and real_sign(t) > 0
            and real_sign(t * t - disc) > 0)


def common_eigenline(X, Y):
    """Direct test: an eigenline of X (fixed point) preserved by Y."""
    fps = fixed_points(IDM, X)
    if fps is None:
        return True
    return any(ratio(mvec(Y, p), p) is not None for p in fps)


def it_M10(cfg):
    A, B = cfg.A, cfg.B
    comm = madd(mmul(A, B), mscale(-1, mmul(B, A)))
    shemesh = not mdet(comm).is_zero()     # 2x2: common eigenvector iff det[A,B] = 0
    return shemesh and not common_eigenline(A, B) and not common_eigenline(B, A)


def graph_form(M):
    """Bilinear form F_M(x, y) = det[y, Mx] as coefficient matrix c[i][j] y_i x_j."""
    # det[y, Mx] = y0 (Mx)_1 - y1 (Mx)_0
    return ((M[1][0], M[1][1]), (-M[0][0], -M[0][1]))


def eval_form(c, x, y):
    return sum((c[i][j] * y[i] * x[j] for i in range(2) for j in range(2)), ZERO)


def it_G01(cfg):
    ok = True
    for _, M in cfg.graphs:
        c = graph_form(M)
        nonzero = any(not c[i][j].is_zero() for i in range(2) for j in range(2))
        # vanishing on the graph: F(x, Mx) is a quadratic form in x; zero at 3 points of P^1 => zero
        on_graph = all(eval_form(c, x, mvec(M, x)).is_zero()
                       for x in ((ONE, ZERO), (ZERO, ONE), (ONE, ONE)))
        # cut out exactly: for each x the linear form in y is nonzero (det M != 0)
        exact = not mdet(M).is_zero()
        ok &= nonzero and on_graph and exact
    # bidegree: each form is bilinear -> (1,1); D is the product
    bideg = tuple(sum(d) for d in zip(*[(1, 1) for _ in cfg.graphs]))
    return ok and bideg == (3, 3)


def it_G02(cfg):
    ok = True
    for nd in nodes(cfg):
        pts = nd["points"]
        if pts is None or len(pts) != 2:
            return False
        T = mmul(minv(nd["M"]), nd["N"])
        for x in pts:
            lam = ratio(mvec(T, x), x)
            if lam is None:
                return False
            if not (lam * lam - mtr(T) * lam + mdet(T)).is_zero():
                return False
            other = mdet(T) / lam
            der = mobius_derivative(T, x)
            ok &= der == other / lam and not der == ONE
    return ok


def node_points(cfg):
    pts = []
    for nd in nodes(cfg):
        for x in nd["points"] or []:
            pts.append((nd["pair"], x, mvec(nd["M"], x)))
    return pts


def it_G03(cfg):
    pts = node_points(cfg)
    if len(pts) != 6:
        return False
    for (p1, x1, y1), (p2, x2, y2) in itertools.combinations(pts, 2):
        if proj_eq(x1, x2) and proj_eq(y1, y2):
            return False
    for pair, x, y in pts:
        for name, L in cfg.graphs:
            if name not in pair and proj_eq(y, mvec(L, x)):
                return False
    return True


def it_B01(cfg):
    o = orders(cfg)
    if None in o:
        return False
    return all(cfg.b % k == 0 for k in o) and reduce(math.lcm, o) == 24 and cfg.b == PRINTED["b"]


def mpow(X, k):
    P = IDM
    for _ in range(k):
        P = mmul(P, X)
    return P


def relative(nd):
    return mmul(minv(nd["M"]), nd["N"])


def all_pairs_complete(cfg):
    """UPDATE 1: every pair of graphs contributes exactly two computed nodes."""
    nds = nodes(cfg)
    return bool(nds) and all(nd["points"] is not None and len(nd["points"]) == 2 for nd in nds)


def it_B02(cfg):
    if not all_pairs_complete(cfg):
        return False
    ok = True
    for nd in nodes(cfg):
        T = relative(nd)
        ok &= meq(mpow(T, cfg.b), IDM)        # both eigenvalues at once
        for x in nd["points"]:
            lam = ratio(mvec(nd["N"], x), mvec(nd["M"], x))
            if lam is None:
                return False
            ok &= (lam * lam - mtr(T) * lam + mdet(T)).is_zero()
            ok &= lam ** cfg.b == ONE and lam ** 24 == ONE
    return ok and len(node_points(cfg)) > 0


def it_B03(cfg):
    if not all_pairs_complete(cfg):
        return False
    ok = True
    for nd in nodes(cfg):
        T = relative(nd)
        ok &= meq(mpow(minv(T), cfg.b), IDM)  # reversed pair N^{-1}M = T^{-1}
        for x in nd["points"]:
            lam = ratio(mvec(nd["N"], x), mvec(nd["M"], x))
            if lam is None:
                return False
            mu = ratio(mvec(nd["M"], x), mvec(nd["N"], x))
            ok &= mu is not None and mu == lam.inv() and lam ** (-cfg.b) == ONE
    return ok


# --- local commutative algebra (sympy) -------------------------------------

h, d, u1, kk, u2 = sp.symbols("h d u1 k u2")
E, F = sp.symbols("E F")  # commuting placeholders for e, f in Sym V


def it_L01(cfg):
    e = sp.Matrix([1, h])
    f = sp.Matrix([0, d])
    ok = sp.simplify(sp.Matrix([u1, h * u1 + kk * d]) - (u1 * e + kk * f)) == sp.zeros(2, 1)
    ok &= sp.expand(sp.Matrix.hstack(e, f).det() - d) == 0
    c1, c2 = sp.symbols("c1 c2")
    sol = sp.solve(list(c1 * e + c2 * f - sp.Matrix([u1, u2])), [c1, c2], dict=True)
    ok &= len(sol) == 1 and sp.simplify(sol[0][c1] - u1) == 0 \
        and sp.simplify(sol[0][c2] - (u2 - h * u1) / d) == 0
    return bool(ok)


def it_L02(cfg):
    e = sp.Matrix([1, h])
    f = sp.Matrix([0, d])
    rho1 = lambda v: v[0]
    rho2 = lambda v: v[1]
    ok = rho1(e) == 1 and rho2(e) == h
    kvec = d * e - h * f
    ok &= sp.expand(kvec - sp.Matrix([d, 0])) == sp.zeros(2, 1)
    c1, c2 = sp.symbols("c1 c2")
    # kernel of rho2 on c1 e + c2 f:  c1 h + c2 d = 0  -> c1 = -c2 d / h
    gen = (c1 * e + c2 * f).subs(c1, -c2 * d / h)
    ok &= sp.simplify(rho2(gen)) == 0
    ok &= sp.simplify(gen - (-c2 / h) * kvec) == sp.zeros(2, 1)
    gen1 = (c1 * e + c2 * f).subs(c1, 0)
    ok &= sp.simplify(rho1(gen1)) == 0 and sp.simplify(gen1 - c2 * f) == sp.zeros(2, 1)
    al, v, uu = sp.symbols("alpha v uu", nonzero=True)
    beta = 1 / al           # rank one: alpha^vee = alpha, beta = (alpha^vee)^-1
    ok &= sp.simplify((al * v) * (beta * uu) - v * uu) == 0
    return bool(ok)


def _coords(expr, basis):
    p = sp.Poly(sp.expand(expr), E, F)
    return [p.coeff_monomial(b) for b in basis]


def _sym_basis(r):
    return [E ** a * F ** (r - a) for a in range(r, -1, -1)]


KEXPR = d * E - h * F


def it_L03(cfg):
    M = sp.Matrix([_coords(E, [E, F]), _coords(KEXPR, [E, F])]).T
    return sp.expand(M.det() + h) == 0


def it_L04(cfg):
    basis = _sym_basis(2)
    M = sp.Matrix([_coords(x, basis) for x in (E ** 2, KEXPR * E, KEXPR ** 2)]).T
    return sp.expand(M.det() + h ** 3) == 0


def it_L05(cfg):
    lhs = KEXPR * F
    rhs = (d / h) * KEXPR * E - (1 / h) * KEXPR ** 2
    ok = sp.simplify(sp.expand(lhs - rhs)) == 0
    # coordinates in the basis (ke, k^2) of kV
    M = sp.Matrix([[d / h, 1], [-1 / h, 0]])   # columns kf, ke
    ok &= sp.simplify(M.det() - 1 / h) == 0
    return bool(ok)


def sym_det_exponents():
    exps = []
    for r in range(1, 9):
        basis = _sym_basis(r)
        M = sp.Matrix([_coords(E ** a * KEXPR ** (r - a), basis) for a in range(r, -1, -1)]).T
        D = sp.factor(M.det())
        p = sp.Poly(D, h, d)
        if len(p.terms()) != 1:
            exps.append(None)
            continue
        (mon, coef), = p.terms()
        t = mon[0]
        exps.append(t if mon[1] == 0 and sp.expand(D - (-h) ** t) == 0 else None)
    return exps


def it_L06(cfg):
    return sym_det_exponents() == [r * (r + 1) // 2 for r in range(1, 9)]


# --- Picard bidegrees ------------------------------------------------------

m_, n_, j_, N_ = sp.symbols("m n j N", integer=True)


def bideg(x, y):
    return (sp.expand(x), sp.expand(y))


def badd(*xs):
    return bideg(sum(x[0] for x in xs), sum(x[1] for x in xs))


def bmul(k, x):
    return bideg(k * x[0], k * x[1])


def beq(x, y):
    return sp.expand(x[0] - y[0]) == 0 and sp.expand(x[1] - y[1]) == 0


def pic(cfg):
    g = len(cfg.graphs)
    L1 = bideg(cfg.b * m_, 0)
    L2 = bideg(0, cfg.b * m_)
    D = bideg(g * m_, g * m_)
    K1 = badd(L1, bmul(-1, D))
    K2 = badd(L2, bmul(-1, D))
    K = badd(K1, K2)
    return {"L1": L1, "L2": L2, "D": D, "K1": K1, "K2": K2, "K": K,
            "c1V": badd(K1, L2), "c1V'": badd(K2, L1), "P": bideg(1, 1)}


def it_A01(cfg):
    p = pic(cfg)
    return (beq(p["K1"], (21 * m_, -3 * m_)) and beq(p["K2"], (-3 * m_, 21 * m_))
            and beq(p["c1V"], (21 * m_, 21 * m_)) and beq(p["c1V'"], (21 * m_, 21 * m_)))


def it_A02(cfg):
    p = pic(cfg)
    return beq(p["K"], (18 * m_, 18 * m_)) and beq(p["D"], (3 * m_, 3 * m_))


# formal classes over generators (L1, L2, D)
FK1, FK2 = (1, 0, -1), (0, 1, -1)
FK = tuple(a + b for a, b in zip(FK1, FK2))
FL1, FL2, FD = (1, 0, 0), (0, 1, 0), (0, 0, 1)


def fadd(*xs):
    return tuple(sum(c) for c in zip(*xs))


def fmul(k, x):
    return tuple(k * c for c in x)


def derived_filtration(n):
    """Iterate eq:symmetric-first / eq:symmetric-second as a residual walk."""
    factors = []
    twist, r = (0, 0, 0), n
    while r >= 1:
        # first: 0 -> K1 Sym^{r-1} -> Sym^r -> L2^r
        factors.append(fadd(twist, fmul(r, FL2)))
        twist, r = fadd(twist, FK1), r - 1
        if r == 0:
            factors.append(twist)
            break
        # second (applied to the residual K1 Sym^{r} with quotient via rho1)
        factors.append(fadd(twist, fmul(r, FL1)))
        twist, r = fadd(twist, FK2), r - 1
    else:
        factors.append(twist)
    return factors


def printed_filtration(n):
    out = []
    for j in range(n // 2):
        out.append(fadd(fmul(j, FK), fmul(n - 2 * j, FL2)))
        out.append(fadd(fmul(j, FK), fmul(n - 2 * j, FL1), fmul(-1, FD)))
    out.append(fmul(n // 2, FK))
    return out


def it_A03(cfg):
    ok = True
    for n in range(2, 41, 2):
        ok &= derived_filtration(n) == printed_filtration(n)
    # symbolic j, n: K^j K1 L1^(n-2j-1) = K^j L1^(n-2j)(-D)
    lhs = [j_ * a + b + (n_ - 2 * j_ - 1) * c for a, b, c in zip(FK, FK1, FL1)]
    rhs = [j_ * a + (n_ - 2 * j_) * c - e for a, c, e in zip(FK, FL1, FD)]
    ok &= all(sp.expand(x - y) == 0 for x, y in zip(lhs, rhs))
    # and in bidegrees with symbolic m, from the configuration
    p = pic(cfg)
    lb = badd(bmul(j_, p["K"]), p["K1"], bmul(n_ - 2 * j_ - 1, p["L1"]))
    rb = badd(bmul(j_, p["K"]), bmul(n_ - 2 * j_, p["L1"]), bmul(-1, p["D"]))
    return bool(ok and beq(lb, rb))


def it_A04(cfg):
    return all(len(printed_filtration(n)) == n + 1 == len(_sym_basis(n))
               for n in range(2, 41, 2))


def printed_W_entries(m, n, j, twist_from_paper=True):
    t = n - 1
    return [
        (18 * m * j + t, 18 * m * j + 24 * m * (n - 2 * j) + t),
        (18 * m * j + 24 * m * (n - 2 * j) - 3 * m + t, 18 * m * j - 3 * m + t),
    ], (9 * m * n + t, 9 * m * n + t)


def it_A05(cfg):
    p = pic(cfg)
    n = 2 * N_
    rows, last = printed_W_entries(m_, n, j_)
    # untwist: printed factors of Sym^n V are W-entries minus (n-1)(1,1)
    tot = [0, 0]
    for row in rows:
        for c in range(2):
            tot[c] += sp.summation(row[c] - (n - 1), (j_, 0, N_ - 1))
    for c in range(2):
        tot[c] += last[c] - (n - 1)
    target = bmul(n * (n + 1) / 2, p["c1V"])
    return beq(bideg(*tot), target)


def computed_W_factors(cfg, n, j):
    p = pic(cfg)
    tw = bmul(cfg.twist(n), p["P"])
    first = badd(bmul(j, p["K"]), bmul(n - 2 * j, p["L2"]), tw)
    second = badd(bmul(j, p["K"]), p["K1"], bmul(n - 2 * j - 1, p["L1"]), tw)
    last = badd(bmul(sp.Rational(1, 2) * n, p["K"]), tw)
    return [first, second], last


def it_A06(cfg):
    rows, last = computed_W_factors(cfg, n_, j_)
    prows, plast = printed_W_entries(m_, n_, j_)
    return all(beq(a, b) for a, b in zip(rows, prows)) and beq(last, plast)


def _nonneg_coeffs(expr, vars_):
    p = sp.Poly(sp.expand(expr), *vars_)
    return all(c >= 0 for c in p.coeffs())


def it_A07(cfg):
    mu, io, sg, ta = sp.symbols("mu iota sigma tau", nonnegative=True)
    off = cfg.hyp_offset
    # chart A: m = 1+mu, j = iota, n = 2 iota + 2 + sigma (j < n/2, n even)
    # chart B: m = 1+mu, j = iota, n = 3m + off + tau     (hypothesis)
    charts = [{m_: 1 + mu, j_: io, n_: 2 * io + 2 + sg},
              {m_: 1 + mu, j_: io, n_: 3 * (1 + mu) + off + ta}]
    # UPDATE 1: factors derived from the active parameters, every coordinate
    rows, last = computed_W_factors(cfg, n_, j_)
    entries = [c for row in rows for c in row] + list(last)
    cert = True
    for ent in entries:
        cert &= any(_nonneg_coeffs(ent.subs(ch, simultaneous=True), (mu, io, sg, ta))
                    for ch in charts)
    grid = True
    for m in range(1, 13):
        for n in range(2, 81, 2):
            if not cfg.hyp(n, m):
                continue
            for j in range(n // 2):
                rws, lst = computed_W_factors(cfg, sp.Integer(n), sp.Integer(j))
                vals = [x.subs(m_, m) for row in rws for x in row] + [x.subs(m_, m) for x in lst]
                grid &= all(v >= 0 for v in vals)
    return bool(cert and grid)


def it_A08(cfg):
    # Pic P(V) = Z xi + Pic S, elements (xi-coefficient, bidegree)
    n = n_
    veronese = (n, (0, 0))
    from_W = (0, (cfg.twist(n), cfg.twist(n)))
    segre = (0, (1, 1))
    total = (veronese[0] + from_W[0] + segre[0],
             tuple(veronese[1][c] + from_W[1][c] + segre[1][c] for c in range(2)))
    O1_E = (1, (1, 1))   # O_{P(V (x) P)}(1) = O_{P(V)}(1) (x) pi^* P
    target = (n * O1_E[0], tuple(n * x for x in O1_E[1]))
    return sp.expand(total[0] - target[0]) == 0 and all(
        sp.expand(total[1][c] - target[1][c]) == 0 for c in range(2))


def it_A09(cfg):
    z0, z1, w0, w1, z, w = sp.symbols("z0 z1 w0 w1 z w")
    ok = True
    for r, t in ((1, 1), (2, 3), (3, 0), (0, 2)):
        Fm = sum((i + 2 * k + 1) * z0 ** i * z1 ** (r - i) * w0 ** k * w1 ** (t - k)
                 for i in range(r + 1) for k in range(t + 1))
        for m in range(1, 5):
            G = sp.expand(Fm.subs({z0: z0 ** m, z1: z1 ** m, w0: w0 ** m, w1: w1 ** m},
                                  simultaneous=True))
            P = sp.Poly(G, z0, z1, w0, w1)
            ok &= all(e[0] + e[1] == m * r and e[2] + e[3] == m * t for e in P.monoms())
    for m in range(1, 7):
        cnt = 1
        for var, c in ((z, 2), (w, 3)):
            p = sp.Poly(var ** m - c, var)
            sqf = sp.quo(p, sp.gcd(p, p.diff(var)))
            cnt *= sqf.degree()
        ok &= cnt == m * m
    return bool(ok)


def it_F01(cfg):
    ok = all(z.abs2() == ONE for z in UNITY24)
    c = ONE + Q8.rat(2) * I_
    c2 = c.abs2()
    for m in (1, 2, 3, 4, 6, 8, 12, 24):
        x = c ** m
        roots = [c * z for z in UNITY24 if z ** m == ONE]
        ok &= len(set(roots)) == m and all(y ** m == x for y in roots)
        avg = sum(((ONE + y.abs2()) for y in roots), ZERO) * Q8.rat(Fraction(1, m))
        # |x|^(2/m) is the positive m-th root of |x|^2; c2 > 0 and c2^m = |x|^2
        ok &= real_sign(c2) > 0 and c2 ** m == x.abs2()
        ok &= avg == ONE + c2
    return bool(ok)


def _cplx(name):
    a, b = sp.symbols(name + "_re " + name + "_im", real=True)
    return a + sp.I * b


def _herm(r, name):
    H = sp.zeros(r, r)
    for p in range(r):
        H[p, p] = sp.Symbol(f"{name}{p}{p}", real=True)
        for q in range(p + 1, r):
            z = _cplx(f"{name}{p}{q}")
            H[p, q] = z
            H[q, p] = sp.conjugate(z)
    return H


def _gen(r, c, name):
    return sp.Matrix(r, c, lambda p, q: _cplx(f"{name}{p}{q}"))


def it_F02(cfg):
    ok = True
    for r in (2, 3):
        H = _herm(r, "H")
        q = lambda v: sp.expand((v.H * H * v)[0])
        e = [sp.Matrix([1 if t == k else 0 for t in range(r)]) for k in range(r)]
        for jx in range(r):
            for kx in range(r):
                if jx == kx:
                    continue
                re_ = q(e[jx] + e[kx]) - q(e[jx]) - q(e[kx])
                im_ = q(e[jx]) + q(e[kx]) - q(e[jx] + sp.I * e[kx])
                ok &= sp.expand(re_ - 2 * sp.re(H[jx, kx])) == 0
                ok &= sp.expand(im_ - 2 * sp.im(H[jx, kx])) == 0
        v = _gen(r, 1, "v")
        ok &= sp.expand(sp.im(q(v))) == 0
    return bool(ok)


z_, zb_ = sp.symbols("zeta zetab")


def _metric_jet(r):
    """h(zeta, zetab) = I + Hermitian jets of order 2 and 3 (normal at 0)."""
    H20, H21, H30 = _gen(r, r, "P"), _gen(r, r, "Q"), _gen(r, r, "S")
    H11 = _herm(r, "C")
    hm = (sp.eye(r) + H20 * z_ ** 2 + H20.H * zb_ ** 2 + H11 * z_ * zb_
          + H21 * z_ ** 2 * zb_ + H21.H * z_ * zb_ ** 2 + H30 * z_ ** 3 + H30.H * zb_ ** 3)
    return hm


def _at0(X):
    return X.subs({z_: 0, zb_: 0})


def it_F03(cfg):
    r = 2
    hm = _metric_jet(r)
    s0, s1, s2 = _gen(r, 1, "a"), _gen(r, 1, "b"), _gen(r, 1, "c")
    s = s0 + s1 * z_ + s2 * z_ ** 2
    sbar = (s0.H + s1.H * zb_ + s2.H * zb_ ** 2)      # s^dagger as function of zetab
    norm2 = (sbar * hm * s)[0]
    lhs = sp.expand(_at0(sp.diff(norm2, z_, zb_)))
    ok = _at0(hm) == sp.eye(r)
    ok &= _at0(hm.diff(z_)) == sp.zeros(r, r) and _at0(hm.diff(zb_)) == sp.zeros(r, r)
    C = -_at0(hm.diff(z_).diff(zb_))
    theta = _at0(hm).inv() * _at0(hm.diff(z_))     # Chern connection h^{-1} dh at 0
    Dps = _at0(s.diff(z_)) + theta * _at0(s)
    rhs = sp.expand((Dps.H * Dps)[0] - (s0.H * C * s0)[0])
    return bool(ok and sp.expand(lhs - rhs) == 0)


def it_F04(cfg):
    r = 2
    hm = _metric_jet(r)
    adj = hm.adjugate()
    det = hm.det()
    hdual = (adj / det).T     # dual metric (h^{-1})^T
    ok = sp.simplify(_at0(hdual) - sp.eye(r)) == sp.zeros(r, r)
    ok &= sp.simplify(_at0(hdual.diff(z_))) == sp.zeros(r, r)
    ok &= sp.simplify(_at0(hdual.diff(zb_))) == sp.zeros(r, r)
    C = -_at0(hm.diff(z_).diff(zb_))
    Cd = -_at0(hdual.diff(z_).diff(zb_)).applyfunc(sp.simplify)
    ok &= sp.expand(Cd + C.T) == sp.zeros(r, r)
    v = _gen(r, 1, "v")
    vb = v.applyfunc(sp.conjugate)
    ok &= sp.expand((v.H * Cd * v)[0] + (vb.H * C * vb)[0]) == 0
    return bool(ok)


def it_F05(cfg):
    r = 2
    H = _herm(r, "H")
    T, w, c, dd = _gen(r, r, "T"), _gen(r, 1, "w"), _gen(r, 1, "c"), _gen(r, 1, "d")
    ok = sp.expand(((T * w).H * H * (T * w))[0] - (w.H * (T.H * H * T) * w)[0]) == 0
    ok &= sp.expand((c.H * H * c - dd.H * H * dd)[0]
                    - ((c - dd).H * H * c + dd.H * H * (c - dd))[0]) == 0
    return bool(ok)


def it_O01(cfg):
    w, wb = sp.symbols("w wb")
    u = sp.Function("u")(z_, zb_)
    phi = u * w * wb
    hol, anti = (z_, w), (zb_, wb)
    L = sp.Matrix(2, 2, lambda p, q: sp.diff(phi, hol[p], anti[q])).subs({w: 1, wb: 1})
    want = sp.Matrix([[u.diff(z_, zb_), u.diff(z_)], [u.diff(zb_), u]])
    ok = sp.simplify(L - want) == sp.zeros(2, 2)
    det = sp.expand(L.det())
    ok &= sp.expand(det - (u * u.diff(z_, zb_) - u.diff(z_) * u.diff(zb_))) == 0
    ok &= sp.simplify(sp.diff(sp.log(u), z_, zb_) - det / u ** 2) == 0
    return bool(ok)


def it_O02(cfg):
    g, c = _cplx("g"), _cplx("c")
    ue, uep = sp.symbols("u_e u_ep", positive=True)

    def herm_line(alpha, beta, base):   # h(alpha e, beta e) = alpha conj(beta) h(e,e)
        return alpha * sp.conjugate(beta) * base
    ok = sp.expand(herm_line(g, g, ue) - sp.Abs(g) ** 2 * ue) == 0
    gr, gi = sp.symbols("g_re g_im", real=True)
    ok &= sp.simplify(sp.expand_log(sp.log((gr ** 2 + gi ** 2) * ue), force=True)
                      - sp.log(ue) - sp.expand_log(sp.log(gr ** 2 + gi ** 2), force=True)) == 0
    # isometry: h_U(e, e)(z) = h_V(T~e, T~e)(Tz), T~ e = c e'
    ok &= sp.expand(herm_line(c, c, uep) - sp.Abs(c) ** 2 * uep) == 0
    return bool(ok)


def mass_over_pi(cfg):
    b = sp.Integer(cfg.b)
    rr = sp.Symbol("r", positive=True)
    integral = sp.integrate(rr / (1 + rr ** 2) ** 2, (rr, 0, sp.oo))
    # i dz ^ dzb = (i * det[[1, i], [1, -i]]) dx ^ dy
    form = sp.I * sp.Matrix([[1, sp.I], [1, -sp.I]]).det()
    # density b/(1+r^2)^2 (i dz^dzb) = 2b/(1+r^2)^2 dx dy = 2b/(1+r^2)^2 r dr dtheta
    mass = form * b * 2 * sp.pi * integral
    return sp.nsimplify(mass / sp.pi), integral, form


def it_O03(cfg):
    b = sp.Integer(cfg.b)
    u0 = (1 + z_ * zb_) ** b
    dens = sp.simplify(sp.diff(sp.log(u0), z_, zb_))
    ok = sp.simplify(dens - b / (1 + z_ * zb_) ** 2) == 0
    mop, integral, form = mass_over_pi(cfg)
    ok &= form == 2 and integral == sp.Rational(1, 2)
    ok &= sp.simplify(4 * sp.pi * b * integral - 2 * sp.pi * b) == 0
    ok &= mop == PRINTED["mass_over_pi"]
    return bool(ok)


def it_O04(cfg):
    ok = True
    for size in (0, 1, 2):
        for perm in itertools.permutations(range(size)):
            cube = tuple(perm[perm[perm[i]]] for i in range(size))
            if cube == tuple(range(size)):
                ok &= perm == tuple(range(size))
    ok &= proj_orders(cfg) == (3, 3)
    AB = mmul(cfg.A, cfg.B)
    for X in (cfg.A, cfg.B):
        fps = fixed_points(IDM, X)
        if fps is None:
            return False
        ok &= all(ratio(mvec(AB, p), p) is None for p in fps)
    return bool(ok)


def it_X01(cfg):
    per_pair = [len(nd["points"] or []) for nd in nodes(cfg)]
    inter = 1 * 1 + 1 * 1
    g = len(cfg.graphs)
    ok = all(c == inter for c in per_pair) and sum(per_pair) == 6
    pa = (g - 1) * (g - 1)
    ok &= pa == 4 and pa == 0 * g + sum(per_pair) - g + 1
    return bool(ok)


def lambda_orders(cfg):
    if not all_pairs_complete(cfg):
        return "incomplete"
    return sorted([elem_order(l) if l is not None else None for l in node_lambdas(cfg)],
                  key=lambda x: (x is None, x or 0))


def min_common_b(cfg):
    """UPDATE 1: least b <= B_LIMIT with (M^{-1}N)^b = I for every pair."""
    Ts = [relative(nd) for nd in nodes(cfg)]
    if not Ts:
        return None
    powers = list(Ts)
    for b in range(1, B_LIMIT + 1):
        if all(meq(P, IDM) for P in powers):
            return b
        powers = [mmul(P, T) for P, T in zip(powers, Ts)]
    return None


def it_X02(cfg):
    return min_common_b(cfg) == PRINTED["b"] and lambda_orders(cfg) == [6, 6, 6, 6, 8, 8]


def range_thresholds(cfg):
    out = []
    for m in range(1, 13):
        found = None
        for n in range(2, 401, 2):
            good = True
            for j in range(n // 2):
                rows, _ = computed_W_factors(cfg, sp.Integer(n), sp.Integer(j))
                rows = [[x.subs(m_, m) for x in row] for row in rows]
                if any(x < 0 for row in rows for x in row):
                    good = False
                    break
            if good:
                found = n
                break
        out.append(found)
    return out


def it_X03(cfg, thresholds):
    hyp_least = [next((n for n in range(2, 401, 2) if cfg.hyp(n, m)), None) for m in range(1, 13)]
    ok = thresholds == hyp_least
    rows, _ = computed_W_factors(cfg, n_, sp.Integer(0))
    ok &= sp.expand(rows[1][1] - (n_ - 1 - 3 * m_)) == 0
    return bool(ok)


ITEMS = ["M01", "M02", "M03", "M04", "M05", "M06", "M07", "M08", "M09", "M10",
         "G01", "G02", "G03", "B01", "B02", "B03",
         "L01", "L02", "L03", "L04", "L05", "L06",
         "A01", "A02", "A03", "A04", "A05", "A06", "A07", "A08", "A09",
         "F01", "F02", "F03", "F04", "F05",
         "O01", "O02", "O03", "O04", "X01", "X02", "X03"]

CONTROLS = ["b-12", "s-conjugate", "range-n-ge-3m", "drop-gamma-B", "twist-P-n"]


def safe(fn, *args):
    try:
        return fn(*args)
    except Exception as exc:
        print(f"note: value {fn.__name__} raised {type(exc).__name__}: {exc}", file=sys.stderr)
        return None


def fmt(v):
    return "none" if v is None else str(v)


def run(control=None):
    cfg = Config(control)
    thresholds = safe(range_thresholds, cfg) or [None] * 12
    verdicts = {}
    for name in ITEMS:
        fn = globals()["it_" + name]
        try:
            res = fn(cfg, thresholds) if name == "X03" else fn(cfg)
            verdicts[name] = bool(res) is True
        except Exception as exc:   # an item that cannot be evaluated fails
            print(f"note: {name} raised {type(exc).__name__}: {exc}", file=sys.stderr)
            verdicts[name] = False
    lines = ["family050 canonical summary v1", f"source_commit {SOURCE_COMMIT}"]
    lines += [f"{n} {'holds' if verdicts[n] else 'fails'}" for n in ITEMS]
    o = safe(orders, cfg) or (None, None, None)
    po = safe(proj_orders, cfg) or (None, None)
    lines.append("value orders_A_B_AinvB " + ",".join(fmt(x) for x in o))
    lines.append("value projective_orders_A_B " + ",".join(fmt(x) for x in po))
    npts = safe(node_points, cfg)
    lines.append(f"value node_count {fmt(None if npts is None else len(npts))}")
    lo = safe(lambda_orders, cfg)
    lines.append("value node_lambda_orders " + ("none" if lo is None else lo if isinstance(lo, str) else ",".join(fmt(x) for x in lo)))
    lines.append(f"value min_common_b {fmt(safe(min_common_b, cfg))}")
    lines.append("value range_thresholds_m1_to_12 " + ",".join(fmt(x) for x in thresholds))
    lines.append("value sym_r_det_exponents_r1_to_8 "
                 + ",".join(fmt(x) for x in (safe(sym_det_exponents) or [None] * 8)))
    mres = safe(mass_over_pi, cfg)
    mop = None if mres is None else mres[0]
    lines.append(f"value mass_over_pi {mop if (mop is not None and mop.is_Integer) else 'none'}")
    lines.append("end")
    body = "".join(line + "\n" for line in lines)
    sys.stdout.write(body)
    sys.stdout.write(f"summary_sha256 = {hashlib.sha256(body.encode('utf-8')).hexdigest()}\n")
    failed = [n for n in ITEMS if not verdicts[n]]
    if failed:
        sys.stdout.write("failed items: " + ",".join(failed) + "\n")
        sys.stdout.write("RESULT: fails\n")
        return 1
    sys.stdout.write("RESULT: holds\n")
    return 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--negative-control", choices=CONTROLS, default=None)
    args = ap.parse_args(argv)
    code = run(args.negative_control)
    if args.negative_control is not None and code == 0:
        sys.stdout.write("negative control did not fail\n")
        return 2
    return code


if __name__ == "__main__":
    sys.exit(main())

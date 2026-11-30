#!/usr/bin/env python3
"""Exact algebra ledger for openai/math family 050.

Paper: "Ample rank-two bundles on the quadric surface without
Griffiths-positive metrics" (OpenAI, 24 September 2026), build/sections/,
openai/math commit fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb.

Every verdict is exact.  Algebraic numbers live in the degree-8 field
Q(i, sqrt2, sqrt3), implemented below with Fraction coordinates on the basis
sqrt2^a sqrt3^b i^c (a, b, c in {0, 1}).  Symbolic identities use sympy
exact cancellation (polynomials and rational functions over QQ).  No
floating point enters any verdict, and no verdict uses `assert`, so the
negative controls behave the same under `python3 -O`.

Usage:
    python3 check.py
    python3 check.py --negative-control <name>
"""

from __future__ import annotations

import argparse
import hashlib
import itertools
import math
import sys
from fractions import Fraction

import sympy as sp

SOURCE_COMMIT = "fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb"
PINNED_SUMMARY_SHA256 = (
    "4f395268c4716c0ed2200832a6a272f896e02c211ca60ed4201deb833a58aaff")

CONTROLS = {
    "b-12": "b = 12 in place of 24 (L_i = O(12) pulled back; lambda^b test)",
    "s-conjugate": "s replaced by its complex conjugate 1/2 + i(1+2sqrt2)/(2sqrt3)",
    "range-n-ge-3m": "Prop 3.1 range weakened from n-1 >= 3m to n >= 3m",
    "drop-gamma-B": "D = Gamma_I u Gamma_A (the graph of B omitted)",
    "twist-P-n": "W = Sym^n V (x) P^n in place of P^(n-1)",
}


# ---------------------------------------------------------------------------
# The field Q(i, sqrt2, sqrt3)
# ---------------------------------------------------------------------------

BASIS = [(a, b, c) for a in (0, 1) for b in (0, 1) for c in (0, 1)]


class QF:
    """Element of Q(sqrt2, sqrt3, i): sum of q * sqrt2^a sqrt3^b i^c."""

    __slots__ = ("c",)

    def __init__(self, coeffs=None):
        self.c = {k: Fraction(0) for k in BASIS}
        if coeffs:
            for k, v in coeffs.items():
                self.c[k] += Fraction(v)

    @staticmethod
    def rat(q):
        return QF({(0, 0, 0): q})

    def __add__(self, o):
        o = _qf(o)
        return QF({k: self.c[k] + o.c[k] for k in BASIS})

    __radd__ = __add__

    def __neg__(self):
        return QF({k: -self.c[k] for k in BASIS})

    def __sub__(self, o):
        return self + (-_qf(o))

    def __rsub__(self, o):
        return _qf(o) - self

    def __mul__(self, o):
        o = _qf(o)
        out = {k: Fraction(0) for k in BASIS}
        for (a1, b1, c1), x in self.c.items():
            if not x:
                continue
            for (a2, b2, c2), y in o.c.items():
                if not y:
                    continue
                f = x * y
                if a1 and a2:
                    f *= 2
                if b1 and b2:
                    f *= 3
                if c1 and c2:
                    f = -f
                out[(a1 ^ a2, b1 ^ b2, c1 ^ c2)] += f
        return QF(out)

    __rmul__ = __mul__

    def conj(self, which):
        """Field automorphism flipping sqrt2 (0), sqrt3 (1) or i (2)."""
        return QF({k: (-v if k[which] else v) for k, v in self.c.items()})

    def cc(self):
        """Complex conjugation (i -> -i), valid for the real embedding."""
        return self.conj(2)

    def inv(self):
        if self.is_zero():
            raise ZeroDivisionError("QF inverse of zero")
        prod = QF.rat(1)
        for mask in range(1, 8):
            g = self
            for w in range(3):
                if mask >> w & 1:
                    g = g.conj(w)
            prod = prod * g
        norm = self * prod
        q = norm.rational_value()
        if q is None or q == 0:
            raise ArithmeticError("norm is not a nonzero rational")
        return prod * QF.rat(1 / q)

    def __truediv__(self, o):
        return self * _qf(o).inv()

    def __rtruediv__(self, o):
        return _qf(o) * self.inv()

    def __pow__(self, k):
        if k < 0:
            return self.inv() ** (-k)
        out, base = QF.rat(1), self
        while k:
            if k & 1:
                out = out * base
            base = base * base
            k >>= 1
        return out

    def is_zero(self):
        return all(v == 0 for v in self.c.values())

    def __eq__(self, o):
        return (self - _qf(o)).is_zero()

    def __hash__(self):
        return hash(tuple(self.c[k] for k in BASIS))

    def rational_value(self):
        if all(v == 0 for k, v in self.c.items() if k != (0, 0, 0)):
            return self.c[(0, 0, 0)]
        return None

    def in_q_sqrt2(self):
        """Return (p, q) if self = p + q sqrt2 with p, q rational."""
        if all(v == 0 for k, v in self.c.items()
               if k not in ((0, 0, 0), (1, 0, 0))):
            return self.c[(0, 0, 0)], self.c[(1, 0, 0)]
        return None

    def __repr__(self):
        names = {(0, 0, 0): "1", (1, 0, 0): "r2", (0, 1, 0): "r3",
                 (1, 1, 0): "r6", (0, 0, 1): "i", (1, 0, 1): "i*r2",
                 (0, 1, 1): "i*r3", (1, 1, 1): "i*r6"}
        parts = [f"{v}*{names[k]}" for k, v in self.c.items() if v]
        return "(" + " + ".join(parts) + ")" if parts else "0"


def _qf(x):
    return x if isinstance(x, QF) else QF.rat(x)


ONE = QF.rat(1)
ZERO = QF.rat(0)
I_ = QF({(0, 0, 1): 1})
R2 = QF({(1, 0, 0): 1})
R3 = QF({(0, 1, 0): 1})


def sign_q_sqrt2(x: QF) -> int:
    """Exact sign of a real element p + q sqrt2 of Q(sqrt2)."""
    pq = x.in_q_sqrt2()
    if pq is None:
        raise ValueError("not in Q(sqrt2)")
    p, q = pq
    # sign of p + q sqrt2 via squares
    if q == 0:
        return (p > 0) - (p < 0)
    if p == 0:
        return (q > 0) - (q < 0)
    if (p > 0) == (q > 0):
        return 1 if p > 0 else -1
    # opposite signs: compare p^2 and 2 q^2
    if p * p > 2 * q * q:
        return 1 if p > 0 else -1
    if p * p < 2 * q * q:
        return 1 if q > 0 else -1
    return 0


def is_positive_real(x: QF) -> bool:
    """Positive real for an element of Q(sqrt2); False otherwise."""
    return x.in_q_sqrt2() is not None and sign_q_sqrt2(x) > 0


# 2x2 matrices over QF -------------------------------------------------------

def mat(a, b, c, d):
    return ((_qf(a), _qf(b)), (_qf(c), _qf(d)))


def mmul(X, Y):
    return tuple(tuple(sum((X[i][k] * Y[k][j] for k in range(2)), ZERO)
                       for j in range(2)) for i in range(2))


def mdet(X):
    return X[0][0] * X[1][1] - X[0][1] * X[1][0]


def mtr(X):
    return X[0][0] + X[1][1]


def minv(X):
    dt = mdet(X)
    return ((X[1][1] / dt, -X[0][1] / dt), (-X[1][0] / dt, X[0][0] / dt))


def mpow(X, k):
    out = mat(1, 0, 0, 1)
    for _ in range(k):
        out = mmul(out, X)
    return out


def meq(X, Y):
    return all(X[i][j] == Y[i][j] for i in range(2) for j in range(2))


def mscalar(X):
    return X[0][1].is_zero() and X[1][0].is_zero() and X[0][0] == X[1][1]


def mvec(X, v):
    return (X[0][0] * v[0] + X[0][1] * v[1], X[1][0] * v[0] + X[1][1] * v[1])


def parallel(v, w):
    return (v[0] * w[1] - v[1] * w[0]).is_zero()


IDM = mat(1, 0, 0, 1)
NEG_IDM = mat(-1, 0, 0, -1)


def order(X, limit=200, projective=False):
    """Least k >= 1 with X^k = I (or X^k scalar); None if none <= limit."""
    P = IDM
    for k in range(1, limit + 1):
        P = mmul(P, X)
        if (mscalar(P) if projective else meq(P, IDM)):
            return k
    return None


def roots_monic_quadratic(t1: QF, t0: QF, candidates):
    """Roots among `candidates` of x^2 - t1 x + t0 (exact)."""
    return [r for r in candidates if (r * r - t1 * r + t0).is_zero()]


def eigenvector(X, lam):
    """A nonzero vector v with X v = lam v (exact; X - lam has rank 1)."""
    a, b = X[0][0] - lam, X[0][1]
    c, d = X[1][0], X[1][1] - lam
    for v in ((b, -a), (d, -c)):
        if not (v[0].is_zero() and v[1].is_zero()):
            return v
    return (ONE, ZERO)


# ---------------------------------------------------------------------------
# Parameters (printed data) and controls
# ---------------------------------------------------------------------------

def zeta(n):
    """e^{2 pi i k/24} style roots in the field: primitive n-th root, n | 24."""
    z24 = (R2 * R3 + R2) / 4 + I_ * (R2 * R3 - R2) / 4  # e^{i pi/12}
    return z24 ** (24 // n)


def params(control=None):
    a = QF.rat(Fraction(1, 2)) + I_ * R3 / 2                 # e^{i pi/3}
    s = QF.rat(Fraction(1, 2)) - I_ * (1 + 2 * R2) / (2 * R3)
    if control == "s-conjugate":
        s = s.cc()
    p = {
        "a": a,
        "s": s,
        "b": 12 if control == "b-12" else 24,
        "graphs": ("I", "A") if control == "drop-gamma-B" else ("I", "A", "B"),
        # Prop 3.1 range: n even and n - 1 >= 3m + range_shift
        "range_shift": -1 if control == "range-n-ge-3m" else 0,
        "twist": (lambda n: n) if control == "twist-P-n" else (lambda n: n - 1),
    }
    p["A"] = mat(a, 0, 0, a.inv())
    p["B"] = mat(s, 1, R2 / 3, 1 - s)
    return p


# ---------------------------------------------------------------------------
# Items
# ---------------------------------------------------------------------------

def unit_roots():
    """All 24th roots of unity in the field (they all lie in it)."""
    z = zeta(24)
    return [z ** k for k in range(24)]


def item_M01(p):
    """a = e^{i pi/3} and s satisfy s(1-s) = 1 + sqrt2/3, a^{-1}s + a(1-s) = -sqrt2."""
    a, s = p["a"], p["s"]
    # a is the root of t^2 - t + 1 with Re a = 1/2 and Im a = sqrt3/2 > 0,
    # that is e^{i pi/3} (sqrt3 denotes the positive root).
    a_ok = ((a * a - a + 1).is_zero() and (a + a.cc()) / 2 == Fraction(1, 2)
            and (a - a.cc()) / (2 * I_) == R3 / 2)
    return a_ok and s * (1 - s) == 1 + R2 / 3 and a.inv() * s + a * (1 - s) == -R2


def item_M02(p):
    A, B = p["A"], p["B"]
    return (mdet(A) == 1 and mdet(B) == 1 and mtr(A) == 1 and mtr(B) == 1)


def item_M03(p):
    return mtr(mmul(minv(p["A"]), p["B"])) == -R2


def item_M04(p):
    A, B = p["A"], p["B"]
    AB = mmul(A, B)
    cayley = meq(tuple(tuple(A[i][j] + minv(A)[i][j] for j in range(2))
                       for i in range(2)), IDM)
    route = mtr(AB) == mtr(B) - mtr(mmul(minv(A), B))
    return mtr(AB) == 1 + R2 and cayley and route


def item_M05(p):
    """Characteristic polynomials and their printed roots (distinct)."""
    A, B = p["A"], p["B"]
    C = mmul(minv(A), B)
    e1 = QF.rat(Fraction(1, 2)) + I_ * R3 / 2
    e3 = (-R2 + I_ * R2) / 2                       # e^{3 i pi/4}
    ok = True
    for X, t1, pair in ((A, ONE, (e1, e1.cc())), (B, ONE, (e1, e1.cc())),
                        (C, -R2, (e3, e3.cc()))):
        ok &= mtr(X) == t1 and mdet(X) == 1
        ok &= all((r * r - t1 * r + 1).is_zero() for r in pair)
        ok &= not (pair[0] - pair[1]).is_zero()
    ok &= (e1 ** 6 == 1 and e1 ** 3 == -1 and e3 ** 8 == 1 and e3 ** 4 == -1)
    return ok


def orders(p):
    A, B = p["A"], p["B"]
    return (order(A), order(B), order(mmul(minv(A), B)))


def item_M06(p):
    return orders(p) == (6, 6, 8)


def item_M07(p):
    A, B = p["A"], p["B"]
    return meq(mpow(A, 3), NEG_IDM) and meq(mpow(B, 3), NEG_IDM)


def proj_orders(p):
    return (order(p["A"], projective=True), order(p["B"], projective=True))


def item_M08(p):
    return proj_orders(p) == (3, 3)


def item_M09(p):
    """AB: real trace > 2, det 1, disc > 0: two positive reciprocal eigenvalues."""
    AB = mmul(p["A"], p["B"])
    t, dt = mtr(AB), mdet(AB)
    if t.in_q_sqrt2() is None:
        return False
    disc = t * t - 4 * dt
    return (dt == 1 and sign_q_sqrt2(t - 2) > 0 and disc.in_q_sqrt2() is not None
            and sign_q_sqrt2(disc) > 0 and disc == 2 * R2 - 1)


def item_M10(p):
    """No common eigenline: eigenlines of A are e1, e2; B fixes neither, and
    no eigenvector of B (computed exactly) is an eigenvector of A."""
    A, B = p["A"], p["B"]
    a = p["a"]
    ok = not (a - a.inv()).is_zero()
    ok &= A[0][1].is_zero() and A[1][0].is_zero()
    e1, e2 = (ONE, ZERO), (ZERO, ONE)
    ok &= not parallel(mvec(B, e1), e1) and not parallel(mvec(B, e2), e2)
    lams = roots_monic_quadratic(mtr(B), mdet(B), unit_roots())
    ok &= len(lams) == 2
    for lam in lams:
        v = eigenvector(B, lam)
        ok &= parallel(mvec(B, v), v) and not parallel(mvec(A, v), v)
    return ok


# graphs and nodes -----------------------------------------------------------

def graph_mats(p):
    return {"I": IDM, "A": p["A"], "B": p["B"]}


def on_graph(M, x, y):
    return parallel(mvec(M, x), y)


def nodes(p):
    """[(M, N, x, y, lam)] for each pair of graphs and each fixed point x of
    M^{-1}N; lam with N x = lam M x."""
    G = graph_mats(p)
    out = []
    for M_name, N_name in itertools.combinations(p["graphs"], 2):
        M, N = G[M_name], G[N_name]
        T = mmul(minv(M), N)
        lams = roots_monic_quadratic(mtr(T), mdet(T), unit_roots())
        for lam in lams:
            x = eigenvector(T, lam)
            out.append((M_name, N_name, x, mvec(M, x), lam, T))
    return out


def pair_mats(p):
    """[(M_name, N_name, T = M^{-1}N)] for each pair of graphs."""
    G = graph_mats(p)
    return [(M_name, N_name, mmul(minv(G[M_name]), G[N_name]))
            for M_name, N_name in itertools.combinations(p["graphs"], 2)]


def nodes_complete(p):
    """Every pair contributes exactly two computed nodes: M^{-1}N has
    nonzero discriminant and both eigenvalues were found (exactly) among the
    24th roots of unity.  A pair whose eigenvalues leave the field makes
    every gluing verdict fail rather than silently dropping its nodes."""
    ns = nodes(p)
    for M_name, N_name, T in pair_mats(p):
        disc = mtr(T) * mtr(T) - 4 * mdet(T)
        here = [x for x in ns if x[0] == M_name and x[1] == N_name]
        if disc.is_zero() or len(here) != 2:
            return False
    return True


def mobius_multiplier(T, x):
    """Derivative of the projective map of T at its fixed point x."""
    (p_, q_), (r_, t_) = T
    if not x[0].is_zero():
        z = x[1] / x[0]                       # chart z = x1/x0
        den = p_ + q_ * z
    else:
        w = x[0] / x[1]                       # chart w = x0/x1
        den = r_ * w + t_
    return mdet(T) / (den * den)


def item_G01(p):
    """Each graph is cut out by w0 (Mz)_1 - w1 (Mz)_0, of bidegree (1,1);
    D = union of the graphs has bidegree (3,3)."""
    z0, z1, w0, w1 = sp.symbols("z0 z1 w0 w1")
    total = [0, 0]
    for name in p["graphs"]:
        M = graph_mats(p)[name]
        # sympy coefficients: we only need the monomial support, which is
        # determined by which entries are nonzero; build with symbols.
        c = [[sp.Symbol(f"m{i}{j}") if not M[i][j].is_zero() else 0
              for j in range(2)] for i in range(2)]
        Mz0 = c[0][0] * z0 + c[0][1] * z1
        Mz1 = c[1][0] * z0 + c[1][1] * z1
        g = sp.Poly(sp.expand(w0 * Mz1 - w1 * Mz0), z0, z1, w0, w1)
        degs = {(e[0] + e[1], e[2] + e[3]) for e in g.monoms()}
        if degs != {(1, 1)}:
            return False
        total[0] += 1
        total[1] += 1
    return tuple(total) == (3, 3)


def item_G02(p):
    """Each pair of graphs meets at exactly two points (eigenlines of
    M^{-1}N); the multiplier at each is the eigenvalue ratio, not 1."""
    ns = nodes(p)
    ok = True
    for M_name, N_name in itertools.combinations(p["graphs"], 2):
        here = [n for n in ns if n[0] == M_name and n[1] == N_name]
        ok &= len(here) == 2 and not parallel(here[0][2], here[1][2])
        for (_, _, x, y, lam, T) in here:
            other = [n[4] for n in here if not (n[4] - lam).is_zero()]
            if len(other) != 1:
                return False
            mult = mobius_multiplier(T, x)
            ok &= mult == other[0] / lam and not (mult - 1).is_zero()
            G = graph_mats(p)
            ok &= on_graph(G[M_name], x, y) and on_graph(G[N_name], x, y)
    return ok


def item_G03(p):
    """Six pairwise-distinct nodes, none on the third graph."""
    ns = nodes(p)
    G = graph_mats(p)
    if len(ns) != 6:
        return False
    for u, v in itertools.combinations(ns, 2):
        if parallel(u[2], v[2]) and parallel(u[3], v[3]):
            return False
    for (M_name, N_name, x, y, _, _) in ns:
        third = [g for g in p["graphs"] if g not in (M_name, N_name)]
        if any(on_graph(G[t], x, y) for t in third):
            return False
    return True


def lam_orders(p):
    out = []
    if not nodes_complete(p):
        return None
    for n in nodes(p):
        lam = n[4]
        out.append(next(k for k in range(1, 25) if lam ** k == 1))
    return sorted(out)


def item_B01(p):
    b = p["b"]
    o = orders(p)
    if None in o:
        return False
    return b == 24 and all(b % k == 0 for k in o) and math.lcm(*o) == 24


def item_B02(p):
    """At every node, N v = lam M v for v spanning x, and lam^b = 1, so the
    b-th tensor powers of N v and M v agree."""
    G = graph_mats(p)
    ns = nodes(p)
    if not nodes_complete(p):
        return False
    # both eigenvalues of each diagonalizable M^{-1}N at once: T^b = I
    ok = all(meq(mpow(T, p["b"]), IDM) for _, _, T in pair_mats(p))
    for (M_name, N_name, x, _, lam, _) in ns:
        Nv, Mv = mvec(G[N_name], x), mvec(G[M_name], x)
        ok &= (Nv[0] - lam * Mv[0]).is_zero() and (Nv[1] - lam * Mv[1]).is_zero()
        ok &= lam ** p["b"] == 1 and lam ** 24 == 1
    return ok


def item_B03(p):
    """Reversed pair: M v = lam^{-1} N v, and lam^{-b} = 1."""
    G = graph_mats(p)
    ok = nodes_complete(p)
    for (M_name, N_name, x, _, lam, _) in nodes(p):
        Nv, Mv = mvec(G[N_name], x), mvec(G[M_name], x)
        li = lam.inv()
        ok &= (Mv[0] - li * Nv[0]).is_zero() and (Mv[1] - li * Nv[1]).is_zero()
        ok &= li ** p["b"] == 1
    return ok


# local algebra (sympy, commutative ring with h a unit) -----------------------

d, h, k_, u1, u2, v_, al = sp.symbols("d h k u1 u2 v alpha")


def item_L01(p):
    """(u1, u2) with u2 = h u1 + k d equals u1 e + k f; det[e f] = d."""
    e, f = sp.Matrix([1, h]), sp.Matrix([0, d])
    lhs = u1 * e + k_ * f
    uniq = sp.Matrix.hstack(e, f).det()
    return sp.expand(lhs[0] - u1) == 0 and sp.expand(lhs[1] - (h * u1 + k_ * d)) == 0 \
        and sp.expand(uniq - d) == 0


def item_L02(p):
    """rho1(e)=1, rho2(e)=h; ker rho2 = <d e - h f> = <(d,0)>, ker rho1 = <f> =
    <(0,d)>; and (alpha v)(beta u1) = v u1 for beta = 1/alpha."""
    e, f = sp.Matrix([1, h]), sp.Matrix([0, d])
    kv = d * e - h * f
    ok = e[0] == 1 and e[1] == h
    ok &= sp.expand(kv[0] - d) == 0 and sp.expand(kv[1]) == 0
    ok &= f[0] == 0 and f[1] == d
    beta = 1 / al
    ok &= sp.simplify((al * v_) * (beta * u1) - v_ * u1) == 0
    return bool(ok)


def sym_monomials(r):
    """Sym^r V with V free on (E, F): symmetric powers as polynomials."""
    return r


E, Fv = sp.symbols("E F")


def item_L03(p):
    """k = d e - h f; (e, k) is a basis of V: det = -h."""
    M = sp.Matrix([[1, 0], [d, -h]])   # rows: e, k in basis (e, f)
    return sp.expand(M.det() + h) == 0


def item_L04(p):
    """(e^2, ke, k^2) is a basis of Sym^2 V: det in (e^2, ef, f^2) is -h^3."""
    K = d * E - h * Fv
    rows = [sp.Poly(sp.expand(x), E, Fv) for x in (E ** 2, K * E, K ** 2)]
    mons = [(2, 0), (1, 1), (0, 2)]
    M = sp.Matrix([[r.coeff_monomial(mn) for mn in mons] for r in rows])
    return sp.expand(M.det() + h ** 3) == 0


def item_L05(p):
    """kf = (d/h) ke - (1/h) k^2; and det of (kf, ke) in basis (ke, k^2) is 1/h."""
    K = d * E - h * Fv
    lhs = K * Fv
    rhs = (d / h) * K * E - (1 / h) * K ** 2
    ok = sp.simplify(sp.expand(lhs - rhs)) == 0
    M = sp.Matrix([[d / h, -1 / h], [1, 0]])
    ok &= sp.simplify(M.det() - 1 / h) == 0
    return bool(ok)


def symr_det_exponent(r):
    """Sym^r V: the monomials e^a k^(r-a) as a basis.  Return the exponent t
    with det = (-h)^t in the monomial basis e^a f^(r-a), or None."""
    K = d * E - h * Fv
    mons = [(a, r - a) for a in range(r + 1)]
    rows = [sp.Poly(sp.expand(E ** a * K ** (r - a)), E, Fv) for a, _ in mons]
    M = sp.Matrix([[row.coeff_monomial(mn) for mn in mons] for row in rows])
    dt = sp.factor(M.det())
    t = r * (r + 1) // 2
    if sp.expand(dt - (-h) ** t) == 0:
        return t
    return None


def item_L06(p):
    """For r = 1..8, k Sym^{r-1} V (monomials containing k) together with e^r
    is a basis of Sym^r V (determinant a power of the unit -h); and the
    quotient map Sym^r(rho2) (e -> h, f -> d) kills every monomial containing
    k and sends e^r to the unit h^r."""
    ok = all(symr_det_exponent(r) is not None for r in range(1, 9))
    K = d * E - h * Fv
    for r in range(1, 9):
        for a in range(r + 1):
            img = sp.expand((E ** a * K ** (r - a)).subs({E: h, Fv: d}, simultaneous=True))
            ok &= (img == 0) if a < r else (sp.expand(img - h ** r) == 0)
    return bool(ok)


# bidegrees -------------------------------------------------------------------

m, n, j, t_ = sp.symbols("m n j t", integer=True, nonnegative=True)


def bideg(x, y):
    return (sp.expand(x), sp.expand(y))


def add(*vs):
    return bideg(sum(v[0] for v in vs), sum(v[1] for v in vs))


def scale(c, v):
    return bideg(c * v[0], c * v[1])


def ndeg(p):
    return len(p["graphs"])


def pulled(p):
    """f_m^* of L1 = O(b,0), L2 = O(0,b), D = O(#graphs, #graphs)."""
    b, g = p["b"], ndeg(p)
    return {"L1": bideg(b * m, 0), "L2": bideg(0, b * m), "D": bideg(g * m, g * m)}


def kernels(p):
    q = pulled(p)
    K1 = add(q["L1"], scale(-1, q["D"]))
    K2 = add(q["L2"], scale(-1, q["D"]))
    return K1, K2, add(K1, K2), q


def eqv(u, v):
    return sp.expand(u[0] - v[0]) == 0 and sp.expand(u[1] - v[1]) == 0


def item_A01(p):
    K1, K2, _, q = kernels(p)
    ok = eqv(K1, (21 * m, -3 * m)) and eqv(K2, (-3 * m, 21 * m))
    # both quotient sequences give the same c1(V) = (21m, 21m)
    ok &= eqv(add(K1, q["L2"]), add(K2, q["L1"]))
    ok &= eqv(add(K1, q["L2"]), (21 * m, 21 * m))
    return ok


def item_A02(p):
    _, _, K, q = kernels(p)
    return eqv(K, (18 * m, 18 * m)) and eqv(q["D"], (3 * m, 3 * m))


def filtration(p, nn):
    """Iterate eq:symmetric-first and eq:symmetric-second on Sym^nn V
    (nn even), returning the line factors in order (bidegrees in m)."""
    K1, _, K, q = kernels(p)
    factors = []
    resid_twist, r = bideg(0, 0), nn       # residual = twist (x) Sym^r V
    while r >= 2:
        factors.append(add(resid_twist, scale(r, q["L2"])))            # first
        factors.append(add(resid_twist, K1, scale(r - 1, q["L1"])))    # second
        resid_twist, r = add(resid_twist, K), r - 2
    if r == 0:
        factors.append(resid_twist)
    else:
        return None
    return factors


def printed_factors(nn):
    """03-ampleness.tex:73-80 (untwisted, symbolic m)."""
    out = []
    for jj in range(nn // 2):
        out.append(bideg(18 * m * jj, 18 * m * jj + 24 * m * (nn - 2 * jj)))
        out.append(bideg(18 * m * jj + 24 * m * (nn - 2 * jj) - 3 * m,
                         18 * m * jj - 3 * m))
    out.append(bideg(9 * m * nn, 9 * m * nn))
    return out


def item_A03(p):
    """Iterated filtration of Sym^n V equals the printed list, n = 2..40,
    and K^j K1 L1~^{n-2j-1} = K^j L1~^{n-2j}(-D~) symbolically."""
    K1, _, K, q = kernels(p)
    ok = eqv(add(scale(j, K), K1, scale(n - 2 * j - 1, q["L1"])),
             add(scale(j, K), scale(n - 2 * j, q["L1"]), scale(-1, q["D"])))
    for nn in range(2, 41, 2):
        fl = filtration(p, nn)
        pf = printed_factors(nn)
        ok &= fl is not None and len(fl) == len(pf) and all(
            eqv(a_, b_) for a_, b_ in zip(fl, pf))
    return ok


def item_A04(p):
    """The computed filtration has n + 1 factors = rank Sym^n V, n = 2..40."""
    return all((fl := filtration(p, nn)) is not None and len(fl) == nn + 1
               for nn in range(2, 41, 2))


def item_A05(p):
    """Sum of printed factors = c1(Sym^n V) = n(n+1)/2 c1(V), with c1(V)
    computed from the quotient sequence K1 -> V -> L2~ (symbolic n = 2P)."""
    K1, _, _, q = kernels(p)
    c1V = add(K1, q["L2"])
    P = sp.Symbol("P", integer=True, positive=True)
    nn = 2 * P
    jj = sp.Symbol("jj", integer=True, nonnegative=True)
    f1 = (18 * m * jj, 18 * m * jj + 24 * m * (nn - 2 * jj))
    f2 = (18 * m * jj + 24 * m * (nn - 2 * jj) - 3 * m, 18 * m * jj - 3 * m)
    tot = []
    for c in range(2):
        s_ = sp.summation(f1[c] + f2[c], (jj, 0, P - 1)) + 9 * m * nn
        tot.append(sp.expand(s_))
    target = scale(nn * (nn + 1) / 2, c1V)
    return eqv(tuple(tot), target)


def twisted_printed(jj, nn):
    """03-ampleness.tex:115-117."""
    return [bideg(18 * m * jj + nn - 1, 18 * m * jj + 24 * m * (nn - 2 * jj) + nn - 1),
            bideg(18 * m * jj + 24 * m * (nn - 2 * jj) - 3 * m + nn - 1,
                  18 * m * jj - 3 * m + nn - 1),
            bideg(9 * m * nn + nn - 1, 9 * m * nn + nn - 1)]


def item_A06(p):
    """Factors of W = Sym^n V (x) P^{tw(n)} equal the printed bidegrees
    (symbolic m, n, j)."""
    K1, _, K, q = kernels(p)
    tw = p["twist"](n)
    P_ = bideg(tw, tw)
    ours = [add(scale(j, K), scale(n - 2 * j, q["L2"]), P_),
            add(scale(j, K), scale(n - 2 * j, q["L1"]), scale(-1, q["D"]), P_),
            add(scale(n / 2, K), P_)]
    return all(eqv(a_, b_) for a_, b_ in zip(ours, twisted_printed(j, n)))


def twisted_computed(p, jj, nn):
    """Factors of W = Sym^n V (x) P^{tw(n)} derived from the active
    parameters (kernels, pullbacks, twist), rows j-first, j-second, last."""
    _, _, K, q = kernels(p)
    tw = p["twist"](nn)
    P_ = bideg(tw, tw)
    return [add(scale(jj, K), scale(nn - 2 * jj, q["L2"]), P_),
            add(scale(jj, K), scale(nn - 2 * jj, q["L1"]), scale(-1, q["D"]), P_),
            add(scale(sp.Rational(1, 2) * nn, K), P_)]


def entries(p, jj, nn, mm):
    """All coordinates of the j-rows at (jj, nn, mm), and of the last row."""
    rows = twisted_computed(p, jj, nn)
    vals = [x.subs(m, mm) for f in rows[:2] for x in f]
    return vals, [x.subs(m, mm) for x in rows[2]]


def item_A07(p):
    """Nonnegativity of every coordinate of every factor of W for n even
    with n - 1 >= 3m + shift (the active hypothesis), 0 <= j < n/2: exact
    certificate for all parameters, and a grid m <= 12, n <= 80."""
    shift = p["range_shift"]
    ok = True
    # certificate: n = 2j + 2 + t (n - 2j >= 2, t >= 0), hypothesis slack
    # s = n - 1 - 3m - shift >= 0; each coordinate must equal c*s plus a
    # polynomial with nonnegative coefficients in (m, j, t), c in {0, 1}.
    sub_n = 2 * j + 2 + t_
    slack = sub_n - 1 - 3 * m - shift
    for f in twisted_computed(p, j, n)[:2]:
        for e_ in f:
            e2 = sp.expand(e_.subs(n, sub_n))
            good = False
            for c in (0, 1):
                rest = sp.Poly(sp.expand(e2 - c * slack), m, j, t_)
                if all(co >= 0 for co in rest.coeffs()):
                    good = True
            ok &= good
    # last row: n = 2 + t (n >= 2), both coordinates
    for e_ in twisted_computed(p, j, n)[2]:
        rest = sp.Poly(sp.expand(e_.subs(n, 2 + t_)), m, t_)
        ok &= all(co >= 0 for co in rest.coeffs())
    # grid under the active hypothesis
    for mm in range(1, 13):
        for nn in range(2, 81, 2):
            if nn - 1 < 3 * mm + shift:
                continue
            for jj in range(nn // 2):
                vals, last = entries(p, jj, nn, mm)
                ok &= all(v >= 0 for v in vals)
            ok &= all(v >= 0 for v in last)
    return bool(ok)


def range_thresholds(p):
    """For m = 1..12, the least even n whose computed factors of W are all
    nonnegative (None if none up to 400)."""
    out = []
    for mm in range(1, 13):
        found = None
        for nn in range(2, 401, 2):
            ok = True
            for jj in range(nn // 2):
                vals, last = entries(p, jj, nn, mm)
                if not all(v >= 0 for v in vals + last):
                    ok = False
                    break
            if ok:
                found = nn
                break
        out.append(found)
    return out


def item_A08(p):
    """Twist algebra in Pic P(V) = Z xi + Z^2: Veronese gives n xi; P(W) has
    O(1) = n xi + tw(n) P; Segre adds P; result n (xi + P) =
    O_{P(E_m)}(n) with O_{P(E_m)}(1) = xi + P.  The Veronese exponent n
    (ell -> ell^{(x) n}) is an input, not derived; this item is the
    bookkeeping of the P-exponents."""
    xi_n, P_n = n, p["twist"](n) + 1
    return sp.expand(xi_n - n * 1) == 0 and sp.expand(P_n - n * 1) == 0


def item_A09(p):
    """f_m^* O(r,t) = O(mr, mt) on generic bihomogeneous forms of bidegree
    (1,1), (2,1), (0,3) for m = 1, 2, 3, 5; deg f_m = m^2 as the number of
    distinct preimages of ([1:1],[1:1]) for every m | 24."""
    z0, z1, w0, w1, r, tt = sp.symbols("z0 z1 w0 w1 r tt")
    ok = True
    for mm in (1, 2, 3, 5):
        for rr, ttt in ((1, 1), (2, 1), (0, 3)):
            g = sum(sp.Symbol(f"c{a}{b}") * z0 ** a * z1 ** (rr - a) * w0 ** b * w1 ** (ttt - b)
                    for a in range(rr + 1) for b in range(ttt + 1))
            gp = sp.Poly(g.subs({z0: z0 ** mm, z1: z1 ** mm, w0: w0 ** mm, w1: w1 ** mm},
                                simultaneous=True), z0, z1, w0, w1)
            ok &= {(e[0] + e[1], e[2] + e[3]) for e in gp.monoms()} == {(mm * rr, mm * ttt)}
    for mm in (1, 2, 3, 4, 6, 8, 12, 24):
        roots = [x for x in unit_roots() if x ** mm == 1]
        # ordered pairs ([1:y1], [1:y2]) with y1^m = y2^m = 1, pairwise distinct
        pts = {(y1, y2) for y1 in roots for y2 in roots}
        ok &= len(roots) == mm and len(pts) == mm * mm
    return bool(ok)


# section 4 -------------------------------------------------------------------

def item_F01(p):
    """Trace example (04:198-204): (1/m) sum_{y^m = x} (1+|y|^2) = 1 + |x|^{2/m}
    for x = c^m, m | 24, c in {2+i, 3/5+4i/5, 7}; all branches of the root
    have |zeta|^2 = 1.  (The x = 0 value 1, from the root 0 of multiplicity
    m, is by hand: see the ledger.)"""
    ok = True
    for c in (2 + I_, QF.rat(Fraction(3, 5)) + I_ * Fraction(4, 5), QF.rat(7)):
        cc = (c * c.cc()).rational_value()
        for mm in (1, 2, 3, 4, 6, 8, 12, 24):
            x = c ** mm
            ys = [c * z for z in unit_roots() if z ** mm == 1]
            ok &= len(ys) == mm and all(y ** mm == x for y in ys)
            ok &= all((z * z.cc()) == 1 for z in unit_roots() if z ** mm == 1)
            tr = sum((1 + y * y.cc() for y in ys), ZERO) / mm
            # |x|^{2/m} is the positive m-th root of |x|^2 = cc^m: it is cc
            xx = (x * x.cc()).rational_value()
            ok &= cc > 0 and cc ** mm == xx and tr == 1 + cc
    return bool(ok)


def conj_vec(name, r):
    v = sp.Matrix([sp.Symbol(f"{name}{a}") for a in range(r)])
    vc = sp.Matrix([sp.Symbol(f"{name}{a}c") for a in range(r)])
    return v, vc


def herm(name, r):
    """Hermitian r x r matrix with real diagonal and conj off-diagonal."""
    H = sp.zeros(r, r)
    for a in range(r):
        H[a, a] = sp.Symbol(f"{name}{a}{a}", real=True)
        for b in range(a + 1, r):
            x, y = sp.symbols(f"{name}r{a}{b} {name}i{a}{b}", real=True)
            H[a, b] = x + sp.I * y
            H[b, a] = x - sp.I * y
    return H


def item_F02(p):
    """Polarization (04:274-277) with q(v) = v^* H v, r = 2, 3."""
    ok = True
    for r in (2, 3):
        H = herm("H", r)

        def q(v):
            return sp.expand((v.H * H * v)[0])
        for a in range(r):
            for b in range(r):
                if a == b:
                    continue
                ea, eb = sp.eye(r)[:, a], sp.eye(r)[:, b]
                re = q(ea + eb) - q(ea) - q(eb)
                im = q(ea) + q(eb) - q(ea + sp.I * eb)
                ok &= sp.expand(re - 2 * sp.re(H[a, b])) == 0
                ok &= sp.expand(im - 2 * sp.im(H[a, b])) == 0
    return bool(ok)


z, zb = sp.symbols("zeta zetab")


def normal_metric(r):
    """h = I + H20 z^2 + H02 zb^2 + H11 z zb + cubic terms (generic jets)."""
    h_ = sp.eye(r)
    syms = {}
    for tag, mon in (("A20", z ** 2), ("A02", zb ** 2), ("A11", z * zb),
                     ("A30", z ** 3), ("A21", z ** 2 * zb), ("A12", z * zb ** 2),
                     ("A03", zb ** 3)):
        Mx = sp.Matrix(r, r, lambda a, b: sp.Symbol(f"{tag}_{a}{b}"))
        syms[tag] = Mx
        h_ = h_ + Mx * mon
    return h_, syms


def item_F03(p):
    """04:42-48: at a normal point, d/dz d/dzb ||s||^2 = |D's|^2 - <C s, s>
    with C = -d^2 h/dz dzb (rank 2, generic jets, Wirtinger calculus)."""
    r = 2
    h_, syms = normal_metric(r)
    s0, s0c = conj_vec("s0_", r)
    s1, s1c = conj_vec("s1_", r)
    s2, s2c = conj_vec("s2_", r)
    s = s0 + s1 * z + s2 * z ** 2
    sc = s0c + s1c * zb + s2c * zb ** 2
    norm2 = (sc.T * h_ * s)[0]
    lhs = sp.diff(norm2, z, zb).subs({z: 0, zb: 0})
    C = -sp.diff(h_, z, zb).subs({z: 0, zb: 0})
    Dp = (sp.diff(s, z) + h_.inv() * sp.diff(h_, z) * s).subs({z: 0, zb: 0})
    Dpc = sp.diff(sc, zb).subs({z: 0, zb: 0})   # conj of D's at the normal point
    rhs = (Dpc.T * Dp)[0] - (s0c.T * C * s0)[0]
    return sp.expand(lhs - rhs) == 0


def item_F04(p):
    """Duality (04:50): the dual metric (h^T)^{-1} is normal at the same point
    and has curvature C^v = -C^T, so xi^* C^v xi = -(conj xi)^* C (conj xi)."""
    r = 2
    h_, _ = normal_metric(r)
    hd = (h_.T).inv()
    hd0 = hd.subs({z: 0, zb: 0})
    d1 = sp.diff(hd, z).subs({z: 0, zb: 0})
    d2 = sp.diff(hd, zb).subs({z: 0, zb: 0})
    C = -sp.diff(h_, z, zb).subs({z: 0, zb: 0})
    Cd = -sp.diff(hd, z, zb).subs({z: 0, zb: 0})
    ok = (hd0 - sp.eye(r)).is_zero_matrix and d1.is_zero_matrix and d2.is_zero_matrix
    ok &= sp.simplify(Cd + C.T).is_zero_matrix
    xi, xic = conj_vec("xi", r)
    lhs = (xic.T * Cd * xi)[0]
    rhs = -(xi.T * C * xic)[0]       # (conj xi)^* C (conj xi) = xi^T C xic
    ok &= sp.expand(lhs - rhs) == 0
    return bool(ok)


def item_F05(p):
    """04:102-105, 04:140-145 and 04:168-171: with t' = g t, a local root
    gamma of g (gamma^m = g) gives the scalar |gamma|^2, and
    (|gamma|^2)^m = |g|^2 (so |gamma|^2 = |g|^{2/m}); with v = T w,
    v^* H_m v = w^* (T^* H_m T) w, hence H'_m = |g|^{2/m} T^* H_m T; and
    c^*Hc - d^*Hd = (c-d)^* H c + d^* H (c-d)."""
    r = 2
    gam, gamc = sp.symbols("gamma gammac")
    ok0 = True
    for mm in range(1, 9):
        g_, gc_ = gam ** mm, gamc ** mm          # g = gamma^m, conj g = conj(gamma)^m
        ok0 &= sp.expand((gam * gamc) ** mm - g_ * gc_) == 0
    H = sp.Matrix(r, r, lambda a, b: sp.Symbol(f"H{a}{b}"))
    T = sp.Matrix(r, r, lambda a, b: sp.Symbol(f"T{a}{b}"))
    Tc = sp.Matrix(r, r, lambda a, b: sp.Symbol(f"T{a}{b}c"))
    w, wc = conj_vec("w", r)
    ok = ok0 and sp.expand((wc.T * Tc.T * H * T * w)[0] - ((Tc * wc).T * H * (T * w))[0]) == 0
    c, cc = conj_vec("c", r)
    dd, ddc = conj_vec("dd", r)
    lhs = (cc.T * H * c)[0] - (ddc.T * H * dd)[0]
    rhs = ((cc - ddc).T * H * c)[0] + (ddc.T * H * (c - dd))[0]
    ok &= sp.expand(lhs - rhs) == 0
    return bool(ok)


# section 5 -------------------------------------------------------------------

U = sp.Function("u")


def item_O01(p):
    """05:126-136: Levi matrix of u(z)|w|^2 at w = 1 is
    [[u_zzb, u_z], [u_zb, u]], its determinant is u u_zzb - u_z u_zb, and
    (log u)_zzb = (u u_zzb - u_z u_zb)/u^2."""
    w, wb = sp.symbols("w wb")
    u = U(z, zb)
    phi = u * w * wb
    L = sp.Matrix([[sp.diff(phi, a_, b_) for b_ in (zb, wb)] for a_ in (z, w)])
    L1 = L.subs({w: 1, wb: 1})
    target = sp.Matrix([[sp.diff(u, z, zb), sp.diff(u, z)],
                        [sp.diff(u, zb), u]])
    ok = sp.simplify(L1 - target).is_zero_matrix
    dt = sp.expand(L1.det())
    ok &= sp.expand(dt - (u * sp.diff(u, z, zb) - sp.diff(u, z) * sp.diff(u, zb))) == 0
    ok &= sp.simplify(sp.diff(sp.log(u), z, zb) - dt / u ** 2) == 0
    return bool(ok)


def item_O02(p):
    """05:173-176 and 05:200-206: a(z, w e) = u_e |w|^2 gives u_{g e} = |g|^2 u_e
    and log u_{ge} = log u_e + log|g|^2; the isometry condition gives
    u_e(z) = |c(z)|^2 u_{e'}(Tz)."""
    ue, g, gc, w, wc, c, cc, ue2 = sp.symbols("ue g gc w wc c cc ue2", positive=True)
    # a(z, w (g e)) = a(z, (w g) e) = ue |w g|^2
    a_val = ue * (w * g) * (wc * gc)
    u_ge = sp.simplify(a_val / (w * wc))
    ok = sp.simplify(u_ge - g * gc * ue) == 0
    ok &= sp.simplify(sp.expand_log(sp.log(u_ge), force=True)
                      - (sp.log(ue) + sp.log(g) + sp.log(gc))) == 0
    # isometry: the source squared norm a(z, w e(z)) = ue |w|^2 equals the
    # target squared norm a(Tz, w c e'(Tz)) = ue2 |w c|^2 for every w; the
    # coefficient of w wc then determines ue.
    W_, Wc_ = sp.symbols("W Wc")
    UE = sp.Symbol("UE")
    eq = sp.Poly(sp.expand(UE * W_ * Wc_ - ue2 * (W_ * c) * (Wc_ * cc)), W_, Wc_)
    sol = sp.solve(eq.coeff_monomial(W_ * Wc_), UE)
    ok &= len(sol) == 1 and sp.simplify(sol[0] - c * cc * ue2) == 0
    return bool(ok)


def item_O03(p):
    """05:222-243: u0 = |(1,z)|^{2b} = (1+|z|^2)^b; ddc log u0 has density
    b/(1+|z|^2)^2 against i dz^dzb; with i dz^dzb = 2 dx dy the mass is
    4 pi b int_0^oo r/(1+r^2)^2 dr = 2 pi b, positive."""
    bs = sp.Symbol("b", positive=True)
    # e(z) = (1, z)^{(x) b}: h0(e, e) = (|1|^2 + |z|^2)^b with the standard norm
    u0 = (1 * 1 + z * zb) ** bs
    dens = sp.simplify(sp.diff(sp.log(u0), z, zb) - bs / (1 + z * zb) ** 2)
    # i dz ^ dzb = 2 dx ^ dy: dz = dx + i dy, dzb = dx - i dy, coefficient of
    # dx ^ dy in dz ^ dzb is 1*(-i) - i*1 = -2i, times i gives 2
    wedge = sp.I * (1 * (-sp.I) - sp.I * 1)
    rr = sp.Symbol("r", positive=True)
    radial = sp.integrate(rr / (1 + rr ** 2) ** 2, (rr, 0, sp.oo))
    mass = wedge * 2 * sp.pi * bs * radial      # 2 dx dy, polar 2 pi r dr
    mass_b = mass.subs(bs, p["b"])
    return (dens == 0 and sp.expand(wedge - 2) == 0
            and sp.simplify(radial - sp.Rational(1, 2)) == 0
            and sp.simplify(mass - 2 * sp.pi * bs) == 0
            and sp.simplify(mass_b - 48 * sp.pi) == 0)


def mass_over_pi(p):
    """mu_0(P1)/pi at the active b: (i dz^dzb -> 2 dx dy) * 2 pi b *
    int_0^oo r/(1+r^2)^2 dr, divided by pi (computed by sympy)."""
    rr = sp.Symbol("r", positive=True)
    radial = sp.integrate(rr / (1 + rr ** 2) ** 2, (rr, 0, sp.oo))
    val = sp.nsimplify(2 * 2 * sp.pi * p["b"] * radial / sp.pi)
    return int(val) if val.is_integer else str(val)


def item_O04(p):
    """05:280-287: an order-3 map permutes a set of at most two points
    trivially (all permutations enumerated); B, A have projective order 3;
    and no eigenline of A or of B is an eigenline of T = AB."""
    ok = True
    for size in (1, 2):
        for perm in itertools.permutations(range(size)):
            cube = tuple(perm[perm[perm[i]]] for i in range(size))
            if cube == tuple(range(size)):
                ok &= perm == tuple(range(size))
    ok &= proj_orders(p) == (3, 3)
    A, B = p["A"], p["B"]
    T = mmul(A, B)
    lines = [(ONE, ZERO), (ZERO, ONE)]
    lams = roots_monic_quadratic(mtr(B), mdet(B), unit_roots())
    ok &= len(lams) == 2
    lines += [eigenvector(B, lam) for lam in lams]
    ok &= all(not parallel(mvec(T, v), v) for v in lines)
    return bool(ok)


# observations ------------------------------------------------------------------

def item_X01(p):
    """Consistency of 'exactly six nodes': Gamma_M . Gamma_N = (1,1).(1,1) = 2
    per pair, and p_a of a (3,3) curve is (3-1)(3-1) = 4 = sum g_i + #nodes -
    #components + 1 = 0 + 6 - 3 + 1."""
    g = ndeg(p)
    pairs = g * (g - 1) // 2
    inter = 1 * 1 + 1 * 1
    nn = len(nodes(p))
    pa = (g - 1) * (g - 1)
    return inter * pairs == nn and pa == 0 + nn - g + 1 and g == 3 and nn == 6


def min_common_b(p):
    """Least b <= 199 with (M^{-1}N)^b = I for every pair (so lambda^b = 1
    at every node, all eigenvalues at once); None if there is none."""
    Ts = [T for _, _, T in pair_mats(p)]
    powers = [IDM for _ in Ts]
    for b in range(1, 200):
        powers = [mmul(P_, T) for P_, T in zip(powers, Ts)]
        if all(meq(P_, IDM) for P_ in powers):
            return b
    return None


def item_X02(p):
    """The least b >= 1 with lambda^b = 1 at all six nodes is 24 (so the
    printed b is the least exponent for which this gluing works)."""
    return (nodes_complete(p) and min_common_b(p) == 24 == p["b"]
            and lam_orders(p) == [6, 6, 6, 6, 8, 8])


def item_X03(p):
    """Sharpness of the range for this argument: for m = 1..12 the least even
    n with all filtration factors of W nonnegative is the least even n with
    n - 1 >= 3m + shift (the printed hypothesis); the binding entry is the
    j = 0 second factor, second coordinate n - 1 - 3m."""
    shift = p["range_shift"]
    printed = []
    for mm in range(1, 13):
        nn = 2
        while nn - 1 < 3 * mm + shift:
            nn += 2
        printed.append(nn)
    binding = sp.expand(twisted_computed(p, 0, n)[1][1] - (n - 1 - 3 * m)) == 0
    return range_thresholds(p) == printed and binding


ITEMS = [
    ("M01", item_M01), ("M02", item_M02), ("M03", item_M03), ("M04", item_M04),
    ("M05", item_M05), ("M06", item_M06), ("M07", item_M07), ("M08", item_M08),
    ("M09", item_M09), ("M10", item_M10),
    ("G01", item_G01), ("G02", item_G02), ("G03", item_G03),
    ("B01", item_B01), ("B02", item_B02), ("B03", item_B03),
    ("L01", item_L01), ("L02", item_L02), ("L03", item_L03), ("L04", item_L04),
    ("L05", item_L05), ("L06", item_L06),
    ("A01", item_A01), ("A02", item_A02), ("A03", item_A03), ("A04", item_A04),
    ("A05", item_A05), ("A06", item_A06), ("A07", item_A07), ("A08", item_A08),
    ("A09", item_A09),
    ("F01", item_F01), ("F02", item_F02), ("F03", item_F03), ("F04", item_F04),
    ("F05", item_F05),
    ("O01", item_O01), ("O02", item_O02), ("O03", item_O03), ("O04", item_O04),
    ("X01", item_X01), ("X02", item_X02), ("X03", item_X03),
]

EXPECTED = {name: "holds" for name, _ in ITEMS}


def fmt_list(xs):
    return ",".join("none" if x is None else str(x) for x in xs)


def value_lines(p):
    o = orders(p)
    po = proj_orders(p)
    b0 = min_common_b(p)
    return [
        f"value orders_A_B_AinvB {fmt_list(o)}",
        f"value projective_orders_A_B {fmt_list(po)}",
        f"value node_count {len(nodes(p))}",
        f"value node_lambda_orders {fmt_list(lam_orders(p)) if lam_orders(p) is not None else 'incomplete'}",
        f"value min_common_b {b0 if b0 is not None else 'none'}",
        f"value range_thresholds_m1_to_12 {fmt_list(range_thresholds(p))}",
        f"value sym_r_det_exponents_r1_to_8 {fmt_list(symr_det_exponent(r) for r in range(1, 9))}",
        f"value mass_over_pi {mass_over_pi(p)}",
    ]


def run(control=None):
    p = params(control)
    lines = ["family050 canonical summary v1", f"source_commit {SOURCE_COMMIT}"]
    verdicts = {}
    for name, fn in ITEMS:
        try:
            res = fn(p)
        except (ZeroDivisionError, ArithmeticError, ValueError, StopIteration):
            res = False
        verdicts[name] = "holds" if res else "fails"
        lines.append(f"{name} {verdicts[name]}")
    lines += value_lines(p)
    lines.append("end")
    text = "\n".join(lines) + "\n"
    digest = hashlib.sha256(text.encode()).hexdigest()
    return text, digest, verdicts


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--negative-control", choices=sorted(CONTROLS))
    args = ap.parse_args(argv)
    text, digest, verdicts = run(args.negative_control)
    sys.stdout.write(text)
    print(f"summary_sha256 = {digest}")
    ok = verdicts == EXPECTED and digest == PINNED_SUMMARY_SHA256
    if args.negative_control:
        print(f"control {args.negative_control}: {CONTROLS[args.negative_control]}")
        failed = [k for k, v in verdicts.items() if v != "holds"]
        print("failed items: " + (" ".join(failed) if failed else "none"))
        ok = False if failed else ok
    if verdicts == EXPECTED and digest != PINNED_SUMMARY_SHA256 and not args.negative_control:
        print("ERROR: summary hash differs from the pinned hash", file=sys.stderr)
    print("RESULT: " + ("holds" if ok else "fails"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

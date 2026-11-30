#!/usr/bin/env python3
"""Independent exact checker for family 118 (bin-packing parameter chain).

Written from the TeX sources in this directory only (openai/math commit
fd4aeeb, "Additive hardness and unbounded configuration gaps in bin
packing").  All verdicts use exact arithmetic: Python integers,
fractions.Fraction, and sympy expressions that reduce to 0 or polynomials
whose coefficients are all nonnegative after an explicit shift of the
variables to their lower bounds.  No assert statements are used, so the
behaviour is identical under python -O.

Usage:
    python independent_check.py [--negative-control NAME]
"""

import argparse
import hashlib
import itertools
import sys
import time
from fractions import Fraction

import sympy as sp

SOURCE_COMMIT = "fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb"

CONTROLS = (
    "drop-Tm-Um-equation",
    "row-threshold-72K",
    "K-without-c-plus-one",
    "mu-scale-ten",
    "R-factor-one",
)

# ---------------------------------------------------------------------------
# Subclasses, roles and the hand-typed coefficient matrix (instance.tex:290-307)
# ---------------------------------------------------------------------------

SUBCLASSES = ("Tp", "Tm", "Srow", "Zanc", "Yanc", "Up", "Um", "Waux",
              "DM", "DG", "FT", "FM", "FG")
ROLE_OF = {"Tp": "X", "Tm": "X", "Srow": "X", "Zanc": "A", "Yanc": "A",
           "Up": "U", "Um": "U", "Waux": "U", "DM": "D", "DG": "D",
           "FT": "F", "FM": "F", "FG": "F"}
ROLES = ("X", "A", "U", "D", "F")
LABELLED_ROLES = ("X", "A", "D")

# Rows are delta_0 .. delta_9; columns follow SUBCLASSES.
#                 Tp Tm Sr Za Ya Up Um Wa DM DG FT FM FG
DELTA_TYPED = (
    (4, 4, 4, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1),   # 5N_X - sum
    (-1, -1, -1, 4, 4, -1, -1, -1, -1, -1, -1, -1, -1),  # 5N_A - sum
    (-1, -1, -1, -1, -1, 4, 4, 4, -1, -1, -1, -1, -1),   # 5N_U - sum
    (-1, -1, -1, -1, -1, -1, -1, -1, 4, 4, -1, -1, -1),  # 5N_D - sum
    (-1, -1, -1, -1, -1, -1, -1, -1, -1, -1, 4, 4, 4),   # 5N_F - sum
    (1, 1, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0),            # Tp+Tm-FT
    (0, 0, 0, 1, 0, 0, 0, 0, 0, 0, -1, -1, 0),           # Zanc-FT-FM
    (0, 0, 0, 0, 0, 1, 1, 0, 0, 0, -1, -1, 0),           # Up+Um-FT-FM
    (0, 0, 0, 0, 0, 0, 0, 0, 1, 0, -1, -1, 0),           # DM-FT-FM
    (0, 1, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0),            # Tm-Um
)

# Table patterns typed from instance.tex:171-174 (X, A, U, D, F).
TABLE_PATTERNS = (
    ("Tp", "Zanc", "Up", "DM", "FT"),
    ("Tm", "Zanc", "Um", "DM", "FT"),
    ("Srow", "Zanc", "Up", "DM", "FM"),
    ("Srow", "Yanc", "Waux", "DG", "FG"),
)

P0 = 100 ** 11


# ---------------------------------------------------------------------------
# Configuration (negative controls modify exactly one hypothesis each)
# ---------------------------------------------------------------------------

class Config:
    def __init__(self, control):
        self.control = control
        rows = [list(r) for r in DELTA_TYPED]
        if control == "drop-Tm-Um-equation":
            rows = rows[:9]
        self.delta = rows

    def K(self, c):
        if self.control == "K-without-c-plus-one":
            return 25 * c * (1 + 5 * P0)
        return 25 * (c + 1) * (1 + 5 * P0)

    def d_lower_over_K(self, rho):
        """Lower bound on d/K from instance.tex:35."""
        if self.control == "row-threshold-72K":
            return Fraction(72)
        return max(Fraction(72), Fraction(120) / rho)

    def R(self, P, n, K):
        if self.control == "R-factor-one":
            return P + n * K + 1
        return 100 * (P + n * K + 1)

    def gamma(self):
        return sp.Rational(1, 1000 * P0)

    def mu(self, Qn):
        if self.control == "mu-scale-ten":
            return self.gamma() / (10 * Qn)
        return self.gamma() / (1000 * Qn)

    def nu(self, Qn):
        return self.mu(Qn) / 1000

    def p_score(self, s):
        k = SUBCLASSES.index(s)
        return sum(100 ** j * row[k] for j, row in enumerate(self.delta))


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

class Item:
    def __init__(self):
        self.ok = True
        self.notes = []

    def check(self, cond, msg=""):
        if not cond:
            self.ok = False
            if len(self.notes) < 5:
                self.notes.append(msg)
        return cond


def fmt(x):
    if isinstance(x, sp.Basic):
        x = sp.Rational(x)
        x = Fraction(int(x.p), int(x.q))
    if isinstance(x, int):
        return str(x)
    x = Fraction(x)
    if x.denominator == 1:
        return str(x.numerator)
    return "%d/%d" % (x.numerator, x.denominator)


def is_zero(expr):
    return sp.simplify(sp.expand(expr)) == 0


def nonneg_poly(expr, gens, strict=False):
    """Certificate: expr is a rational function of gens whose numerator
    and denominator both have only nonnegative coefficients (and the
    denominator a positive constant term).  Then expr >= 0 for all
    gens >= 0; with strict=True the numerator also needs a positive
    constant term, giving expr > 0."""
    expr = sp.together(sp.expand(expr))
    num, den = sp.fraction(expr)
    num = sp.expand(num)
    den = sp.expand(den)
    for sign in (1, -1):
        pn = sp.Poly(sign * num, *gens, domain="QQ")
        pd = sp.Poly(sign * den, *gens, domain="QQ")
        if all(c >= 0 for c in pd.coeffs()) and pd.coeff_monomial(1) > 0:
            if all(c >= 0 for c in pn.coeffs()):
                if not strict or pn.coeff_monomial(1) > 0:
                    return True
    return False


# ---------------------------------------------------------------------------
# Toy grid (trees and positions built as nested dicts)
# ---------------------------------------------------------------------------

def build_tree(Ds, L, root_left, lam):
    def make(a, b, depth):
        node = {"cell": (a, b), "depth": depth, "children": []}
        if depth < L:
            ell = depth + 1
            for j in range(1, Ds + 1):
                ca = a + 4 * j * lam[ell]
                cb = a + (4 * j + 1) * lam[ell]
                node["children"].append(make(ca, cb, ell))
        return node
    return make(Fraction(root_left), Fraction(root_left + 1), 0)


def walk(node):
    yield node
    for ch in node["children"]:
        yield from walk(ch)


class Toy:
    def __init__(self, Ds, L, R, m):
        self.Ds, self.L, self.R, self.m = Ds, L, R, m
        self.g = Fraction(1, 16 * (R + 1) ** m)
        W = 100 * (Ds + 1)
        self.W = W
        self.lam = {ell: self.g / W ** ell for ell in range(1, L + 1)}
        self.Delta = self.lam[L] / 10
        self.plus = build_tree(Ds, L, 0, self.lam)
        self.minus = build_tree(Ds, L, 4, self.lam)
        self.positions = [(e, j) for e in range(1, m + 1)
                          for j in range(1, R + 1)]
        self.theta = {e: (R + 1) ** (e - 1) - 1 for e in range(1, m + 1)}
        self.H = {(e, j): j * (R + 1) ** (e - 1) - 1
                  for (e, j) in self.positions}
        self.b = {r: Fraction(1, 2) + self.g * self.H[r]
                  for r in self.positions}
        self.beta = {e: self.g * self.theta[e] for e in range(1, m + 1)}
        self.jobs = {r: (self.b[r] - self.Delta, self.b[r])
                     for r in self.positions}
        self.D_geom = 160 * (R + 1) ** m * W ** L


_TOYS = None


def toys():
    global _TOYS
    if _TOYS is None:
        _TOYS = [Toy(Ds, L, R, m)
                 for Ds in (1, 2, 3) for L in (1, 2, 3)
                 for R in (1, 2, 3) for m in (1, 2, 3)]
    return _TOYS


# ---------------------------------------------------------------------------
# Symbolic inventory (instance.tex:190-271)
# ---------------------------------------------------------------------------

d_, R_, Vp_, Vm_, P_ = sp.symbols("d R Vp Vm P")

GRAPHS = {
    "K4": ([1, 2, 3, 4], [(1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]),
    "P3": ([1, 2, 3], [(1, 2), (2, 3)]),
    "K3+K1": ([1, 2, 3, 4], [(1, 2), (1, 3), (2, 3)]),
    "K1,4": ([1, 2, 3, 4, 5], [(1, 2), (1, 3), (1, 4), (1, 5)]),
}


def inventory(graph):
    V, E = graph
    lab = {s: {} for s in SUBCLASSES if ROLE_OF[s] in LABELLED_ROLES}
    glob = {}
    tplus, tminus, t, J = {}, {}, {}, {}
    for v in V:
        nR = sum(R_ for e in E if v in e)          # |R_v|
        tplus[v] = d_ * Vp_ + P_
        tminus[v] = d_ * Vm_
        t[v] = tplus[v] + tminus[v]
        J[v] = d_ * nR
        lab["Tp"][v] = tplus[v]
        lab["Tm"][v] = tminus[v]
        lab["Srow"][v] = 2 * d_ * nR
        lab["Zanc"][v] = t[v] + d_ * nR            # |B_v|
        lab["Yanc"][v] = d_ * nR
        lab["DM"][v] = t[v] + J[v]
        lab["DG"][v] = J[v]
    glob["Up"] = sum(tplus[v] + J[v] for v in V)
    glob["Um"] = sum(tminus[v] for v in V)
    glob["Waux"] = sum(2 * d_ * R_ for _e in E)
    glob["FT"] = sum(t[v] for v in V)
    glob["FM"] = sum(J[v] for v in V)
    glob["FG"] = sum(J[v] for v in V)
    N = {}
    for s in SUBCLASSES:
        N[s] = sum(lab[s].values()) if s in lab else glob[s]
    B = sum(t[v] + 2 * J[v] for v in V)
    return dict(V=V, E=E, lab=lab, N=N, B=B, t=t, J=J,
                tplus=tplus, tminus=tminus)


SHIFT = {d_: 1 + sp.Symbol("d1"), R_: 1 + sp.Symbol("r1"),
         Vp_: 2 + sp.Symbol("vp2"), Vm_: 2 + sp.Symbol("vm2"),
         P_: 1 + sp.Symbol("p1")}
SHIFT_GENS = [sp.Symbol(n) for n in ("d1", "r1", "vp2", "vm2", "p1")]


def cert_inventory(expr, strict=False):
    return nonneg_poly(expr.subs(SHIFT), SHIFT_GENS, strict)


# ---------------------------------------------------------------------------
# Five-multisets as count vectors
# ---------------------------------------------------------------------------

def count_vectors(total, parts):
    if parts == 1:
        yield (total,)
        return
    for first in range(total + 1):
        for rest in count_vectors(total - first, parts - 1):
            yield (first,) + rest


# ---------------------------------------------------------------------------
# Auxiliary tree of the competing-trees lemma (trees.tex:56-130)
# ---------------------------------------------------------------------------

RED, BLUE = 1, 2


def build_aux_tree(d):
    parent = [-1]
    depth = [0]
    color = [0]
    quota = {}
    dup_quota = False
    leaves = [0]
    h = 0
    for _phase in range(2 * d - 1):
        N = len(leaves)
        new_leaves = []
        for i, u in enumerate(leaves, start=1):
            ell = h + i
            if ell in quota:
                dup_quota = True
            quota[ell] = 2 ** (i - 1)
            M = 2 ** i
            cont = 1 + sum(2 ** (j - 1) for j in range(i + 1, N + 1))
            for s in range(M):
                prev = u
                for _step in range(i):
                    parent.append(prev)
                    depth.append(depth[prev] + 1)
                    color.append(0)
                    prev = len(parent) - 1
                color[prev] = RED if s < M // 2 else BLUE
                endpoint = prev
                if i < N:
                    for _c in range(cont):
                        prev = endpoint
                        for _step in range(N - i):
                            parent.append(prev)
                            depth.append(depth[prev] + 1)
                            color.append(0)
                            prev = len(parent) - 1
                        new_leaves.append(prev)
                else:
                    new_leaves.append(endpoint)
        h += N
        leaves = new_leaves
    return dict(parent=parent, depth=depth, color=color, quota=quota,
                dup_quota=dup_quota, leaves=leaves, L=h)


_AUX = {}


def aux_tree(d):
    if d not in _AUX:
        _AUX[d] = build_aux_tree(d)
    return _AUX[d]


# ---------------------------------------------------------------------------
# Items
# ---------------------------------------------------------------------------

def item_G01(cfg, values):
    it = Item()
    it.check(P0 == 100 ** 11)
    bound = 4 * sum(100 ** j for j in range(10))
    for s in SUBCLASSES:
        it.check(abs(cfg.p_score(s)) <= bound, s)
    it.check(bound < P0)
    values["primary_abs_bound"] = str(bound)
    return it


def item_G02(cfg, values):
    it = Item()
    K0 = cfg.K(0)
    it.check(K0 == 25 * (1 + 5 * P0), "K(0)")
    it.check(125 * 10 ** 22 <= K0 < 126 * 10 ** 22, "1.25e24 range")
    c = sp.Symbol("c")
    it.check(is_zero(cfg.K(c) - 25 * (c + 1) * (1 + 5 * P0)), "K(c)")
    values["K_c0"] = str(K0)
    return it


def item_G03(cfg, values):
    it = Item()
    out = []
    for rho in (Fraction(1, 8), Fraction(1, 96)):
        lb = cfg.d_lower_over_K(rho)
        # The bound must satisfy both requirements of instance.tex:35
        # and equal one of them (it is their maximum).
        it.check(lb >= 72 and lb >= Fraction(120) / rho, "rho=%s" % rho)
        it.check(lb in (Fraction(72), Fraction(120) / rho))
        out.append("rho=%s:%s" % (fmt(rho), fmt(lb)))
    # 120K/rho >= 72K  <=>  rho <= 5/3   (rho > 0)
    rho = sp.Symbol("rho", positive=True)
    # (120/rho - 72) * rho = 72 (5/3 - rho), and rho > 0
    it.check(is_zero((120 / rho - 72) * rho - 72 * (sp.Rational(5, 3) - rho)))
    for num in range(1, 41):
        for den in range(1, 13):
            r = Fraction(num, den)
            it.check((Fraction(120) / r >= 72) == (r <= Fraction(5, 3)))
    values["d_min_over_K"] = " ".join(out)
    return it


def item_G04(cfg, values):
    it = Item()
    Ds, y = sp.symbols("Ds y")
    it.check(nonneg_poly((100 * (Ds + 1) - (4 * Ds + 1)).subs(Ds, 1 + y),
                         [y], strict=True), "4Ds+1<100(Ds+1)")
    it.check(nonneg_poly((sp.Rational(1, 25)
                          - (4 * Ds + 1) / (100 * (Ds + 1))).subs(Ds, 1 + y),
                         [y], strict=True), "ratio<1/25")
    # g <= 1/32: with R = 1 + r, X = (R+1)^(m-1) = 1 + x (m >= 1)
    r, x = sp.symbols("r x")
    it.check(nonneg_poly(16 * (r + 2) * (1 + x) - 32, [r, x]), "g<=1/32")
    it.check(Fraction(1, 32) / 25 < Fraction(1, 10), "g/25<1/10")
    for T in toys():
        it.check(T.g <= Fraction(1, 32))
        it.check((4 * T.Ds + 1) * T.lam[1] < T.g / 25)
    return it


def item_G05(cfg, values):
    it = Item()
    R, X = sp.symbols("R X")     # X = (R+1)^(e-1)
    j = sp.Symbol("j")
    H = lambda jj, XX: jj * XX - 1
    theta_e = X - 1
    X_next = (R + 1) * X
    theta_next = X_next - 1
    it.check(is_zero(H(j + 1, X) - H(j, X) - X), "within edge")
    it.check(is_zero(H(1, X_next) - H(R, X) - X), "across boundary")
    it.check(is_zero(X - (theta_e + 1)), "X = theta+1")
    it.check(is_zero(theta_next - theta_e - R * X), "theta step")
    it.check(is_zero(R * X - (H(R, X) + 1)), "= H_{e,R}+1")
    return it


def item_G06(cfg, values):
    it = Item()
    for R in range(1, 6):
        for m in range(1, 5):
            pos = [(e, j) for e in range(1, m + 1) for j in range(1, R + 1)]
            theta = {e: (R + 1) ** (e - 1) - 1 for e in range(1, m + 1)}
            H = {(e, j): j * (R + 1) ** (e - 1) - 1 for (e, j) in pos}
            for r in pos:
                for rp in pos:
                    if rp > r:
                        it.check(H[rp] - H[r] >= theta[r[0]] + 1)
            for e in range(1, m + 1):
                for f in range(e + 1, m + 1):
                    it.check(theta[f] - theta[e] >= H[(e, R)] + 1)
                    if f == e + 1:
                        it.check(theta[f] - theta[e] == H[(e, R)] + 1)
    return it


def item_G07(cfg, values):
    it = Item()
    R, X = sp.symbols("R X")   # X = (R+1)^(m-1) >= 1
    x, r = sp.symbols("x r")
    expr = (R + 1) * X - (R * X - 1)
    it.check(nonneg_poly(expr.subs({R: 1 + r, X: 1 + x}), [r, x], strict=True))
    for T in toys():
        top = T.R * (T.R + 1) ** (T.m - 1) - 1
        for rr in T.positions:
            it.check(0 <= T.H[rr] <= top < (T.R + 1) ** T.m)
            it.check(Fraction(1, 2) <= T.b[rr] < Fraction(9, 16))
    return it


def item_G08(cfg, values):
    it = Item()
    Ds, y, g = sp.symbols("Ds y g", positive=True)
    lam1 = g / (100 * (Ds + 1))
    it.check(is_zero(lam1 + 2 * (lam1 / 10) - sp.Rational(6, 5) * lam1))
    expr = (sp.Rational(3, 500) - sp.Rational(6, 5) / (100 * (Ds + 1))).subs(Ds, 1 + y)
    it.check(nonneg_poly(expr, [y]), "6/5 lam1 <= 3g/500")
    it.check(Fraction(3, 500) < 1, "3g/500 < g")
    for T in toys():
        g_, D = T.g, T.Delta
        it.check(D < g_ <= Fraction(1, 16))
        it.check(T.lam[1] + 2 * D < g_)
        for ell in range(1, T.L + 1):
            lm = T.lam[ell]
            it.check(D <= lm / 10)
            it.check(lm + D <= Fraction(11, 10) * lm < 3 * lm)
        it.check(T.lam[1] + D < g_ - D)
    return it


_TOY_CELLS = [0]


def item_G09(cfg, values):
    it = Item()
    total = 0
    for T in toys():
        nodes = []
        for tree in (T.plus, T.minus):
            root = tree["cell"]
            for nd in walk(tree):
                nodes.append(nd)
                a, b = nd["cell"]
                for ch in nd["children"]:
                    ca, cb = ch["cell"]
                    it.check(a <= ca and cb <= b, "child in parent")
                if nd["depth"] > 0:
                    it.check(root[0] <= a and b <= root[0] + Fraction(1, 10),
                             "first tenth")
        total += len(nodes)
        it.check(T.minus["cell"][0] - T.plus["cell"][1] == 3, "root gap")
        for ell in range(1, T.L + 1):
            cells = sorted(nd["cell"] for nd in nodes if nd["depth"] == ell)
            for (a1, b1), (a2, b2) in zip(cells, cells[1:]):
                gap = a2 - b1
                it.check(gap >= 3 * T.lam[ell], "depth gap")
                it.check(gap > T.lam[ell] + T.Delta, "depth gap strict")
        jobs = sorted(T.jobs.values())
        for (a1, b1), (a2, b2) in zip(jobs, jobs[1:]):
            gap = a2 - b1
            it.check(gap >= T.g - T.Delta, "job gap")
            it.check(gap > T.lam[1] + T.Delta, "job gap strict")
        tests = [nd["cell"] for nd in nodes if nd["depth"] == T.L]
        tests += list(T.jobs.values())
        tests.sort()
        for (a1, b1), (a2, b2) in zip(tests, tests[1:]):
            it.check(a1 < b1 and b1 <= a2, "half-open disjoint")
    values["toy_cells"] = "81 %d" % total
    return it


def item_C01(cfg, values):
    it = Item()
    for name, G in GRAPHS.items():
        inv = inventory(G)
        V, E = G
        for v in V:
            deg = sum(1 for e in E if v in e)
            it.check(cert_inventory(inv["t"][v] - P_ - 2 * d_), name)
            it.check(is_zero(inv["J"][v] - d_ * R_ * deg), name)
            it.check(cert_inventory((inv["t"][v] + inv["J"][v] - P_)
                                    - (2 * d_ + inv["J"][v])), name)
        n = len(V)
        for k in range(n + 1):
            it.check(cert_inventory(inv["N"]["Up"] - d_ * k), name)
            it.check(cert_inventory(inv["N"]["Um"] - d_ * (n - k)), name)
    return it


def item_C02(cfg, values):
    it = Item()
    for name, G in GRAPHS.items():
        inv = inventory(G)
        B = inv["B"]
        for role in ROLES:
            tot = sum(inv["N"][s] for s in SUBCLASSES if ROLE_OF[s] == role)
            it.check(is_zero(tot - B), name + role)
        it.check(is_zero(sum(inv["J"].values()) - 2 * d_ * len(G[1]) * R_))
        for v in G[0]:
            for role in LABELLED_ROLES:
                tot = sum(inv["lab"][s][v] for s in SUBCLASSES
                          if ROLE_OF[s] == role)
                it.check(is_zero(tot - (inv["t"][v] + 2 * inv["J"][v])))
    return it


def item_C03(cfg, values):
    it = Item()
    for name, G in GRAPHS.items():
        inv = inventory(G)
        n, m = len(G[0]), len(G[1])
        t = d_ * (Vp_ + Vm_) + P_
        it.check(is_zero(inv["B"] - (n * t + 4 * d_ * m * R_)), name)
    return it


def item_E01(cfg, values):
    it = Item()
    mx = max(abs(c) for row in cfg.delta for c in row)
    it.check(mx <= 4)
    # consistency of the typed role rows with the role definitions
    for j, role in enumerate(ROLES):
        for k, s in enumerate(SUBCLASSES):
            it.check(cfg.delta[j][k] == 5 * (ROLE_OF[s] == role) - 1)
    values["max_abs_coefficient"] = str(mx)
    return it


_MS = {}


def multisets(cfg):
    key = len(cfg.delta)
    if key not in _MS:
        rows = cfg.delta
        p = [cfg.p_score(s) for s in SUBCLASSES]
        out = []
        for vec in count_vectors(5, 13):
            totals = tuple(sum(c * row[k] for k, c in enumerate(vec) if c)
                           for row in rows)
            ps = sum(c * p[k] for k, c in enumerate(vec) if c)
            out.append((vec, totals, ps))
        _MS[key] = out
    return _MS[key]


def item_E02(cfg, values):
    it = Item()
    ms = multisets(cfg)
    role = [t for _v, tot, _p in ms for t in tot[:5]]
    sub = [t for _v, tot, _p in ms for t in tot[5:]]
    it.check(min(role) >= -5 and max(role) <= 20)
    it.check(min(sub) >= -5 and max(sub) <= 5)
    it.check(all(abs(t) < 100 for _v, tot, _p in ms for t in tot))
    values["total_ranges"] = "role %d %d sub %d %d" % (
        min(role), max(role), min(sub), max(sub))
    return it


def item_E03(cfg, values):
    it = Item()
    ms = multisets(cfg)
    for _v, tot, ps in ms:
        it.check((ps == 0) == all(t == 0 for t in tot))
    values["five_multisets"] = str(len(ms))
    return it


def vec_of(pattern):
    return tuple(pattern.count(s) for s in SUBCLASSES)


def item_E04(cfg, values):
    it = Item()
    zero = {vec for vec, _t, ps in multisets(cfg) if ps == 0}
    table = {vec_of(pat) for pat in TABLE_PATTERNS}
    it.check(zero == table, "zero-score set != table")
    values["zero_score_multisets"] = str(len(zero))
    return it


def item_E05(cfg, values):
    it = Item()
    for pat in TABLE_PATTERNS:
        for role, s in zip(ROLES, pat):
            it.check(ROLE_OF[s] == role)
        vec = vec_of(pat)
        for row in cfg.delta:
            it.check(sum(c * row[k] for k, c in enumerate(vec)) == 0)
    return it


def item_E06(cfg, values):
    it = Item()
    Qn = sp.Symbol("Qn", positive=True)
    y = sp.Symbol("y")
    gam, mu, nu = cfg.gamma(), cfg.mu(Qn), cfg.nu(Qn)
    lhs = gam * P0 + mu * 2 * Qn + nu * 6
    printed = (sp.Rational(1, 1000) + sp.Rational(2, 10 ** 6 * P0)
               + sp.Rational(6, 10 ** 9 * P0) / Qn)
    it.check(is_zero(lhs - printed), "printed bound")
    it.check(nonneg_poly((sp.Rational(1, 30) - lhs).subs(Qn, 3 + y), [y],
                         strict=True), "< 1/30")
    it.check(Fraction(1, 5) - Fraction(1, 30) == Fraction(1, 6))
    it.check(Fraction(1, 5) + Fraction(1, 30) == Fraction(7, 30))
    return it


def item_E07(cfg, values):
    it = Item()
    Qn = sp.Symbol("Qn", positive=True)
    y = sp.Symbol("y")
    gam, mu, nu = cfg.gamma(), cfg.mu(Qn), cfg.nu(Qn)
    ratio = (10 * Qn * mu + 30 * nu) / gam
    it.check(is_zero(ratio - (sp.Rational(1, 100)
                              + sp.Rational(3, 100000) / Qn)), "ratio")
    it.check(nonneg_poly((1 - ratio).subs(Qn, 3 + y), [y], strict=True), "<1")
    r2 = sp.simplify(30 * nu / mu)
    it.check(r2 == sp.Rational(3, 100) and r2 < 1)
    values["scale_ratios"] = fmt(r2)
    return it


def item_E08(cfg, values):
    it = Item()
    for name, G in GRAPHS.items():
        inv = inventory(G)
        prim = sum(inv["N"][s] * cfg.p_score(s) for s in SUBCLASSES)
        it.check(is_zero(prim), name + " primary")
        sec = 0
        for v in G[0]:
            cnt = {role: sum(inv["lab"][s][v] for s in SUBCLASSES
                             if ROLE_OF[s] == role) for role in LABELLED_ROLES}
            sec += 3 ** v * (cnt["X"] + cnt["D"] - 2 * cnt["A"])
        it.check(is_zero(sec), name + " secondary")
    return it


def item_E09(cfg, values):
    it = Item()
    for n in range(1, 8):
        for vX, vD, vA in itertools.product(range(1, n + 1), repeat=3):
            s = 3 ** vX + 3 ** vD - 2 * 3 ** vA
            if s <= 0:
                it.check(vX <= vA and vD <= vA)
            it.check((s == 0) == (vX == vD == vA))
    return it


def item_N01(cfg, values):
    it = Item()
    W, Y = sp.symbols("W Y", positive=True)      # Y = (R+1)^m
    L, ell, n = sp.symbols("L ell n", integer=True, positive=True)
    Dgeom = 160 * Y * W ** L
    g = 1 / (16 * Y)
    lam = g * W ** (-ell)
    Delta = g * W ** (-L) / 10
    simp = lambda e: sp.simplify(sp.powsimp(sp.expand(e), force=True))
    it.check(simp(g * Dgeom - 10 * W ** L) == 0, "g")
    it.check(simp(lam * Dgeom - 10 * W ** (L - ell)) == 0, "lambda")
    it.check(simp(Delta * Dgeom - 1) == 0, "Delta")
    Qn = 3 ** n
    ratio = 10 ** 9 * P0 * Qn            # D_size / D_geom
    it.check(simp(cfg.gamma() * ratio - 10 ** 6 * 3 ** n) == 0, "gamma")
    it.check(simp(cfg.mu(Qn) * ratio - 1000) == 0, "mu")
    it.check(simp(cfg.nu(Qn) * ratio - 1) == 0, "nu")
    return it


def as_frac(x):
    x = sp.Rational(x)
    return Fraction(int(x.p), int(x.q))


def item_N02(cfg, values):
    it = Item()
    for T in toys():
        Dg = T.D_geom
        coords = set([Fraction(0), Fraction(1), Fraction(-1), T.Delta])
        for tree in (T.plus, T.minus):
            for nd in walk(tree):
                for x in nd["cell"]:
                    coords.add(x)
                    coords.add(-x)
        coords.update(T.lam.values())
        for rr in T.positions:
            e = rr[0]
            a, b = T.jobs[rr]
            coords.update([a, b, -a, -b, T.b[rr], -T.b[rr] - T.beta[e],
                           T.beta[e], T.beta[e] + T.Delta])
        for x in coords:
            it.check((x * Dg).denominator == 1, "coordinate")
    for n in range(1, 6):
        Qn = 3 ** n
        gam = as_frac(cfg.gamma())
        mu = as_frac(cfg.mu(Qn))
        nu = as_frac(cfg.nu(Qn))
        for Dg in sorted(set(T.D_geom for T in toys())):
            Dsize = 10 ** 9 * P0 * 3 ** n * Dg
            it.check(nu * Dsize == Dg, "nu D_size")
            qs = [0] + [3 ** v for v in range(1, n + 1)] \
                + [-2 * 3 ** v for v in range(1, n + 1)]
            for s in SUBCLASSES:
                p = cfg.p_score(s)
                for q in qs:
                    val = (Fraction(1, 5) + gam * p + mu * q) * Dsize
                    it.check(val.denominator == 1, "size")
    return it


def item_L01(cfg, values):
    it = Item()
    c = sp.Symbol("c")
    it.check(is_zero(25 * c + 5 * (25 * c * P0) - 25 * c * (1 + 5 * P0)))
    it.check(nonneg_poly(cfg.K(c) - 25 * c * (1 + 5 * P0), [c], strict=True),
             "< K")
    return it


def item_L02(cfg, values):
    it = Item()
    A = [(i, 1 + i // 2) for i in range(6)]      # (id, label)
    Rr = [(i, 1 + i // 2) for i in range(6)]
    matchings = []

    def rec(ai, used, pairs):
        if ai == len(A):
            matchings.append(list(pairs))
            return
        rec(ai + 1, used, pairs)
        for (ri, rl) in Rr:
            if ri not in used and rl <= A[ai][1]:
                pairs.append((A[ai], (ri, rl)))
                rec(ai + 1, used | {ri}, pairs)
                pairs.pop()
    rec(0, frozenset(), [])
    for M in matchings:
        mA = {a[0] for a, _r in M}
        mR = {r[0] for _a, r in M}
        for h in range(0, 4):
            S = set(range(1, h + 1))
            OA = sum(1 for (i, l) in A if l in S and i not in mA)
            Or = sum(1 for (i, l) in Rr if l in S and i not in mR)
            Er = sum(1 for a, r in M if r[1] in S and a[1] not in S)
            it.check(Er == OA - Or and Er <= OA)
    values["conservation_matchings"] = str(len(matchings))
    return it


def item_F01(cfg, values):
    it = Item()
    b, z, D, lU, lD = sp.symbols("b z Delta lU lD")
    for short in (0, 1):
        w_row = b - D * short
        total = w_row + (-z) + (-lU) + (-lD) + 0
        h = b - D * short - lU - lD
        it.check(is_zero(total - (h - z)))
        it.check(nonneg_poly(b - h, [D, lU, lD]))
    return it


def item_F02(cfg, values):
    it = Item()
    grid = [Fraction(k, 4) for k in range(0, 9)]
    agrid = [Fraction(k, 8) for k in range(-2, 19)]
    ind = lambda c: 1 if c else 0
    for h in grid:
        for b in grid:
            if h > b:
                continue
            for a in agrid:
                it.check(ind(h <= a) == ind(b <= a) + ind(h <= a < b))
    return it


def item_F03(cfg, values):
    it = Item()
    br, brp, bf, be, D = sp.symbols("b_r b_rp beta_f beta_e Delta")
    for short in (0, 1):
        for nonpermit in (0, 1):
            row = brp - D * short
            key = -br - be
            glob = bf + D * nonpermit
            total = row + key + glob + 0 + 0
            lhs = brp - br + bf - be + D * (nonpermit - short)
            it.check(is_zero(total - lhs))
    return it


def item_F04(cfg, values):
    it = Item()
    cases = 0
    for T in toys():
        D, g = T.Delta, T.g
        edges = range(1, T.m + 1)
        for r in T.positions:
            e = r[0]
            for rp in T.positions:
                for f in edges:
                    for sh in (0, 1):
                        for npm in (0, 1):
                            cases += 1
                            S = (T.b[rp] - T.b[r] + T.beta[f] - T.beta[e]
                                 + D * (npm - sh))
                            if rp > r or f > e:
                                it.check(S >= g - D and g - D > 0)
                            if S <= 0:
                                it.check(rp <= r and f <= e)
                            if rp == r and f == e:
                                it.check((S <= 0) == (sh == 1 or npm == 0))
                            if S <= 0 and sh == 0 and rp == r:
                                it.check(f < e or (f == e and npm == 0))
    values["key_cases"] = str(cases)
    return it


def item_T01(cfg, values):
    it = Item()
    i, j = sp.symbols("i j", integer=True, positive=True)
    s = sp.summation(2 ** (j - 1), (j, 1, i))
    it.check(sp.simplify(s - (2 ** i - 1)) == 0)
    for ii in range(1, 64):
        it.check(sum(2 ** (jj - 1) for jj in range(1, ii + 1)) == 2 ** ii - 1)
    return it


def item_T02(cfg, values):
    it = Item()
    for N in range(2, 40):
        for i in range(1, N):
            budget = sum(2 ** (j - 1) for j in range(i + 1, N + 1))
            cont = 1 + budget
            it.check(cont == 2 ** N - 2 ** i + 1 and cont > budget)
    return it


def item_T03(cfg, values):
    it = Item()
    out = []
    for d in (1, 2):
        A = aux_tree(d)
        parent, depth, color = A["parent"], A["depth"], A["color"]
        nV = len(parent)
        L = A["L"]
        nchild = [0] * nV
        for v in range(1, nV):
            nchild[parent[v]] += 1
        leafset = [v for v in range(nV) if nchild[v] == 0]
        it.check(sorted(leafset) == sorted(A["leaves"]), "leaf list")
        it.check(all(depth[v] == L for v in leafset), "leaf depth")
        it.check(not A["dup_quota"], "quota assigned twice")
        it.check(set(A["quota"]) == set(range(1, L + 1)), "quota per depth")
        red = [0] * (L + 1)
        blue = [0] * (L + 1)
        for v in range(nV):
            if color[v] == RED:
                red[depth[v]] += 1
            elif color[v] == BLUE:
                blue[depth[v]] += 1
        for ell in range(1, L + 1):
            p = A["quota"].get(ell, -1)
            it.check(red[ell] == p and blue[ell] == p, "colour count")
        out.append("d=%d:L=%d,V=%d,leaves=%d,Dmax=%d"
                   % (d, L, nV, len(leafset), max(nchild)))
    values["aux_trees"] = " ".join(out)
    return it


def item_T04(cfg, values):
    it = Item()
    for d in (1, 2):
        A = aux_tree(d)
        parent, depth, color = A["parent"], A["depth"], A["color"]
        nV, L, quota = len(parent), A["L"], A["quota"]
        rc = [0] * nV
        bc = [0] * nV
        for v in range(1, nV):
            pv = parent[v]
            rc[v] = rc[pv] + (color[v] == RED)
            bc[v] = bc[pv] + (color[v] == BLUE)
        leaves = A["leaves"]
        for lf in leaves:
            it.check(rc[lf] + bc[lf] == 2 * d - 1, "coloured per path")
        for col, cnt in ((RED, rc), (BLUE, bc)):
            chosen = [lf for lf in leaves if cnt[lf] >= d]
            it.check(len(chosen) > 0, "family nonempty")
            keep = bytearray(nV)
            for lf in chosen:
                v = lf
                while v != -1 and not keep[v]:
                    keep[v] = 1
                    v = parent[v]
            kchild = [0] * nV
            for v in range(1, nV):
                if keep[v]:
                    kchild[parent[v]] += 1
            marks = [0] * (L + 1)
            chosen_set = set(chosen)
            for v in range(nV):
                if not keep[v]:
                    continue
                if kchild[v] == 0:
                    it.check(depth[v] == L and v in chosen_set, "pruned leaf")
                if color[v] == col:
                    marks[depth[v]] += 1
            for ell in range(1, L + 1):
                it.check(marks[ell] <= quota[ell], "marks per depth")
            it.check(marks[0] == 0)
            for lf in chosen:
                it.check(cnt[lf] >= d, "marks per path")
    return it


def item_T05(cfg, values):
    it = Item()
    A = aux_tree(1)
    parent, depth, color = A["parent"], A["depth"], A["color"]
    nV, L, quota = len(parent), A["L"], A["quota"]

    def pruned(col):
        keep = set()
        for lf in A["leaves"]:
            path = []
            v = lf
            while v != -1:
                path.append(v)
                v = parent[v]
            if sum(1 for u in path if color[u] == col) >= 1:
                keep.update(path)
        kids = {v: [u for u in keep if parent[u] == v] for v in keep}
        tleaves = [v for v in keep if not kids[v]]
        paths = []
        for lf in tleaves:
            path, v = [], lf
            while v != -1:
                path.append(v)
                v = parent[v]
            paths.append(set(path))
        return sorted(keep), paths

    Tp, paths_p = pruned(RED)
    Tm, paths_m = pruned(BLUE)
    pos_p = [v for v in Tp if depth[v] > 0]
    pos_m = [v for v in Tm if depth[v] > 0]

    def subsets(xs):
        for k in range(len(xs) + 1):
            yield from itertools.combinations(xs, k)

    def per_depth(S):
        c = [0] * (L + 1)
        for v in S:
            c[depth[v]] += 1
        return c

    def hits(S, paths):
        S = set(S)
        return all(S & pth for pth in paths)

    for Ap in subsets(pos_p):
        cp = per_depth(Ap)
        for Am in subsets(pos_m):
            cm = per_depth(Am)
            if all(cp[e] + cm[e] <= quota[e] for e in range(1, L + 1)):
                it.check(not (hits(Ap, paths_p) and hits(Am, paths_m)),
                         "combined marking hits both")
    for pos, paths in ((pos_p, paths_p), (pos_m, paths_m)):
        found = False
        for S in subsets(pos):
            c = per_depth(S)
            if all(c[e] <= quota[e] for e in range(1, L + 1)) and \
                    all(len(set(S) & pth) >= 1 for pth in paths):
                found = True
        it.check(found, "separate marking")
    return it


def item_S01(cfg, values):
    it = Item()
    B, d, K, Np = sp.symbols("B d K Np")
    it.check(is_zero((B + d - 3 * K) - (B + 3 * K) - (d - 6 * K)))
    it.check(is_zero(2 * d * Np - (d * Np - 3 * K) - (d * Np + 3 * K)))
    return it


def item_S02(cfg, values):
    it = Item()
    B, d, K, xi, x, u = sp.symbols("B d K xi x u")
    # B+d-3K <= B+3K-xi+x+u  rearranges to  u-xi >= d-x-6K
    it.check(is_zero((B + 3 * K - xi + x + u) - (B + d - 3 * K)
                     - ((u - xi) - (d - x - 6 * K))))
    it.check(is_zero(d - 3 * K - xi - (d - u) - (u - xi - 3 * K)))
    it.check(is_zero((u - xi - 3 * K) - (d - x - 9 * K)
                     - ((u - xi) - (d - x - 6 * K))))
    return it


def item_S03(cfg, values):
    it = Item()
    d, K = sp.symbols("d K")
    it.check(is_zero(d - d / 8 - 9 * K - 3 * d / 4 - (d - 72 * K) / 8))
    return it


def item_S04(cfg, values):
    it = Item()
    d, P, n, K, y = sp.symbols("d P n K y")
    R = cfg.R(P, n, K)
    e1 = 2 * (R - P) * sp.Rational(3, 4) * d - (d * R + 3 * n * K)
    e2 = d / 2 * (R - 3 * P) - 3 * n * K
    e3 = sp.Rational(97, 2) * d * P + (50 * d - 3) * n * K + 50 * d
    it.check(is_zero(e1 - e2), "first form")
    it.check(is_zero(e2 - e3), "second form")
    it.check(nonneg_poly(e1.subs(d, 1 + y), [y, P, n, K], strict=True),
             "positive")
    return it


def item_S05(cfg, values):
    it = Item()
    y, k = sp.symbols("y k")
    K = 1 + k
    d = 72 * K + y
    it.check(nonneg_poly(d - 6 * K - d / 8, [y, k], strict=True))
    return it


def item_S06(cfg, values):
    it = Item()
    d, K, n, k = sp.symbols("d K n k", positive=True)
    it.check(is_zero(6 * K * n / (d / 8) - 48 * K * n / d))
    it.check(is_zero(d * k / (d - 6 * K) - k - 6 * K * k / (d - 6 * K)))
    y, s, kk, k0 = sp.symbols("y s kk k0")
    # K = 1 + k0, d = 12K + y, n = k + s, k = kk >= 0
    sub = {K: 1 + k0}
    expr = 12 * K * n / d - 6 * K * k / (d - 6 * K)
    expr = expr.subs({n: k + s}).subs({d: 12 * K + y}).subs(k, kk).subs(sub)
    it.check(nonneg_poly(expr, [y, s, kk, k0]))
    return it


def item_S07(cfg, values):
    it = Item()
    d, K, n = sp.symbols("d K n", positive=True)
    it.check(is_zero(12 * K * n / d + 48 * K * n / d - 60 * K * n / d))
    out = []
    for rho in (Fraction(1, 8), Fraction(1, 96)):
        lb = cfg.d_lower_over_K(rho)          # d/K at the G03 bound
        it.check(Fraction(60) / lb <= rho, "60K/d <= rho")
        it.check(lb >= 12 and lb >= 72, "chain hypotheses")
        out.append("rho=%s:%s" % (fmt(rho), fmt(max(Fraction(72),
                                                    Fraction(60) / rho))))
    values["chain_minimum_over_K"] = " ".join(out)
    return it


def min_vertex_cover(V, E):
    for k in range(len(V) + 1):
        for S in itertools.combinations(V, k):
            Ss = set(S)
            if all(a in Ss or b in Ss for a, b in E):
                return k
    return None


def item_K01(cfg, values):
    it = Item()
    V, E = GRAPHS["K4"]
    tau = min_vertex_cover(V, E)
    val = 2 + Fraction(1, 8) * 4
    it.check(tau == 3 and val == Fraction(5, 2) and val < tau)
    values["K4"] = "tau=%d k+rho*n=%s" % (tau, fmt(val))
    return it


def item_K02(cfg, values):
    it = Item()
    P, K = sp.symbols("P K")
    it.check(is_zero(cfg.R(P, 4, K) - 100 * (P + 4 * K + 1)), "R for K4")
    lb = cfg.d_lower_over_K(Fraction(1, 8))
    K0 = cfg.K(0)
    dmin = lb * K0
    it.check(dmin.denominator == 1 and dmin >= 1, "d in N")
    it.check(dmin == 960 * K0, "960 K(0)")
    values["d_min_c0_rho_1_8"] = fmt(dmin)
    return it


def item_K03(cfg, values):
    it = Item()
    eta = Fraction(1, 16)
    it.check(Fraction(7, 8) + Fraction(1, 16) == 1 - eta)
    it.check(Fraction(1, 96) < eta / 3)
    M = sp.Symbol("M")
    et = sp.Rational(1, 16)
    it.check(is_zero((2 + et) * M - (2 * M + et / 3 * (3 * M))))
    return it


def item_K04(cfg, values):
    it = Item()
    lits = [(1, 1), (1, -1), (2, 1), (2, -1)]     # (variable, sign)
    clauses = list(itertools.product(lits, repeat=3))
    count = 0
    for M in (1, 2):
        for formula in itertools.product(clauses, repeat=M):
            count += 1
            slots = [lit for cl in formula for lit in cl]
            nv = 3 * M
            E = set()
            for c in range(M):
                for a, b in itertools.combinations(range(3 * c, 3 * c + 3), 2):
                    E.add((a, b))
            for a, b in itertools.combinations(range(nv), 2):
                if slots[a][0] == slots[b][0] and slots[a][1] == -slots[b][1]:
                    E.add((a, b))
            alpha = 0
            for mask in range(1 << nv):
                if all(not ((mask >> a) & 1 and (mask >> b) & 1) for a, b in E):
                    alpha = max(alpha, bin(mask).count("1"))
            tau = min_vertex_cover(list(range(nv)), sorted(E))
            best = 0
            for x1, x2 in itertools.product((1, -1), repeat=2):
                val = {1: x1, 2: x2}
                sat = sum(1 for cl in formula
                          if any(val[v] == s for v, s in cl))
                best = max(best, sat)
            it.check(alpha == best and tau == 3 * M - best)
    values["clause_graphs"] = str(count)
    return it


def item_X01(cfg, values):
    it = Item()
    lb = cfg.d_lower_over_K(Fraction(1, 8))
    values["row_threshold"] = "row=72K paper_binding=%sK" % fmt(lb)
    if lb > 72:
        it.verdict = "corrected"
    elif lb == 72:
        it.verdict = "holds"
    else:
        it.verdict = "fails"
    return it


ITEMS = [
    ("G01", item_G01, "holds"), ("G02", item_G02, "holds"),
    ("G03", item_G03, "holds"), ("G04", item_G04, "holds"),
    ("G05", item_G05, "holds"), ("G06", item_G06, "holds"),
    ("G07", item_G07, "holds"), ("G08", item_G08, "holds"),
    ("G09", item_G09, "holds"),
    ("C01", item_C01, "holds"), ("C02", item_C02, "holds"),
    ("C03", item_C03, "holds"),
    ("E01", item_E01, "holds"), ("E02", item_E02, "holds"),
    ("E03", item_E03, "holds"), ("E04", item_E04, "holds"),
    ("E05", item_E05, "holds"), ("E06", item_E06, "holds"),
    ("E07", item_E07, "holds"), ("E08", item_E08, "holds"),
    ("E09", item_E09, "holds"),
    ("N01", item_N01, "holds"), ("N02", item_N02, "holds"),
    ("L01", item_L01, "holds"), ("L02", item_L02, "holds"),
    ("F01", item_F01, "holds"), ("F02", item_F02, "holds"),
    ("F03", item_F03, "holds"), ("F04", item_F04, "holds"),
    ("T01", item_T01, "holds"), ("T02", item_T02, "holds"),
    ("T03", item_T03, "holds"), ("T04", item_T04, "holds"),
    ("T05", item_T05, "holds"),
    ("S01", item_S01, "holds"), ("S02", item_S02, "holds"),
    ("S03", item_S03, "holds"), ("S04", item_S04, "holds"),
    ("S05", item_S05, "holds"), ("S06", item_S06, "holds"),
    ("S07", item_S07, "holds"),
    ("K01", item_K01, "holds"), ("K02", item_K02, "holds"),
    ("K03", item_K03, "holds"), ("K04", item_K04, "holds"),
    ("X01", item_X01, "corrected"),
]


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--negative-control", choices=CONTROLS, default=None)
    args = ap.parse_args(argv)
    cfg = Config(args.negative_control)
    t0 = time.perf_counter()
    values = {}
    lines = ["family118 canonical summary v1", "source_commit " + SOURCE_COMMIT]
    all_ok = True
    for ident, fn, expected in ITEMS:
        try:
            it = fn(cfg, values)
            verdict = getattr(it, "verdict", None) or ("holds" if it.ok else "fails")
            notes = it.notes
        except Exception as exc:   # report as a failed item, never a traceback
            verdict = "fails"
            notes = ["exception: %s: %s" % (type(exc).__name__, exc)]
        if verdict != expected:
            all_ok = False
            print("# %s: %s (expected %s) %s" % (ident, verdict, expected,
                                                 "; ".join(notes)),
                  file=sys.stderr)
        lines.append("%s %s" % (ident, verdict))
    for key in sorted(values):
        lines.append("value %s %s" % (key, values[key]))
    lines.append("end")
    summary = "\n".join(lines) + "\n"
    sys.stdout.write(summary)
    print("summary_sha256 = " + hashlib.sha256(summary.encode("utf-8")).hexdigest())
    print("# negative control: %s" % args.negative_control)
    print("# runtime_seconds: %.1f" % (time.perf_counter() - t0), file=sys.stderr)
    if all_ok:
        print("RESULT: holds")
        return 0
    print("RESULT: fails")
    return 1


if __name__ == "__main__":
    sys.exit(main())

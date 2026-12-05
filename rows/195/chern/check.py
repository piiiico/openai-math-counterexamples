#!/usr/bin/env python3
"""Exact ledger of the numerical content of "A Complete Local Domain without
a Small Cohen-Macaulay Module" (openai/math
fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb, preprints/A-Complete-Local-Domain-
Without-a-Small-Cohen-Macaulay-Module-September-23-2026/build/), destination
row 195.

Implementation 1 (sympy).  The Picard lattice of B (P^2 blown up at four
points) is Z^5 with the form diag(1,-1,-1,-1,-1); divisors on B are formal
sums of the ten branch components; Q-divisors (1/n) pi^* D on the cover X
are represented by D/n, with the projection formula as the rule for their
intersections.  Quantities that depend on the exponent n are sympy
expressions in a symbol n, compared as exact polynomial identities (in n or
in 1/n) and evaluated at n = 7.  The algebra of the numerical obstruction
(paper.tex, Sections 4 and 5) is checked as polynomial identities in free
symbols, with symbolic Gram matrices for intersection pairings.  Finite
checks (coordinates, incidences, all 720 numberings of the lines, grids)
are exhaustive.  identities.json is the ledger; its "not_checked" list names
what this script does not compute.

Run:  uv run --no-project --python 3.13 --with sympy==1.14.0 python check.py
No floating point is used for any verdict and no assert is used, so
python -O behaves the same.  --negative-control NAME mutates one hypothesis
or stated comparison value; the intended item must then fail, and the
program exits 1.
"""

import argparse
import hashlib
import itertools
import json
import math
import pathlib
import sys
from fractions import Fraction as Fr

import sympy as sp

SOURCE_COMMIT = "fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb"
HERE = pathlib.Path(__file__).resolve().parent
# Each control mutates one hypothesis or one stated comparison value; the
# named item is the intended mathematical rejection and must fail.
CONTROL_TARGETS = {
    "collinear-triple": "B05",       # p4 on the line p1 p2
    "no-exceptional-branch": "B06",  # Delta without e_1..e_4
    "full-ramification": "C01",      # coefficient 1, not 1 - 1/n
    "stratum-degree": "C04",         # nodes covered with degree d/n
    "todd-P2": "O04",                # td(P^2) = 1 + h + h^2
    "interval-two": "O09",           # slopes in an interval of length 2
    "exponent-five": "P01",          # n = 5 in the final comparison
}
CONTROLS = tuple(CONTROL_TARGETS)
ORDER = ("B01 B02 B03 B04 B05 B06 K01 K02 C01 C02 C03 C04 C05 "
         "H01 H02 H03 H04 P01 P02 "
         "O01 O02 O03 O04 O05 O06 O07 O08 O09 O10 "
         "A01 A02 A03 A04 A05").split()
# value name -> owning item (the value is printed only if the item holds)
VALUE_OWNER = {
    "K_B": "B01", "K_B_squared": "B01",
    "line_classes": "B02", "opposite_pairs": "B02",
    "incidence": "B03", "figure": "B04", "diagonal_points": "B05",
    "Delta": "B06", "degree": "K01",
    "valuations_e": "K02", "independence": "K02",
    "K_X_multiplier": "C01", "K_X_squared_over_d": "C02",
    "euler": "C03", "c2_over_d": "C04", "gap_over_d": "C05",
    "H_squared": "H04", "gap": "H04",
    "n7": "P01", "K_over_H": "P02",
    "ideal_point_v": "O01", "variance_bound": "O09",
    "obstruction_constant": "O10",
    "c2_B": "A01", "complement_euler": "A02", "chi_tau_n7": "A03",
    "miyaoka_yau_over_d": "A04", "threshold": "A05",
}
VALUE_ORDER = tuple(VALUE_OWNER)
# Hash of the canonical summary, agreed with independent/independent_check.py.
PINNED_SUMMARY_SHA256 = (
    "cf3fb197b7e5f67275ae190210fbcd850710a4c662a87acd07b968fce3fc87bb")

CONTROL = None
VERDICT = {}
VALUES = {}
NOTES = []

n = sp.Symbol("n", positive=True, integer=True)
tt = sp.Symbol("t", positive=True)
Q = sp.Rational
D_COVER = n ** 5          # d = deg pi = n^5 (surface.tex:118)
N_RANGE = range(3, 200)   # finite ranges for the added integer checks


class CheckFailure(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise CheckFailure(msg)


def zero(expr):
    return sp.simplify(sp.together(sp.expand(sp.sympify(expr)))) == 0


def same(a, b):
    return zero(sp.sympify(a) - sp.sympify(b))


def fmt(v):
    v = sp.Rational(v)
    return str(v.p) if v.q == 1 else f"{v.p}/{v.q}"


def poly_token(expr, var):
    """Coefficients from the constant term upward, no trailing zeros."""
    e = sp.expand(sp.sympify(expr))
    if e == 0:
        return "0"
    poly = sp.Poly(e, var)
    coeffs = list(reversed(poly.all_coeffs()))
    need(all(sp.sympify(c).is_Rational for c in coeffs),
         f"{expr} is not a polynomial in {var} with rational coefficients")
    return ",".join(fmt(c) for c in coeffs)


def in_t(expr):
    """expr (a Laurent polynomial in n) as a polynomial in t = 1/n."""
    return poly_token(sp.expand(sp.sympify(expr).subs(n, 1 / tt)), tt)


# ------------------------------------------------------- the lattice of B

FORM = sp.diag(1, -1, -1, -1, -1)


def vec(*c):
    return sp.Matrix(c)


def dot(a, b):
    return sp.expand((a.T * FORM * b)[0, 0])


def basis(k):
    v = [0] * 5
    v[k] = 1
    return sp.Matrix(v)


L_CLASS = basis(0)
E_CLASS = {i: basis(i) for i in range(1, 5)}
SUM_E = sum((E_CLASS[i] for i in range(1, 5)), sp.zeros(5, 1))
K_B = -3 * L_CLASS + SUM_E          # surface.tex:33
# lines numbered by their endpoint pairs in lexicographic order
LINES = {1: (1, 2), 2: (1, 3), 3: (1, 4), 4: (2, 3), 5: (2, 4), 6: (3, 4)}
COMPONENTS = [("L", a) for a in range(1, 7)] + [("e", i) for i in range(1, 5)]


def comp_class(c):
    kind, k = c
    if kind == "e":
        return E_CLASS[k]
    i, j = LINES[k]
    return L_CLASS - E_CLASS[i] - E_CLASS[j]     # strict transform


def comp_name(c):
    kind, k = c
    if kind == "e":
        return f"e{k}"
    i, j = LINES[k]
    return f"L{i}{j}"


def divisor_class(div):
    """Class of a formal sum {component: coefficient}."""
    out = sp.zeros(5, 1)
    for c, coef in div.items():
        out += coef * comp_class(c)
    return out.applyfunc(sp.expand)


def dsum(*divs):
    out = {}
    for dv in divs:
        for c, coef in dv.items():
            out[c] = sp.expand(out.get(c, 0) + coef)
    return {c: v for c, v in out.items() if v != 0}


def dscale(k, dv):
    return {c: sp.expand(k * v) for c, v in dv.items() if sp.expand(k * v) != 0}


def total_transform(a):
    i, j = LINES[a]
    return {("L", a): 1, ("e", i): 1, ("e", j): 1}


def opposite_pairs():
    return [(a, b) for a in range(1, 7) for b in range(a + 1, 7)
            if not set(LINES[a]) & set(LINES[b])]


def delta_components():
    if CONTROL == "no-exceptional-branch":
        return [c for c in COMPONENTS if c[0] == "L"]
    return list(COMPONENTS)


def delta_class():
    return divisor_class({c: 1 for c in delta_components()})


def class_token(v):
    return ",".join(fmt(x) for x in v)


def meeting_graph():
    """Pairs of components with intersection number 1, from the classes."""
    edges = set()
    for c1, c2 in itertools.combinations(COMPONENTS, 2):
        if dot(comp_class(c1), comp_class(c2)) == 1:
            edges.add(frozenset((comp_name(c1), comp_name(c2))))
    return edges


def ramification_coefficient():
    if CONTROL == "full-ramification":
        return sp.Integer(1)
    return 1 - 1 / n


def canonical_pullback_class():
    """K_B + (1 - 1/n) Delta in Pic(B) (x) Q(n) (surface.tex:231)."""
    return (K_B + ramification_coefficient() * delta_class()).applyfunc(sp.expand)


def multiplier_of_minus_KB(v):
    lam = sp.simplify(dot(v, -K_B) / dot(-K_B, -K_B))
    need(all(zero(x) for x in (v - lam * (-K_B))),
         f"{list(v)} is not a multiple of -K_B")
    return lam


# ---------------------------------------------------- the stratified count

def component_nodes(c):
    return sum(1 for o in COMPONENTS
               if o != c and dot(comp_class(c), comp_class(o)) == 1)


def genus(c):
    v = comp_class(c)
    return sp.Rational(dot(v, v) + dot(K_B, v), 2) + 1


def euler_data():
    """e(B), e_c(one-branch stratum), #nodes, e_c(B minus Delta)."""
    e_B = 3 + 4                             # e(P^2) = 3, four blow-ups
    comps = delta_components()
    nodes = sum(1 for c1, c2 in itertools.combinations(comps, 2)
                if dot(comp_class(c1), comp_class(c2)) == 1)
    one_branch = sum((2 - 2 * genus(c)) - sum(
        1 for o in comps if o != c and dot(comp_class(c), comp_class(o)) == 1)
        for c in comps)
    return e_B, one_branch, nodes, e_B - one_branch - nodes


def chern_numbers():
    """(K_X^2, c_2(X)) as expressions in n, d = n^5."""
    kx = canonical_pullback_class()
    K2 = sp.expand(D_COVER * dot(kx, kx))
    _, one_branch, nodes, open_part = euler_data()
    node_degree = D_COVER / n if CONTROL == "stratum-degree" else D_COVER / n ** 2
    c2 = sp.expand(D_COVER * open_part + D_COVER / n * one_branch
                   + node_degree * nodes)
    return K2, c2


def h_formal():
    """H = 3J - E as a formal sum over the ten components (surface.tex:307).
    J = pi^*T_6/n and E = sum pi^*e_i/n are represented by T_6/n and
    sum e_i/n; a Q-divisor (1/n) pi^*D on X is represented by D/n."""
    E = dscale(1 / n, {("e", i): 1 for i in range(1, 5)})
    J = dscale(1 / n, total_transform(6))
    return dsum(dscale(3, J), dscale(-1, E))


def h_class():
    """The class in Pic(B) (x) Q(n) representing H (H01)."""
    return divisor_class(h_formal())


def H_squared():
    """H^2 = d (class of H)^2 by the projection formula."""
    v = h_class()
    return sp.expand(D_COVER * dot(v, v))


# ------------------------------------------------------- coordinates in P^2

def points():
    p4 = (1, 1, 0) if CONTROL == "collinear-triple" else (1, 1, 1)
    return {1: (1, 0, 0), 2: (0, 1, 0), 3: (0, 0, 1), 4: p4}


def cross(u, v):
    return (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0])


def idot(u, v):
    return sum(a * b for a, b in zip(u, v))


def proportional(u, v):
    return cross(u, v) == (0, 0, 0)


def normalize(p):
    g = math.gcd(*[abs(x) for x in p])
    need(g != 0, "zero vector")
    q = tuple(x // g for x in p)
    first = next(x for x in q if x != 0)
    return tuple(-x for x in q) if first < 0 else q


def line_forms(P):
    return {a: cross(P[i], P[j]) for a, (i, j) in LINES.items()}


# ------------------------------------------------- symbolic helper algebra

def truncated_mul(a, b, x, deg=2):
    """Product of polynomials in x, truncated above degree deg."""
    prod = sp.expand(a * b)
    return sum(prod.coeff(x, k) * x ** k for k in range(deg + 1))


# --------------------------------------------------------------- items

ITEMS = []


def item(ident):
    def wrap(fn):
        def run():
            try:
                fn()
                VERDICT[ident] = "holds"
            except CheckFailure as exc:
                VERDICT[ident] = "fails"
                NOTES.append(f"{ident}: {exc}")
        run.ident = ident
        ITEMS.append(run)
        return run
    return wrap


# ================================================ surface.tex: the base B

@item("B01")
def b01():
    # surface.tex:28-34, 62 the lattice of B, K_B^2 = 5
    need(dot(L_CLASS, L_CLASS) == 1, "l^2 != 1")
    for i in range(1, 5):
        e = E_CLASS[i]
        need(dot(L_CLASS, e) == 0, f"l.e{i} != 0")
        for j in range(1, 5):
            need(dot(e, E_CLASS[j]) == (-1 if i == j else 0), f"e{i}.e{j}")
        need(dot(K_B, e) == -1, f"K_B.e{i} = {dot(K_B, e)}")
        need(dot(e, e) + dot(K_B, e) == -2, f"e{i} is not rational")
    K2 = dot(K_B, K_B)
    need(K2 == 5, f"K_B^2 = {K2}, printed 5")
    for k in range(5):
        D = basis(k)
        need((dot(D, D) - dot(K_B, D)) % 2 == 0, f"K_B not characteristic at {k}")
    VALUES["K_B"] = " ".join(fmt(x) for x in K_B)
    VALUES["K_B_squared"] = fmt(K2)


@item("B02")
def b02():
    # surface.tex:35-43, 59 the six lines, T_a ~ l, three opposite pairs
    for a, (i, j) in LINES.items():
        T = divisor_class(total_transform(a))
        need(T == L_CLASS, f"T_{a} = {list(T)}, printed ~ l")
        La = comp_class(("L", a))
        need(dot(La, La) == -1, f"L_{a}^2 = {dot(La, La)}")
        need(dot(K_B, La) == -1, f"K_B.L_{a} = {dot(K_B, La)}")
        need(dot(La, La) + dot(K_B, La) == -2, f"L_{a} is not rational")
    for i in range(1, 5):
        on = [a for a in LINES if i in LINES[a]]
        need(len(on) == 3, f"p{i} lies on {len(on)} lines, printed three")
    opp = opposite_pairs()
    need(len(opp) == 3, f"{len(opp)} opposite pairs, printed three")
    need(opp == [(1, 6), (2, 5), (3, 4)], f"opposite pairs {opp}")
    VALUES["line_classes"] = " ".join(
        class_token(comp_class(("L", a))) for a in range(1, 7))
    VALUES["opposite_pairs"] = " ".join(f"{a}-{b}" for a, b in opp)


@item("B03")
def b03():
    # surface.tex:44-58, 95-100 ten rational components, 3 points each, 15 nodes
    for c1, c2 in itertools.combinations(COMPONENTS, 2):
        x = dot(comp_class(c1), comp_class(c2))
        (k1, a), (k2, b) = c1, c2
        if k1 == "L" and k2 == "L":
            share = bool(set(LINES[a]) & set(LINES[b]))
            want = 0 if share else 1
        elif k1 == "L" and k2 == "e":
            want = 1 if b in LINES[a] else 0
        else:
            want = 0
        need(x == want, f"{comp_name(c1)}.{comp_name(c2)} = {x}, expected {want}")
    degrees = [component_nodes(c) for c in COMPONENTS]
    need(all(dg == 3 for dg in degrees), f"meeting counts {degrees}, printed three")
    edges = meeting_graph()
    eL = sum(1 for ed in edges if sorted(x[0] for x in ed) == ["L", "e"])
    LL = sum(1 for ed in edges if all(x[0] == "L" for x in ed))
    need(len(COMPONENTS) == 10, "ten components")
    need(len(edges) == 15, f"{len(edges)} nodes, printed fifteen")
    need((eL, LL) == (12, 3), f"node split {eL} + {LL}, printed 12 + 3")
    VALUES["incidence"] = f"{len(COMPONENTS)} {len(edges)} {eL} {LL} 3"


# the figure (surface.tex:69-93): coordinate names, labels and drawn edges,
# transcribed by hand from the TikZ code
FIGURE_LABELS = {
    "outerone": "e1", "outertwo": "L12", "outerthree": "e2",
    "outerfour": "L23", "outerfive": "L14",
    "innerone": "L13", "innertwo": "L34", "innerthree": "L24",
    "innerfour": "e3", "innerfive": "e4",
}
FIGURE_CYCLES = [  # \draw (...)--(...)--...--cycle
    ["outerone", "outertwo", "outerthree", "outerfour", "outerfive"],
    ["innerone", "innerthree", "innerfive", "innertwo", "innerfour"],
]
FIGURE_SEGMENTS = [  # \draw (outerk)--(innerk)
    ("outerone", "innerone"), ("outertwo", "innertwo"),
    ("outerthree", "innerthree"), ("outerfour", "innerfour"),
    ("outerfive", "innerfive"),
]


@item("B04")
def b04():
    # surface.tex:65-102 the incidence figure is the meeting graph
    drawn = set()
    for cyc in FIGURE_CYCLES:
        for u, v in zip(cyc, cyc[1:] + cyc[:1]):
            drawn.add(frozenset((FIGURE_LABELS[u], FIGURE_LABELS[v])))
    for u, v in FIGURE_SEGMENTS:
        drawn.add(frozenset((FIGURE_LABELS[u], FIGURE_LABELS[v])))
    need(len(set(FIGURE_LABELS.values())) == 10, "figure labels not distinct")
    need(len(drawn) == 15, f"{len(drawn)} drawn edges, printed fifteen")
    computed = meeting_graph()
    need(drawn == computed, f"figure differs: {sorted(map(sorted, drawn ^ computed))}")
    deg = {v: 0 for v in FIGURE_LABELS.values()}
    for ed in drawn:
        for v in ed:
            deg[v] += 1
    need(set(deg.values()) == {3}, f"figure degrees {deg}")
    VALUES["figure"] = f"{len(deg)} {len(drawn)}"


@item("B05")
def b05():
    # surface.tex:27-28, 48-55, 287-292 explicit coordinates
    P = points()
    for tri in itertools.combinations(range(1, 5), 3):
        det = idot(P[tri[0]], cross(P[tri[1]], P[tri[2]]))
        need(det != 0, f"p{tri} collinear (det 0), printed no three collinear")
    forms = line_forms(P)
    for a, (i, j) in LINES.items():
        zeros = [k for k in range(1, 5) if idot(forms[a], P[k]) == 0]
        need(zeros == [i, j], f"line {a} vanishes at {zeros}")
    for i in range(1, 5):
        through = [a for a in LINES if i in LINES[a]]
        for a, b in itertools.combinations(through, 2):
            need(not proportional(forms[a], forms[b]),
                 f"lines {a}, {b} through p{i} coincide")
            meet = cross(forms[a], forms[b])
            need(proportional(meet, P[i]), f"lines {a}, {b} meet off p{i}")
    diag = []
    for a, b in opposite_pairs():
        meet = cross(forms[a], forms[b])
        need(meet != (0, 0, 0), f"opposite lines {a}, {b} coincide")
        need(not any(proportional(meet, P[k]) for k in range(1, 5)),
             f"opposite pair {a}, {b} meets at a p_k")
        diag.append(normalize(meet))
    for u, v in itertools.combinations(diag, 2):
        need(u != v, f"diagonal points coincide: {u}")
    rank = sp.Matrix([forms[a] for a in range(1, 7)]).rank()
    need(rank == 3, f"the six line forms have rank {rank}")
    VALUES["diagonal_points"] = " ".join(",".join(map(str, p)) for p in diag)


@item("B06")
def b06():
    # surface.tex:44-47, 59-63 Delta ~ 6l - 2 sum e_i = -2K_B
    D = delta_class()
    printed = 6 * L_CLASS - 2 * SUM_E
    need(D == printed, f"Delta = {list(D)}, printed 6l - 2 sum e_i")
    need(D == -2 * K_B, "Delta != -2K_B")
    VALUES["Delta"] = class_token(D)


# ========================================= surface.tex: the Kummer cover

def valuation(component, numbering, b):
    """Order of r_b = l_b / l_6 along a component (b = 1..5)."""
    kind, k = component

    def order(line):
        if kind == "L":
            return 1 if line == k else 0
        return 1 if k in numbering[line] else 0
    return order(b) - order(6)


@item("K01")
def k01():
    # surface.tex:117-147, 248-250 independence and degree n^5
    M = sp.Matrix(5, 5, lambda a, b: valuation(("L", a + 1), LINES, b + 1))
    need(M == sp.eye(5), "valuation matrix along L_1..L_5 is not I_5")
    need(M.det() == 1, "valuation matrix not unimodular")
    need(same(D_COVER, n ** 5), "d != n^5")
    for s in (0, 1, 2):
        need(same(n ** (5 - s) * n ** s, D_COVER), f"sheet count at s = {s}")
        need(same(D_COVER / n ** s, n ** (5 - s)), f"stratum degree at s = {s}")
    VALUES["degree"] = poly_token(D_COVER, n)


@item("K02")
def k02():
    # surface.tex:149-171 valuation vectors and their independence
    pairs = list(LINES.values())
    count = 0
    worst = 0
    standard = None
    for perm in itertools.permutations(pairs):
        numbering = dict(zip(range(1, 7), perm))
        eps = {a: [1 if b == a else 0 for b in range(1, 6)] for a in range(1, 6)}
        eps[6] = [-1] * 5
        vecs = {}
        for a in range(1, 7):
            v = [valuation(("L", a), numbering, b) for b in range(1, 6)]
            need(v == eps[a], f"valuation along L_{a} is {v}, printed epsilon_{a}")
            vecs[("L", a)] = v
        for i in range(1, 5):
            v = [valuation(("e", i), numbering, b) for b in range(1, 6)]
            I_i = [a for a in range(1, 7) if i in numbering[a]]
            w = [sum(eps[a][b] for a in I_i) for b in range(5)]
            need(v == w, f"valuation along e_{i} is {v}, printed w_{i} = {w}")
            vecs[("e", i)] = v
        for v in vecs.values():
            need(math.gcd(*v) == 1, f"vector {v} vanishes modulo some prime")
        nodes = []
        for a in range(1, 7):
            for i in range(1, 5):
                if i in numbering[a]:
                    nodes.append((("L", a), ("e", i)))
            for b in range(a + 1, 7):
                if not set(numbering[a]) & set(numbering[b]):
                    nodes.append((("L", a), ("L", b)))
        need(len(nodes) == 15, f"{len(nodes)} nodes")
        for u, v in nodes:
            x, y = vecs[u], vecs[v]
            g = 0
            for p, q in itertools.combinations(range(5), 2):
                g = math.gcd(g, x[p] * y[q] - x[q] * y[p])
            need(g == 1, f"node {u}, {v}: minors have gcd {g}")
            worst = max(worst, g)
        if numbering == LINES:
            standard = [vecs[("e", i)] for i in range(1, 5)]
        count += 1
    need(count == 720 and standard is not None, "numberings")
    VALUES["valuations_e"] = " ".join(",".join(map(str, v)) for v in standard)
    VALUES["independence"] = f"{count} 15 {worst}"


# ========================================== surface.tex: the Chern numbers

@item("C01")
def c01():
    # surface.tex:228-233 K_B + (1 - 1/n) Delta = (1 - 2/n)(-K_B)
    v = canonical_pullback_class()
    printed = (1 - 2 / n) * (-K_B)
    need(all(zero(x) for x in (v - printed)),
         f"K_B + c Delta = {list(v)}, printed (1 - 2/n)(-K_B)")
    lam = multiplier_of_minus_KB(v)
    VALUES["K_X_multiplier"] = in_t(lam)


@item("C02")
def c02():
    # surface.tex:234-237 K_X^2 = 5d(1 - 2/n)^2
    K2, _ = chern_numbers()
    printed = 5 * D_COVER * (1 - 2 / n) ** 2
    need(same(K2, printed), f"K_X^2 = {K2}, printed 5d(1-2/n)^2")
    VALUES["K_X_squared_over_d"] = in_t(K2 / D_COVER)


@item("C03")
def c03():
    # surface.tex:239-247 e(B) = 7, e_c(Delta^o) = -10, 15 nodes, e_c = 2
    e_B, one, nodes, open_part = euler_data()
    need(e_B == 7, f"e(B) = {e_B}, printed 3 + 4 = 7")
    need(all(genus(c) == 0 for c in delta_components()), "a component is not rational")
    need(all(component_nodes(c) == 3 for c in delta_components()),
         "a component does not carry three nodes")
    need(one == 10 * (2 - 3) and one == -10, f"e_c(Delta^o) = {one}, printed -10")
    need(nodes == 15, f"{nodes} nodes, printed fifteen")
    need(open_part == 7 - (-10) - 15 and open_part == 2,
         f"e_c(B minus Delta) = {open_part}, printed 2")
    VALUES["euler"] = f"{e_B} {one} {nodes} {open_part}"


@item("C04")
def c04():
    # surface.tex:248-255 c_2 = d(2 - 10/n + 15/n^2)
    _, c2 = chern_numbers()
    printed = D_COVER * (2 - 10 / n + 15 / n ** 2)
    need(same(c2, printed), f"c_2 = {c2}, printed d(2 - 10/n + 15/n^2)")
    VALUES["c2_over_d"] = in_t(c2 / D_COVER)


@item("C05")
def c05():
    # surface.tex:256-260 K_X^2 - 2c_2 = d(1 - 10/n^2)
    K2, c2 = chern_numbers()
    printed = D_COVER * (1 - 10 / n ** 2)
    need(same(K2 - 2 * c2, printed), f"K^2 - 2c_2 = {K2 - 2 * c2}, printed d(1 - 10/n^2)")
    VALUES["gap_over_d"] = in_t((K2 - 2 * c2) / D_COVER)


# ======================================== surface.tex: the polarization H

@item("H01")
def h01():
    # surface.tex:264-309, 326-328 R_a, F_i, J_a, div(y_a), H = 3J - E
    E = dscale(1 / n, {("e", i): 1 for i in range(1, 5)})
    J = dscale(1 / n, total_transform(6))
    for a, (i, j) in LINES.items():
        Ja = dscale(1 / n, total_transform(a))
        rhs = dsum(dscale(1 / n, {("L", a): 1}), dscale(1 / n, {("e", i): 1}),
                   dscale(1 / n, {("e", j): 1}))
        need(Ja == rhs, f"J_{a} != R_{a} + F_{i} + F_{j}")
        diff = divisor_class(dsum(total_transform(a), dscale(-1, total_transform(6))))
        need(diff == sp.zeros(5, 1), f"T_{a} - T_6 is not principal")
    for a, b in opposite_pairs():
        lhs = dsum(dscale(1 / n, total_transform(a)), dscale(1 / n, total_transform(b)))
        rhs = dsum(dscale(1 / n, {("L", a): 1}), dscale(1 / n, {("L", b): 1}), E)
        need(lhs == rhs, f"J_{a} + J_{b} != R_{a} + R_{b} + E")
    H = h_formal()
    need(H == dsum(dscale(3, J), dscale(-1, E)), "H != 3J - E")
    nH = divisor_class(dscale(n, H))
    need(nH == 3 * L_CLASS - SUM_E, f"nH = {list(nH)}, printed 3l - sum e_i")
    need(nH == -K_B, "nH != -K_B")


@item("H02")
def h02():
    # surface.tex:287-304 no common zero; disjoint opposite-pair unions
    for i in range(1, 5):
        off = [a for a in LINES if i not in LINES[a]]
        need(len(off) == 3, f"p{i} lies off {len(off)} lines")
        for a in off:
            for c in total_transform(a):
                x = dot(comp_class(c), E_CLASS[i])
                need(x == 0, f"{comp_name(c)}.e{i} = {x} on T_{a}")
    opp = opposite_pairs()
    for (a, b), (c, d) in itertools.combinations(opp, 2):
        x = dot(comp_class(("L", a)) + comp_class(("L", b)),
                comp_class(("L", c)) + comp_class(("L", d)))
        need(x == 0, f"(L_{a} + L_{b}).(L_{c} + L_{d}) = {x}")
        for p in (a, b):
            for q in (c, d):
                shared = set(LINES[p]) & set(LINES[q])
                need(len(shared) == 1, f"lines {p}, {q} share {shared}")


@item("H03")
def h03():
    # surface.tex:311-325 ampleness numerics of -K_B
    conic = 2 * L_CLASS - SUM_E
    for a, b in opposite_pairs():
        need(comp_class(("L", a)) + comp_class(("L", b)) == conic,
             f"L_{a} + L_{b} is not 2l - sum e")
    for j in range(1, 5):
        need(dot(conic, E_CLASS[j]) == 1, f"(2l - sum e).e_{j} != 1")
        need(dot(L_CLASS, E_CLASS[j]) == 0, f"l.e_{j} != 0")
    need(-K_B == L_CLASS + conic, "-K_B != l + (2l - sum e)")
    need(dot(-K_B, -K_B) == 5, "(-K_B)^2 != 5")
    for c in COMPONENTS:
        need(dot(-K_B, comp_class(c)) == 1, f"-K_B.{comp_name(c)} != 1")


@item("H04")
def h04():
    # surface.tex:12-18, 264-266, 331-337 H^2 = 5d/n^2 = 5n^3 and the gap
    H2 = H_squared()
    need(same(H2, 5 * D_COVER / n ** 2), "H^2 != 5d/n^2")
    need(same(H2, 5 * n ** 3), "H^2 != 5n^3")
    K2, c2 = chern_numbers()
    need(same(K2 - 2 * c2, n ** 3 * (n ** 2 - 10)), "K^2 - 2c_2 != n^3(n^2 - 10)")
    VALUES["H_squared"] = poly_token(H2, n)
    VALUES["gap"] = poly_token(K2 - 2 * c2, n)


# ========================================= paper.tex: the counterexample

def final_exponent():
    return 5 if CONTROL == "exponent-five" else 7


@item("P01")
def p01():
    # paper.tex:633-637 H^2 = 1715, K^2 - 2c_2 = 13377 > 10290 = 6H^2
    nv = final_exponent()
    K2, c2 = chern_numbers()
    H2 = H_squared().subs(n, nv)
    K2v, c2v = K2.subs(n, nv), c2.subs(n, nv)
    gap = K2v - 2 * c2v
    need(gap > 6 * H2, f"K^2 - 2c_2 = {gap} <= {6 * H2} = 6H^2 at n = {nv}")
    need(5 * 7 ** 3 == 1715 and 39 == 7 ** 2 - 10 and 39 * 7 ** 3 == 13377
         and 6 * 1715 == 10290, "printed arithmetic")
    need(H2 == 1715, f"H^2 = {H2}, printed 1715")
    need(gap == 13377, f"K^2 - 2c_2 = {gap}, printed 13377")
    need(6 * H2 == 10290, f"6H^2 = {6 * H2}, printed 10290")
    VALUES["n7"] = f"{H2} {K2v} {c2v} {gap} {6 * H2}"


@item("P02")
def p02():
    # paper.tex:161-163 the exponent-seven polarization has K_X == 5H
    kx, hv = canonical_pullback_class(), h_class()
    ratio = sp.simplify(dot(kx, hv) / dot(hv, hv))
    need(all(zero(x) for x in (kx - ratio * hv)), "K_X is not a multiple of H")
    need(same(ratio, n - 2), f"K_X = ({ratio}) H")
    value = ratio.subs(n, final_exponent())
    need(value == 5, f"K_X = {value} H at the final exponent, printed 5H")
    VALUES["K_over_H"] = f"{poly_token(ratio, n)} {value}"


# ========================================== paper.tex: the obstruction

@item("O01")
def o01():
    # paper.tex:457-465 v(F) is the variance of a split bundle, twist-invariant
    for N in range(1, 7):
        a = sp.symbols(f"a1:{N + 1}")
        c1 = sum(a)
        ch2 = sum(x ** 2 for x in a) / 2
        v = 2 * ch2 / N - (c1 / N) ** 2
        mean = c1 / N
        var = sum((x - mean) ** 2 for x in a) / N
        need(zero(v - var), f"variance identity at N = {N}")
    NN, b, C1, CH2 = sp.symbols("N b c1 ch2", positive=True)

    def vv(c1_, ch2_):
        return 2 * ch2_ / NN - (c1_ / NN) ** 2
    need(zero(NN ** 2 * (vv(C1 + NN * b, CH2 + b * C1 + NN * b ** 2 / 2) - vv(C1, CH2))),
         "v is not twist invariant")
    v_ideal = 2 * sp.Integer(-1) / 1 - (sp.Integer(0) / 1) ** 2
    need(v_ideal == -2 and v_ideal < 0, "ideal sheaf of a point")
    VALUES["ideal_point_v"] = fmt(v_ideal)


@item("O02")
def o02():
    # paper.tex:493-522 the layer computation and the elementary inequality
    x = sp.Symbol("x")
    NN = sp.Symbol("N", positive=True)
    for J in range(1, 7):
        nj = sp.symbols(f"n0:{J}")
        cj = sp.symbols(f"c0:{J}")
        kj = sp.symbols(f"k0:{J}")
        ch = NN
        for j in range(J):
            Qj = nj[j] + cj[j] * x + kj[j] * x ** 2
            ch += truncated_mul(Qj, 1 + x + x ** 2 / 2, x) - Qj
        ch = sp.expand(ch)
        need(zero(ch.coeff(x, 0) - NN), "rank")
        need(zero(ch.coeff(x, 1) - sum(nj)), f"c_1(F) at J = {J}")
        need(zero(2 * ch.coeff(x, 2) - sum(2 * cj[j] + nj[j] for j in range(J))),
             f"2 ch_2(F) at J = {J}")
    for J in range(1, 9):
        nj = sp.symbols(f"n0:{J}")
        lhs = NN * sum((2 * j + 1) * nj[j] for j in range(J)) - sum(nj) ** 2
        rhs = (sum(nj[j] * (NN - nj[j]) for j in range(J))
               + 2 * sum(nj[j] * (NN - nj[l]) for j in range(J) for l in range(j)))
        need(zero(lhs - rhs), f"elementary identity at J = {J}")
    for N in range(1, 5):
        for J in range(1, 4):
            for ns in itertools.product(range(N + 1), repeat=J):
                for extra in itertools.product((0, 1), repeat=J):
                    cs = [j * ns[j] + extra[j] for j in range(J)]
                    two_ch2 = sum(2 * cs[j] + ns[j] for j in range(J))
                    floor = sum((2 * j + 1) * ns[j] for j in range(J))
                    need(two_ch2 >= floor, "2ch_2 bound")
                    c1 = sum(ns)
                    v = Fr(two_ch2, N) - Fr(c1, N) ** 2
                    need(v >= 0, f"v < 0 at N = {N}, n = {ns}")
                    need(N * floor - c1 ** 2 >= 0, "elementary inequality")


@item("O03")
def o03():
    # paper.tex:380-381, 419-441 slope shifts in the modification step
    g, b_, h, cG, cB = sp.symbols("g b h cG cB", positive=True)
    r = g + b_
    cP = cG + cB

    def mu(c, rank):
        return c / (rank * h)
    need(zero(mu(cG + g * h, g) - mu(cG, g) - 1), "mu(G(H)) != mu(G) + 1")
    new = mu((cG + g * h) + cB, r)
    need(zero(new - mu(cP, r) - g / r), "mu(E'|_X) != mu(P) + rk G / r")
    need(zero((g / r - 1 / r) - (g - 1) / r), "rk G >= 1 gives >= 1/r")


def hrr_P2(t, R, c1, ch2):
    x = sp.Symbol("x")
    td = (1 + x + x ** 2) if CONTROL == "todd-P2" else (1 + Q(3, 2) * x + x ** 2)
    ch = R + c1 * x + ch2 * x ** 2
    expo = 1 + t * x + t ** 2 * x ** 2 / 2
    return sp.expand(truncated_mul(truncated_mul(ch, expo, x), td, x)).coeff(x, 2)


def hrr_surface(t, u, mu, h, k, s, chiO, ch2G):
    """chi(G(tH)) on X from ch(G) e^{tH} td(X) in a graded model:
    (degree-0 number, divisor in the basis (c_1(G), K, H), degree-2 number)."""
    gram = {("G", "H"): u * h * mu, ("H", "G"): u * h * mu,
            ("G", "K"): s, ("K", "G"): s, ("K", "H"): k, ("H", "K"): k,
            ("H", "H"): h, ("K", "K"): sp.Symbol("KK"), ("G", "G"): sp.Symbol("GG")}

    def mul(A, B):
        a0, aD, a2 = A
        b0, bD, b2 = B
        D = {key: a0 * bD.get(key, 0) + b0 * aD.get(key, 0)
             for key in set(aD) | set(bD)}
        pair = sum(cx * cy * gram[(kx, ky)] for kx, cx in aD.items()
                   for ky, cy in bD.items())
        return (a0 * b0, D, a0 * b2 + b0 * a2 + pair)
    chG = (u, {"G": 1}, ch2G)
    expo = (1, {"H": t}, t ** 2 * h / 2)
    td = (1, {"K": Q(-1, 2)}, chiO)
    return sp.expand(mul(mul(chG, expo), td)[2])


def rr_symbols():
    return sp.symbols("t u mu h k s chiO ch2G m q", real=True)


@item("O04")
def o04():
    # paper.tex:563-580 the two Riemann-Roch polynomials and the formula for m
    t, u, mu, h, k, s, chiO, ch2G, m, q = rr_symbols()
    R = u * h
    lhs = sp.expand(hrr_P2(t, R, m * R, q * R) / R)
    printed_lhs = t ** 2 / 2 + (Q(3, 2) + m) * t + 1 + Q(3, 2) * m + q
    need(zero(lhs - printed_lhs), f"chi on P^2 / uh = {lhs}")
    rhs = sp.expand(hrr_surface(t, u, mu, h, k, s, chiO, ch2G) / R)
    printed_rhs = (t ** 2 / 2 + (mu - k / (2 * h)) * t + chiO / h
                   + ch2G / (u * h) - s / (2 * u * h))
    need(zero(rhs - printed_rhs), f"chi on X / uh = {rhs}")
    sol = sp.solve(sp.Eq(sp.expand(lhs).coeff(t, 1), sp.expand(rhs).coeff(t, 1)), m)
    need(len(sol) == 1 and zero(sol[0] - (mu - k / (2 * h) - Q(3, 2))),
         f"m = {sol}, printed mu - k/(2h) - 3/2")


@item("O05")
def o05():
    # paper.tex:580-586 eq:RR-variance
    t, u, mu, h, k, s, chiO, ch2G, m, q = rr_symbols()
    m_val = mu - k / (2 * h) - Q(3, 2)
    const_rhs = chiO / h + ch2G / (u * h) - s / (2 * u * h)
    q_val = sp.solve(sp.Eq(1 + Q(3, 2) * m_val + q, const_rhs), q)
    need(len(q_val) == 1, "q not determined")
    printed = (Q(1, 4) + 2 * chiO / h + (2 * ch2G / u - s / u) / h
               - (mu - k / (2 * h)) ** 2)
    need(zero(2 * q_val[0] - m_val ** 2 - printed), "eq:RR-variance")


@item("O06")
def o06():
    # paper.tex:588-601 the Bogomolov and Hodge index step
    g11, g12, g13, g22, g23, ch2G = sp.symbols(
        "g11 g12 g13 g22 g23 ch2G", real=True)
    g33, u = sp.symbols("g33 u", positive=True)     # h = H^2 > 0, rank u > 0
    G = sp.Matrix([[g11, g12, g13], [g12, g22, g23], [g13, g23, g33]])

    def pair(a, b):
        return sp.expand((sp.Matrix(a).T * G * sp.Matrix(b))[0, 0])
    C = [1 / u, Q(-1, 2), 0]
    K = [0, 1, 0]
    H = [0, 0, 1]
    need(zero(g11 / u ** 2 - g12 / u - (pair(C, C) - pair(K, K) / 4)),
         "c^2/u^2 - c.K/u != C^2 - K^2/4")
    mu = g13 / (u * g33)
    need(zero(mu - g23 / (2 * g33) - pair(C, H) / g33), "mu - k/(2h) != C.H/h")
    need(zero((g11 / u ** 2 - 2 * ch2G / u) - (g11 - 2 * u * ch2G) / u ** 2),
         "Bogomolov rescaling")
    bound = (pair(C, C) - pair(K, K) / 4) / g33 - pair(C, H) ** 2 / g33 ** 2
    # the last two terms of eq:RR-variance (c_1.K = g12, k = g23, h = g33)
    last_two = (2 * ch2G / u - g12 / u) / g33 - (mu - g23 / (2 * g33)) ** 2
    need(zero(bound - last_two - (g11 - 2 * u * ch2G) / (u ** 2 * g33)),
         "middle - last two terms != (c_1^2 - 2u ch_2)/(u^2 h)")
    need(zero(bound - (-pair(K, K) / (4 * g33))
              - (pair(C, C) * g33 - pair(C, H) ** 2) / g33 ** 2),
         "Hodge index rearrangement")


@item("O07")
def o07():
    # paper.tex:560, 602 Noether's formula in the factor bound
    K2, c2, h = sp.symbols("K2 c2 h", positive=True)
    chi = (K2 + c2) / 12
    need(zero(Q(1, 4) + 2 * chi / h - K2 / (4 * h)
              - (Q(1, 4) - (K2 - 2 * c2) / (12 * h))), "Noether step")


@item("O08")
def o08():
    # paper.tex:609-615 the mixture identity and weighted averages
    for k in range(1, 7):
        w = list(sp.symbols(f"w1:{k}")) if k > 1 else []
        w.append(1 - sum(w))
        ms = sp.symbols(f"m1:{k + 1}")
        qs = sp.symbols(f"q1:{k + 1}")
        mbar = sum(w[i] * ms[i] for i in range(k))
        vF = 2 * sum(w[i] * qs[i] for i in range(k)) - mbar ** 2
        rhs = (sum(w[i] * (2 * qs[i] - ms[i] ** 2) for i in range(k))
               + sum(w[i] * (ms[i] - mbar) ** 2 for i in range(k)))
        need(zero(vF - rhs), f"mixture identity at k = {k}")
        us = sp.symbols(f"u1:{k + 1}", positive=True)
        h = sp.Symbol("h", positive=True)
        r = sum(us)
        c1F = sum(ms[i] * us[i] * h for i in range(k))
        need(zero(c1F / (r * h) - sum(us[i] / r * ms[i] for i in range(k))),
             f"weighted average at k = {k}")
        ch2F = sum(qs[i] * us[i] * h for i in range(k))
        need(zero(ch2F / (r * h) - sum(us[i] / r * qs[i] for i in range(k))),
             f"weighted ch_2 average at k = {k}")


def interval_grid():
    if CONTROL == "interval-two":
        return [Fr(j, 2) for j in range(5)]          # [0, 2]
    return [Fr(j, 4) for j in range(5)]              # [0, 1]


@item("O09")
def o09():
    # paper.tex:616-621 weighted variance on an interval of length one
    c = sp.Symbol("c")
    for k in range(1, 7):
        w = list(sp.symbols(f"w1:{k}")) if k > 1 else []
        w.append(1 - sum(w))
        xs = sp.symbols(f"x1:{k + 1}")
        xbar = sum(w[i] * xs[i] for i in range(k))
        lhs = sum(w[i] * (xs[i] - xbar) ** 2 for i in range(k))
        rhs = sum(w[i] * (xs[i] - c) ** 2 for i in range(k)) - (xbar - c) ** 2
        need(zero(lhs - rhs), f"mean-shift identity at k = {k}")
    grid = interval_grid()
    best = Fr(0)
    for k in range(1, 4):
        for xs in itertools.product(grid, repeat=k):
            for ws in itertools.product(range(5), repeat=k):
                if sum(ws) != 4:
                    continue
                wf = [Fr(x, 4) for x in ws]
                xbar = sum(a * b for a, b in zip(wf, xs))
                var = sum(a * (b - xbar) ** 2 for a, b in zip(wf, xs))
                best = max(best, var)
    need(best <= Fr(1, 4), f"weighted variance {best} exceeds the printed 1/4")
    need(best == Fr(1, 4), f"maximum {best} is not 1/4")
    VALUES["variance_bound"] = fmt(sp.Rational(best.numerator, best.denominator))


@item("O10")
def o10():
    # paper.tex:622-626, 123-125, 195-199 the final rearrangement
    X, h = sp.symbols("X h", positive=True)
    bound = Q(1, 4) + (Q(1, 4) - X / (12 * h))
    need(zero(bound - (Q(1, 2) - X / (12 * h))), "1/4 + 1/4 - X/(12h)")
    need(zero(12 * h * bound - (6 * h - X)), "12h (1/2 - X/(12h)) = 6h - X")
    root = sp.solve(sp.Eq(bound, 0), X)
    need(len(root) == 1 and zero(root[0] - 6 * h), f"threshold {root}")
    for hv in (Q(1), Q(7, 3), Q(1715)):
        for Xv in (6 * hv - 1, 6 * hv, 6 * hv + Q(1, 1000)):
            lhs_ok = bound.subs({X: Xv, h: hv}) >= 0
            need(lhs_ok == (Xv <= 6 * hv), f"rearrangement at h = {hv}, X = {Xv}")
    VALUES["obstruction_constant"] = fmt(sp.simplify(root[0] / h))


# ========================================== consistency checks (added)

@item("A01")
def a01():
    # (added) Noether's formula on B gives c_2(B) = 12 - 5 = 7 = e(B)
    c2B = 12 * 1 - dot(K_B, K_B)
    e_B = euler_data()[0]
    need(c2B == e_B == 7, f"12 chi(O_B) - K_B^2 = {c2B}, e(B) = {e_B}")
    VALUES["c2_B"] = fmt(c2B)


@item("A02")
def a02():
    # (added) e(P^2 minus the six lines) = 2, computed in P^2
    P = points()
    forms = line_forms(P)
    pts = {}
    for a, b in itertools.combinations(range(1, 7), 2):
        meet = cross(forms[a], forms[b])
        need(meet != (0, 0, 0), f"lines {a}, {b} coincide")
        pts.setdefault(normalize(meet), set()).update((a, b))
    mult = sorted(len(s) for s in pts.values())
    triple = mult.count(3)
    double = mult.count(2)
    need((triple, double) == (4, 3) and len(mult) == 7,
         f"multiplicities {mult}")
    e_lines = 6 * 2 - sum(k - 1 for k in mult)
    e_open = 3 - e_lines
    need(e_open == euler_data()[3] == 2, f"e(P^2 minus A) = {e_open}")
    VALUES["complement_euler"] = f"{triple} {double} {e_lines} {e_open}"


@item("A03")
def a03():
    # (added) chi(O_X) and the signature are integers; H^2 - H.K is even
    K2, c2 = chern_numbers()
    chi = sp.expand((K2 + c2) / 12)
    tau = sp.expand((K2 - 2 * c2) / 3)
    need(same(chi, n ** 3 * (7 * n ** 2 - 30 * n + 35) / 12), "chi form")
    need(same(tau, n ** 3 * (n ** 2 - 10) / 3), "tau form")
    H2 = H_squared()
    HK = sp.expand(D_COVER * dot(h_class(), canonical_pullback_class()))
    need(same(H2 - HK, 5 * n ** 3 * (3 - n)), "H^2 - H.K form")
    for nv in N_RANGE:
        if nv % 2 == 0:
            continue
        need(chi.subs(n, nv).is_Integer, f"chi not an integer at n = {nv}")
        need(tau.subs(n, nv).is_Integer, f"tau not an integer at n = {nv}")
        need((H2 - HK).subs(n, nv) % 2 == 0, f"H^2 - H.K odd at n = {nv}")
    need(chi.subs(n, 7) == 4802 and tau.subs(n, 7) == 4459,
         f"chi, tau at n = 7: {chi.subs(n, 7)}, {tau.subs(n, 7)}")
    VALUES["chi_tau_n7"] = f"{chi.subs(n, 7)} {tau.subs(n, 7)}"


@item("A04")
def a04():
    # (added) Miyaoka-Yau: 3c_2 - K^2 = d(1 - 5/n)^2, zero only at n = 5
    K2, c2 = chern_numbers()
    diff = sp.expand(3 * c2 - K2)
    need(same(diff, D_COVER * (1 - 5 / n) ** 2), f"3c_2 - K^2 = {diff}")
    zeros = [nv for nv in N_RANGE if diff.subs(n, nv) == 0]
    need(zeros == [5], f"equality at {zeros}")
    need(all(diff.subs(n, nv) >= 0 and K2.subs(n, nv) > 0 for nv in N_RANGE),
         "sign")
    VALUES["miyaoka_yau_over_d"] = f"{in_t(diff / D_COVER)} {zeros[0]}"


@item("A05")
def a05():
    # (added) K^2 - 2c_2 - 6H^2 = n^3(n^2 - 40): n = 7 is the least exponent
    K2, c2 = chern_numbers()
    margin = sp.expand(K2 - 2 * c2 - 6 * H_squared())
    need(same(margin, n ** 3 * (n ** 2 - 40)), f"margin {margin}")
    good = [nv for nv in N_RANGE if margin.subs(n, nv) > 0]
    need(good == list(range(7, 200)), "the margin is positive exactly for n >= 7")
    need(margin.subs(n, 7) == 3087 == 9 * 7 ** 3, "margin at n = 7")
    VALUES["threshold"] = f"{poly_token(margin, n)} {good[0]}"


# ---------------------------------------------------------- source check

def source_fragments():
    """Every ledger item's printed fragments occur in their cited lines."""
    ledger = json.loads((HERE / "identities.json").read_text())
    bad = []
    for entry in ledger["checked"]:
        for frag in entry.get("printed_fragments", []):
            path = HERE / "source" / frag["file"]
            lines = path.read_text().splitlines()
            lo, hi = frag["lines"]
            text = "\n".join(lines[lo - 1:hi])
            if frag["text"] not in text:
                bad.append(f"{entry['id']} {frag['file']}:{lo}-{hi}")
    ids = [e["id"] for e in ledger["checked"]]
    if ids != list(ORDER):
        bad.append("ledger ids differ from ORDER")
    return bad


# ------------------------------------------------------------- driver

def canonical_lines():
    lines = ["family195 canonical summary v1", f"source_commit {SOURCE_COMMIT}"]
    for ident in ORDER:
        lines.append(f"{ident} {VERDICT.get(ident, 'fails')}")
    for name in VALUE_ORDER:
        ok = VERDICT.get(VALUE_OWNER[name]) == "holds"
        lines.append(f"value {name} {VALUES[name] if ok and name in VALUES else 'missing'}")
    lines.append("end")
    return lines


def main(argv=None):
    global CONTROL
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--negative-control", choices=CONTROLS)
    args = ap.parse_args(argv)
    CONTROL = args.negative_control
    VERDICT.clear()
    VALUES.clear()
    NOTES.clear()
    if [f.ident for f in ITEMS] != list(ORDER):
        print("RESULT: fails (item order)")
        return 1
    for fn in ITEMS:
        fn()
    lines = canonical_lines()
    text = "".join(line + "\n" for line in lines)
    digest = hashlib.sha256(text.encode()).hexdigest()
    sys.stdout.write(text)
    print(f"summary_sha256 = {digest}")
    print(f"# negative control: {CONTROL}")
    target_ok = True
    if CONTROL is not None:
        target = CONTROL_TARGETS[CONTROL]
        target_ok = VERDICT.get(target) == "fails"
        print(f"# intended rejection: {target} "
              f"{'fails' if target_ok else 'DID NOT FAIL'}")
    frag_bad = source_fragments()
    print(f"# source fragments: {'all found' if not frag_bad else 'MISSING'}")
    for note in NOTES + [f"fragment not found: {b}" for b in frag_bad]:
        print(f"# {note}")
    bad = [i for i in ORDER if VERDICT.get(i) != "holds"]
    missing = [nm for nm in VALUE_ORDER if nm not in VALUES]
    pinned_ok = PINNED_SUMMARY_SHA256 == digest
    if bad or missing or not pinned_ok or frag_bad:
        if bad:
            print(f"# not holding: {' '.join(bad)}")
        if missing:
            print(f"# missing values: {' '.join(missing)}")
        if not pinned_ok:
            print("# summary hash differs from the pinned hash")
        if not target_ok:
            print("# the control did not produce its intended rejection")
        print("RESULT: fails")
        return 1
    print("RESULT: holds")
    return 0


if __name__ == "__main__":
    sys.exit(main())

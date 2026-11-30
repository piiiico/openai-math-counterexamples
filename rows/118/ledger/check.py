#!/usr/bin/env python3
"""Exact ledger of the parameter and arithmetic chain of "Additive hardness
and unbounded configuration gaps in bin packing" (openai/math
fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb, build/source/), family 118.

Implementation 1.  Symbolic items use sympy polynomials over QQ; an
inequality on a box x_i >= lo_i is certified by substituting x_i = lo_i + y_i
and checking that every coefficient of the expanded numerator is
nonnegative (strictly positive constant term for a strict inequality), with
the denominator's sign certified the same way.  Finite items enumerate
exactly with integers and fractions.Fraction.  The encoding lemma is checked
over all C(17, 5) = 6188 five-multisets of the 13 subclasses.

Run:  uv run --no-project --python 3.13 --with sympy==1.14.0 python check.py
No floating point is used for any verdict and no assert is used, so
python -O behaves the same.  --negative-control NAME mutates one hypothesis
or printed value; an affected item then fails and the program exits 1.
"""

import argparse
import hashlib
import itertools
import sys
from fractions import Fraction as Fr

import sympy as sp

SOURCE_COMMIT = "fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb"
CONTROLS = ("drop-Tm-Um-equation", "row-threshold-72K", "K-without-c-plus-one",
            "mu-scale-ten", "R-factor-one")
ORDER = ("G01 G02 G03 G04 G05 G06 G07 G08 G09 C01 C02 C03 "
         "E01 E02 E03 E04 E05 E06 E07 E08 E09 N01 N02 L01 L02 "
         "F01 F02 F03 F04 T01 T02 T03 T04 T05 "
         "S01 S02 S03 S04 S05 S06 S07 K01 K02 K03 K04 X01").split()
# X01 concerns the destination row text, not the paper: the computation
# confirms the paper and records that the row's quoted bound is not binding.
EXPECTED = {i: "holds" for i in ORDER}
EXPECTED["X01"] = "corrected"
# Hash of the canonical summary, agreed with independent/independent_check.py.
PINNED_SUMMARY_SHA256 = (
    "2a63a0ade73da43209eade0901c24f576aec844c17c66da39cb86f55e46771a3")

CONTROL = None
VERDICT = {}
VALUES = {}


class CheckFailure(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise CheckFailure(msg)


def fr(x):
    x = Fr(x)
    return str(x.numerator) if x.denominator == 1 else f"{x.numerator}/{x.denominator}"


# ---------------------------------------------------------------- parameters

def radix():
    return 100


def subclass_eqs():
    """The five subclass equations; the control drops N_Tm - N_Um = 0."""
    if CONTROL == "drop-Tm-Um-equation":
        return SUBCLASS_EQS[:4]
    return SUBCLASS_EQS


P0 = 100 ** 11


def K_of(c):
    if CONTROL == "K-without-c-plus-one":
        return 25 * c * (1 + 5 * P0)
    return 25 * (c + 1) * (1 + 5 * P0)


def R_of(P, n, K):
    factor = 1 if CONTROL == "R-factor-one" else 100
    return factor * (P + n * K + 1)


def d_threshold(K, rho):
    """The printed lower bound max{72K, 120K/rho} of instance.tex:35."""
    if CONTROL == "row-threshold-72K":
        return 72 * K
    return max(72 * K, 120 * K / rho)


def scales(Qn):
    """gamma, mu, nu of eq. (item-size), instance.tex:319-321."""
    gamma = sp.Rational(1, 1000 * P0)
    mu = gamma / (10 * Qn) if CONTROL == "mu-scale-ten" else gamma / (1000 * Qn)
    nu = mu / 1000
    return gamma, mu, nu


# ------------------------------------------------------ inequality certificate

def nonneg_poly(expr, lows, strict=False):
    """Certify expr >= 0 (> 0 if strict) for all real x >= lows[x], expr a
    polynomial: shift x = lo + y and require nonnegative coefficients."""
    shifted = sp.expand(expr.subs({x: lo + x for x, lo in lows.items()},
                                  simultaneous=True))
    gens = list(lows)
    poly = sp.Poly(shifted, *gens) if gens else sp.Poly(shifted)
    coeffs = poly.as_dict()
    if not all(c.is_Rational for c in coeffs.values()):
        return False   # a symbol outside the certified box: no certificate
    if any(sp.Rational(c) < 0 for c in coeffs.values()):
        return False
    if strict:
        const = coeffs.get(tuple(0 for _ in gens), 0)
        return sp.Rational(const) > 0
    return True


def positive_rational(expr, lows, strict=True):
    """Certify a rational function is > 0 (>= 0) on the box via its
    numerator and denominator (denominator certified strictly positive)."""
    # Every denominator occurring in the expression as written must have a
    # certified strict sign on the box, so that sympy's cancellation in
    # together() cannot hide an excluded point (AI review finding).
    for p in sp.sympify(expr).atoms(sp.Pow):
        if p.exp.is_negative:
            base = sp.expand(p.base)
            if not (nonneg_poly(base, lows, strict=True)
                    or nonneg_poly(-base, lows, strict=True)):
                return False
    num, den = sp.fraction(sp.together(expr))
    num, den = sp.expand(num), sp.expand(den)
    if nonneg_poly(den, lows, strict=True):
        return nonneg_poly(num, lows, strict=strict)
    if nonneg_poly(-den, lows, strict=True):
        return nonneg_poly(-num, lows, strict=strict)
    return False


ITEMS = {}


def item(ident):
    def deco(fn):
        ITEMS[ident] = fn
        return fn
    return deco


# ------------------------------------------------------------- encoding data

ROLE = {"Tp": "X", "Tm": "X", "Srow": "X", "Zanc": "A", "Yanc": "A",
        "Up": "U", "Um": "U", "Waux": "U", "DM": "D", "DG": "D",
        "FT": "F", "FM": "F", "FG": "F"}
SUBCLASSES = tuple(ROLE)
ROLES = ("X", "A", "U", "D", "F")
SUBCLASS_EQS = ((("Tp", 1), ("Tm", 1), ("FT", -1)),
                (("Zanc", 1), ("FT", -1), ("FM", -1)),
                (("Up", 1), ("Um", 1), ("FT", -1), ("FM", -1)),
                (("DM", 1), ("FT", -1), ("FM", -1)),
                (("Tm", 1), ("Um", -1)))
TABLE = (("Tp", "Zanc", "Up", "DM", "FT"),
         ("Tm", "Zanc", "Um", "DM", "FT"),
         ("Srow", "Zanc", "Up", "DM", "FM"),
         ("Srow", "Yanc", "Waux", "DG", "FG"))


def delta(s):
    """Coefficients delta_0..delta_9 of subclass s (instance.tex:291-305)."""
    out = [5 * (ROLE[s] == r) - 1 for r in ROLES]
    for eq in subclass_eqs():
        out.append(sum(c for t, c in eq if t == s))
    return out


def primary(s):
    return sum(radix() ** j * c for j, c in enumerate(delta(s)))


def five_multisets():
    return itertools.combinations_with_replacement(SUBCLASSES, 5)


def totals(ms):
    return [sum(col) for col in zip(*(delta(s) for s in ms))]


# ------------------------------------------------------------ geometry model

def complete_tree(arity, depth):
    """children lists of a complete arity-ary tree of the given depth."""
    children = {(): []}
    frontier = [()]
    for _ in range(depth):
        nxt = []
        for v in frontier:
            for j in range(1, arity + 1):
                c = v + (j,)
                children[v].append(c)
                children[c] = []
                nxt.append(c)
        frontier = nxt
    return children


def embed(children, root_left, lam):
    """Closed cells [left, right] of every node (instance.tex:66-75)."""
    cells = {(): (Fr(root_left), Fr(root_left + 1))}
    stack = [()]
    while stack:
        v = stack.pop()
        a = cells[v][0]
        ell = len(v) + 1
        for j, c in enumerate(children[v], start=1):
            cells[c] = (a + 4 * j * lam[ell], a + (4 * j + 1) * lam[ell])
            stack.append(c)
    return cells


def toy_geometry(Dstar, L, R, m, deg):
    """A toy embedding: complete trees, R positions per edge, m edges, of
    which `deg` are incident to the label (positions (e, j), e <= deg)."""
    g = Fr(1, 16 * (R + 1) ** m)
    lam = {ell: g / Fr(100 * (Dstar + 1)) ** ell for ell in range(1, L + 1)}
    Delta = lam[L] / 10
    plus = embed(complete_tree(Dstar, L), 0, lam)
    minus = embed(complete_tree(Dstar, L), 4, lam)
    H = {(e, j): j * (R + 1) ** (e - 1) - 1
         for e in range(1, m + 1) for j in range(1, R + 1)}
    b = {r: Fr(1, 2) + g * h for r, h in H.items()}
    beta = {e: g * ((R + 1) ** (e - 1) - 1) for e in range(1, m + 1)}
    jobs = {r: (b[r] - Delta, b[r]) for r in b if r[0] <= deg}
    return dict(g=g, lam=lam, Delta=Delta, plus=plus, minus=minus, H=H, b=b,
                beta=beta, jobs=jobs, Dstar=Dstar, L=L, R=R, m=m)


TOY_GRID = [(Ds, L, R, m) for Ds in (1, 2, 3) for L in (1, 2, 3)
            for R in (1, 2, 3) for m in (1, 2, 3)]


def gap(c1, c2):
    lo, hi = sorted([c1, c2])
    return hi[0] - lo[1]


# ===================================================================== items

@item("G01")
def g01():
    bound = 4 * sum(radix() ** j for j in range(len(delta("Tp"))))
    VALUES["primary_abs_bound"] = str(bound)
    need(P0 == 100 ** 11, "P0")
    need(bound < P0, f"4 sum 100^j = {bound} not < P0")
    need(max(abs(primary(s)) for s in SUBCLASSES) <= bound, "|p| <= bound")


@item("G02")
def g02():
    K0 = K_of(0)
    VALUES["K_c0"] = str(K0)
    need(K0 == 25 * (1 + 5 * P0), "K(0) = 25(1+5P0)")
    # ~1.25e24 as quoted in the row: 1.25e24 <= K0 < 1.26e24
    need(125 * 10 ** 22 <= K0 < 126 * 10 ** 22, "K(0) ~ 1.25e24")
    c = sp.Symbol("c")
    need(sp.expand(K_of(c) - 25 * (c + 1) * (1 + 5 * P0)) == 0, "K(c)")


@item("G03")
def g03():
    K = sp.Symbol("K", positive=True)
    rho = sp.Symbol("rho", positive=True)
    # 120K/rho >= 72K  iff  rho <= 5/3
    need(sp.solve_univariate_inequality(120 / rho >= 72, rho, relational=False)
         == sp.Interval.Lopen(0, sp.Rational(5, 3)), "crossover rho = 5/3")
    t8 = d_threshold(1, Fr(1, 8))
    t96 = d_threshold(1, Fr(1, 96))
    VALUES["d_min_over_K"] = f"rho=1/8:{fr(t8)} rho=1/96:{fr(t96)}"
    need(t8 == 960 and t96 == 11520, f"thresholds {t8}, {t96}")


@item("G04")
def g04():
    Ds = sp.Symbol("Dstar")
    # ell > 1: (4D*+1) lambda_ell < lambda_{ell-1}  iff 4D*+1 < 100(D*+1)
    need(nonneg_poly(100 * (Ds + 1) - (4 * Ds + 1), {Ds: 1}, strict=True),
         "4D*+1 < 100(D*+1)")
    # ell = 1: (4D*+1) lambda_1 = (4D*+1) g / (100(D*+1)) < g/25 < 1/10
    lhs = (4 * Ds + 1) / (100 * (Ds + 1))
    need(positive_rational(sp.Rational(1, 25) - lhs, {Ds: 1}), "< g/25")
    # g = 1/(16 Y) with Y = (R+1)^m >= 2 for R, m >= 1, so g/25 < 1/10
    Y = sp.Symbol("Y", positive=True)
    need(positive_rational(sp.Rational(1, 10) - 1 / (25 * 16 * Y), {Y: 2}),
         "g/25 < 1/10")


@item("G05")
def g05():
    R, X = sp.symbols("R X", positive=True)  # X = (R+1)^(e-1)
    j = sp.Symbol("j")
    H = lambda jj, XX: jj * XX - 1
    theta = X - 1
    need(sp.expand(H(j + 1, X) - H(j, X) - X) == 0, "within-edge step")
    need(sp.expand(H(1, X * (R + 1)) - H(R, X) - X) == 0, "edge boundary step")
    need(sp.expand(theta + 1 - X) == 0, "theta_e + 1 = step")
    theta_next = X * (R + 1) - 1
    need(sp.expand(theta_next - theta - R * X) == 0, "theta_{e+1}-theta_e = R X")
    need(sp.expand(R * X - (H(R, X) + 1)) == 0, "R X = H_{e,R} + 1")


@item("G06")
def g06():
    for R in range(1, 6):
        for m in range(1, 5):
            H = {(e, j): j * (R + 1) ** (e - 1) - 1
                 for e in range(1, m + 1) for j in range(1, R + 1)}
            th = {e: (R + 1) ** (e - 1) - 1 for e in range(1, m + 1)}
            pos = sorted(H)
            for r in pos:
                for r2 in pos:
                    if r2 > r:
                        need(H[r2] - H[r] >= th[r[0]] + 1, f"order R={R} {r} {r2}")
            for e in th:
                for f in th:
                    if f > e:
                        need(th[f] - th[e] >= H[(e, R)] + 1, f"theta R={R} {e} {f}")
                        if f == e + 1:
                            need(th[f] - th[e] == H[(e, R)] + 1, "equality")


@item("G07")
def g07():
    R, m = sp.symbols("R m", positive=True)
    Y = sp.Symbol("Y", positive=True)  # (R+1)^(m-1) >= 1
    Hmax = R * Y - 1
    need(nonneg_poly(Y * (R + 1) - 1 - Hmax, {R: 1, Y: 1}, strict=True),
         "H_max < (R+1)^m")
    # H_{e,j} = jX - 1 <= H_max for 1 <= j <= R, 1 <= e <= m: write
    # j = R - a (a >= 0), Y = X Z with Z = (R+1)^(m-e) >= 1
    X, Z, a = sp.symbols("X Z a")
    Hej = (R - a) * X - 1
    need(nonneg_poly(R * X * Z - 1 - Hej, {R: 1, X: 1, Z: 1, a: 0}),
         "H_{e,j} <= H_max")
    need(nonneg_poly(Hej.subs(a, R - 1), {R: 1, X: 1}), "H_{e,j} >= 0")
    for toy in TOY_GRID:
        T = toy_geometry(*toy, deg=toy[3])
        for r, bb in T["b"].items():
            need(Fr(1, 2) <= bb < Fr(9, 16), f"b_r range {toy} {r}")


@item("G08")
def g08():
    g, Ds = sp.symbols("g Dstar", positive=True)
    lam1 = g / (100 * (Ds + 1))
    Delta_max = lam1 / 10       # Delta = lambda_L/10 <= lambda_1/10
    need(sp.simplify(lam1 + 2 * Delta_max - sp.Rational(6, 5) * lam1) == 0,
         "lambda_1 + 2 lambda_1/10 = 6/5 lambda_1")
    # (3g/500 - (6/5) lambda_1)/g, with g > 0 divided out by hand
    need(positive_rational(sp.Rational(3, 500) - sp.Rational(6, 5) / (100 * (Ds + 1)),
                           {Ds: 1}, strict=False), "6/5 lambda_1 <= 3g/500")
    need(sp.Rational(3, 500) < 1, "3g/500 < g")
    need(sp.Rational(11, 10) < 3, "11/10 < 3")
    # lambda_1 + Delta < g - Delta  iff  lambda_1 + 2 Delta < g
    for toy in TOY_GRID:
        T = toy_geometry(*toy, deg=1)
        lam, D_, gg = T["lam"], T["Delta"], T["g"]
        need(D_ < gg <= Fr(1, 16), "Delta < g <= 1/16")
        for ell in lam:
            need(D_ <= lam[ell] / 10, "Delta <= lambda/10")
            need(lam[ell] + D_ <= Fr(11, 10) * lam[ell] < 3 * lam[ell], "11/10")
        need(lam[1] + 2 * D_ <= Fr(6, 5) * lam[1] <= Fr(3, 500) * gg < gg, "chain")
        need(lam[1] + D_ < gg - D_, "lambda_1 + Delta < g - Delta")


@item("G09")
def g09():
    n_cells = 0
    for toy in TOY_GRID:
        T = toy_geometry(*toy, deg=toy[3])
        lam, D_, gg = T["lam"], T["Delta"], T["g"]
        trees = (T["plus"], T["minus"])
        roots = ((Fr(0), Fr(1)), (Fr(4), Fr(5)))
        bydepth = {}
        for tree, root in zip(trees, roots):
            for v, cell in tree.items():
                n_cells += 1
                if v:
                    parent = tree[v[:-1]]
                    need(parent[0] <= cell[0] and cell[1] <= parent[1],
                         f"child inside parent {toy} {v}")
                    need(root[0] <= cell[0] and cell[1] <= root[0] + Fr(1, 10),
                         f"first tenth {toy} {v}")
                    bydepth.setdefault(len(v), []).append(cell)
            for v, kids in (complete_tree(toy[0], toy[1])).items():
                if not kids:
                    continue
                a = tree[v][0]
                kc = sorted(tree[c] for c in kids)
                ell = len(v) + 1
                for c1, c2 in zip(kc, kc[1:]):
                    need(c2[0] - c1[1] == 3 * lam[ell], f"sibling gap {toy} {v}")
                need(kc[-1][1] - a == (4 * len(kids) + 1) * lam[ell],
                     f"last child at (4D+1) lambda {toy} {v}")
        for ell, cells in bydepth.items():
            cells.sort()
            for c1, c2 in zip(cells, cells[1:]):
                need(gap(c1, c2) >= 3 * lam[ell], f"depth gap {toy} {ell}")
                need(gap(c1, c2) > lam[ell] + D_, "meets at most one cell")
        jobs = sorted(T["jobs"].values())
        for c1, c2 in zip(jobs, jobs[1:]):
            need(gap(c1, c2) >= gg - D_, f"job gap {toy}")
            need(gap(c1, c2) > lam[1] + D_, "meets at most one job cell")
        L = T["L"]
        tests = [cell for tree in trees for v, cell in tree.items() if len(v) == L]
        tests += jobs
        tests.sort()
        for c1, c2 in zip(tests, tests[1:]):
            # half-open [l, r): disjoint iff next left >= previous right
            need(c2[0] >= c1[1], f"tests disjoint {toy}")
    VALUES["toy_cells"] = f"{len(TOY_GRID)} {n_cells}"


# ------------------------------------------------------------- inventories

GRAPHS = {
    "K4": (4, [(1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)]),
    "P3": (3, [(1, 2), (2, 3)]),
    "K3+iso": (4, [(1, 2), (1, 3), (2, 3)]),
    "star": (5, [(1, 2), (1, 3), (1, 4), (1, 5)]),
}
d_, R_, Vp, Vm, P_, k_ = sp.symbols("d R Vp Vm P k")


def inventory(n, edges):
    """Subclass counts of instance.tex:190-257 with symbolic d, R, |V(T+)|,
    |V(T-)|, P, k; labelled subclasses are dicts label -> count."""
    deg = {v: sum(v in e for e in edges) for v in range(1, n + 1)}
    tp = {v: d_ * Vp + P_ for v in deg}
    tm = {v: d_ * Vm for v in deg}
    t = {v: tp[v] + tm[v] for v in deg}
    J = {v: d_ * R_ * deg[v] for v in deg}
    m = len(edges)
    lab = {
        "Tp": tp, "Tm": tm, "Srow": {v: 2 * J[v] for v in deg},
        "Zanc": {v: t[v] + J[v] for v in deg}, "Yanc": J,
        "DM": {v: t[v] + J[v] for v in deg}, "DG": J,
    }
    glob = {
        "Up": sum(tp[v] + J[v] for v in deg), "Um": sum(tm.values()),
        "Waux": 2 * d_ * R_ * m,
        "FT": sum(t.values()), "FM": sum(J.values()), "FG": sum(J.values()),
    }
    N = {s: sp.expand(sum(lab[s].values())) for s in lab}
    N.update({s: sp.expand(v) for s, v in glob.items()})
    B = sp.expand(sum(t[v] + 2 * J[v] for v in deg))
    return dict(N=N, lab=lab, B=B, t=t, tp=tp, tm=tm, J=J, deg=deg, m=m)


@item("C01")
def c01():
    for name, (n, edges) in GRAPHS.items():
        I = inventory(n, edges)
        lows = {d_: 1, Vp: 2, Vm: 2, P_: 1, R_: 1}
        for v in I["deg"]:
            need(nonneg_poly(I["t"][v] - (P_ + 2 * d_), lows), "t_v >= P+2d")
            need(sp.expand(I["J"][v] - d_ * R_ * I["deg"][v]) == 0, "J_v")
            zero_len = I["t"][v] + I["J"][v] - P_
            need(nonneg_poly(zero_len - (2 * d_ + I["J"][v]), lows), "zero-length DM")
        # length-one stocks fit: d k <= #Up, d(n-k) <= #Um for 0 <= k <= n
        for kk in range(0, n + 1):
            need(nonneg_poly(I["N"]["Up"] - d_ * kk, lows), f"Up stock {name}")
            need(nonneg_poly(I["N"]["Um"] - d_ * (n - kk), lows), f"Um stock {name}")


@item("C02")
def c02():
    for name, (n, edges) in GRAPHS.items():
        I = inventory(n, edges)
        for r in ROLES:
            tot = sum(I["N"][s] for s in SUBCLASSES if ROLE[s] == r)
            need(sp.expand(tot - I["B"]) == 0, f"role {r} total != B ({name})")
        need(sp.expand(sum(I["J"].values()) - 2 * d_ * R_ * len(edges)) == 0,
             "sum J_v = 2dmR")
        for v in I["deg"]:
            X = sum(I["lab"][s][v] for s in ("Tp", "Tm", "Srow"))
            A = sum(I["lab"][s][v] for s in ("Zanc", "Yanc"))
            D = sum(I["lab"][s][v] for s in ("DM", "DG"))
            want = I["t"][v] + 2 * I["J"][v]
            need(all(sp.expand(z - want) == 0 for z in (X, A, D)), "labelwise")


@item("C03")
def c03():
    for name, (n, edges) in GRAPHS.items():
        I = inventory(n, edges)
        tconst = d_ * (Vp + Vm) + P_
        need(sp.expand(I["B"] - (n * tconst + 4 * d_ * len(edges) * R_)) == 0,
             f"B = nt + 4dmR ({name})")


# --------------------------------------------------------------- encoding

@item("E01")
def e01():
    mx = max(abs(c) for s in SUBCLASSES for c in delta(s))
    VALUES["max_abs_coefficient"] = str(mx)
    need(mx <= 4, "coefficients bounded by 4")


@item("E02")
def e02():
    role_rng = [10 ** 9, -10 ** 9]
    sub_rng = [10 ** 9, -10 ** 9]
    for ms in five_multisets():
        tt = totals(ms)
        role_rng = [min(role_rng[0], *tt[:5]), max(role_rng[1], *tt[:5])]
        sub_rng = [min(sub_rng[0], *tt[5:]), max(sub_rng[1], *tt[5:])]
    VALUES["total_ranges"] = f"role {role_rng[0]} {role_rng[1]} sub {sub_rng[0]} {sub_rng[1]}"
    need(-5 <= role_rng[0] and role_rng[1] <= 20, "role totals in [-5,20]")
    need(-5 <= sub_rng[0] and sub_rng[1] <= 5, "other totals in [-5,5]")


@item("E03")
def e03():
    count = 0
    for ms in five_multisets():
        count += 1
        tt = totals(ms)
        ptot = sum(primary(s) for s in ms)
        need((ptot == 0) == all(x == 0 for x in tt),
             f"radix argument fails at {ms}")
    VALUES["five_multisets"] = str(count)
    need(count == 6188, "6188 multisets")


@item("E04")
def e04():
    zero = sorted(tuple(sorted(ms)) for ms in five_multisets()
                  if sum(primary(s) for s in ms) == 0)
    table = sorted(tuple(sorted(t)) for t in TABLE)
    VALUES["zero_score_multisets"] = str(len(zero))
    need(zero == table, f"zero-score multisets {zero} != table")


@item("E05")
def e05():
    for t in TABLE:
        need(len({ROLE[s] for s in t}) == 5, "one item per role")
        need(all(x == 0 for x in totals(t)), f"pattern {t} violates an equation")


@item("E06")
def e06():
    Qn = sp.Symbol("Q_n", positive=True)
    gamma, mu, nu = scales(Qn)
    worst = gamma * P0 + mu * 2 * Qn + nu * 6
    printed = sp.Rational(1, 1000) + sp.Rational(2, 10 ** 6 * P0) \
        + 6 / (10 ** 9 * P0 * Qn)
    need(sp.simplify(worst - printed) == 0, "perturbation bound")
    need(positive_rational(sp.Rational(1, 30) - printed, {Qn: 3}), "< 1/30")
    need(sp.Rational(1, 5) - sp.Rational(1, 30) == sp.Rational(1, 6)
         and sp.Rational(1, 5) + sp.Rational(1, 30) == sp.Rational(7, 30),
         "1/6 and 7/30")


@item("E07")
def e07():
    Qn = sp.Symbol("Q_n", positive=True)
    gamma, mu, nu = scales(Qn)
    ratio = sp.simplify((10 * Qn * mu + 30 * nu) / gamma)
    need(sp.simplify(ratio - (sp.Rational(1, 100) + sp.Rational(3, 100000) / Qn)) == 0,
         f"(10Q mu+30nu)/gamma = {ratio}")
    need(positive_rational(1 - ratio, {Qn: 3}), "ratio < 1")
    r2 = sp.simplify(30 * nu / mu)
    VALUES["scale_ratios"] = f"{r2}"
    need(r2 == sp.Rational(3, 100), "30nu/mu = 3/100")


@item("E08")
def e08():
    for name, (n, edges) in GRAPHS.items():
        I = inventory(n, edges)
        ptot = sp.expand(sum(I["N"][s] * primary(s) for s in SUBCLASSES))
        need(ptot == 0, f"sum p = {ptot} ({name})")
        qtot = 0
        for v in I["deg"]:
            X = sum(I["lab"][s][v] for s in ("Tp", "Tm", "Srow"))
            A = sum(I["lab"][s][v] for s in ("Zanc", "Yanc"))
            D = sum(I["lab"][s][v] for s in ("DM", "DG"))
            qtot += 3 ** v * (X + D - 2 * A)
        need(sp.expand(qtot) == 0, f"sum q ({name})")


@item("E09")
def e09():
    for n in range(1, 8):
        for vx, vd, va in itertools.product(range(1, n + 1), repeat=3):
            s = 3 ** vx + 3 ** vd - 2 * 3 ** va
            if s <= 0:
                need(vx <= va and vd <= va, f"label order {vx},{vd},{va}")
            need((s == 0) == (vx == vd == va), "equality case")


# ------------------------------------------------------------- denominators

@item("N01")
def n01():
    R, m, Ds, L, ell, n = sp.symbols("R m Dstar L ell n", positive=True)
    W = 100 * (Ds + 1)
    Dgeom = 160 * (R + 1) ** m * W ** L
    g = 1 / (16 * (R + 1) ** m)
    need(sp.simplify(g * Dgeom - 10 * W ** L) == 0, "g D_geom")
    lam = g * W ** (-ell)
    need(sp.simplify(lam * Dgeom - 10 * W ** (L - ell)) == 0, "lambda D_geom")
    need(sp.simplify(lam.subs(ell, L) / 10 * Dgeom) == 1, "Delta D_geom = 1")
    Dsize = 10 ** 9 * P0 * 3 ** n * Dgeom
    Qn = 3 ** n
    gamma, mu, nu = scales(Qn)
    need(sp.simplify(gamma * Dsize / Dgeom) == 10 ** 6 * 3 ** n, "gamma")
    need(sp.simplify(mu * Dsize / Dgeom) == 1000, "mu")
    need(sp.simplify(nu * Dsize / Dgeom) == 1, "nu")
    need(sp.Rational(1, 5) * 10 ** 9 * P0 == 2 * 10 ** 8 * P0, "1/5 D_size")


@item("N02")
def n02():
    for toy in TOY_GRID:
        T = toy_geometry(*toy, deg=toy[3])
        Ds, L, R, m = toy
        Dgeom = 160 * (R + 1) ** m * (100 * (Ds + 1)) ** L
        coords = set()
        for tree in (T["plus"], T["minus"]):
            for cell in tree.values():
                coords.update(cell)
                coords.update(-x for x in cell)
        coords.update(T["b"].values())
        coords.update(T["lam"].values())
        coords.add(T["Delta"])
        for r, (lo, hi) in T["jobs"].items():
            coords.update((lo, hi, -lo, -hi, -hi - T["beta"][r[0]]))
        for e, be in T["beta"].items():
            coords.update((be, be + T["Delta"]))
        coords.update((Fr(0), Fr(-1), Fr(1)))
        for w in coords:
            need((w * Dgeom).denominator == 1, f"D_geom {toy} {w}")
        # a = (1/5 + gamma p + mu q) + nu w, and nu w D_size = w D_geom, so
        # D_size a is an integer iff the first part times D_size is.
        for nn in range(1, 6):
            Qn = 3 ** nn
            g_, mu_, nu_ = (Fr(int(x.p), int(x.q)) for x in scales(Qn))
            Dsize = 10 ** 9 * P0 * 3 ** nn * Dgeom
            need(nu_ * Dsize == Dgeom, "nu D_size = D_geom")
            for s in SUBCLASSES:
                for v in range(1, nn + 1):
                    for qv in (0, 3 ** v, -2 * 3 ** v):
                        a0 = Fr(1, 5) + g_ * primary(s) + mu_ * qv
                        need((a0 * Dsize).denominator == 1, "D_size")


# ------------------------------------------------------------- primary loss

@item("L01")
def l01():
    c = sp.Symbol("c")
    loss = 25 * c + 5 * (25 * c * P0)
    need(sp.expand(loss - 25 * c * (1 + 5 * P0)) == 0, "25c + 5(25cP0)")
    need(nonneg_poly(K_of(c) - loss, {c: 0}, strict=True), "loss < K for c >= 0")


@item("L02")
def l02():
    # labels {1,2,3}, two items of role A and two of role r per label; every
    # set of table pairs (A item, r item) with v_r <= v_A, items used once.
    labels = (1, 2, 3)
    Aitems = [(v, i) for v in labels for i in range(2)]
    ritems = [(v, i) for v in labels for i in range(2)]
    allowed = [(a, r) for a in Aitems for r in ritems if r[0] <= a[0]]
    n_match = 0

    def rec(idx, usedA, usedR, pairs):
        nonlocal n_match
        if idx == len(allowed):
            n_match += 1
            for h in range(0, 4):
                S = set(range(1, h + 1))
                OA = sum(1 for a in Aitems if a[0] in S and a not in usedA)
                Or = sum(1 for r in ritems if r[0] in S and r not in usedR)
                Er = sum(1 for a, r in pairs if r[0] in S and a[0] not in S)
                need(Er == OA - Or and Er <= OA, f"conservation h={h}")
            return
        a, r = allowed[idx]
        rec(idx + 1, usedA, usedR, pairs)
        if a not in usedA and r not in usedR:
            rec(idx + 1, usedA | {a}, usedR | {r}, pairs + [(a, r)])

    rec(0, frozenset(), frozenset(), [])
    VALUES["conservation_matchings"] = str(n_match)


# ------------------------------------------------------- good-tuple feasibility

@item("F01")
def f01():
    b, z, lu, ld, Dl = sp.symbols("b z lenU lenD Delta")
    for short in (0, 1):
        w = [b - Dl * short, -z, -lu, -ld, 0]   # row, Zanc, U, DM, flag
        h = b - Dl * short - lu - ld
        need(sp.expand(sum(w) - (h - z)) == 0, "M coordinate sum")
        need(nonneg_poly(b - h, {Dl: 0, lu: 0, ld: 0}), "h <= b")


@item("F02")
def f02():
    pts = [Fr(x, 2) for x in range(-2, 7)]
    for h, bb in itertools.product(pts, repeat=2):
        if h > bb:
            continue
        for a in pts + [Fr(x, 4) for x in range(-3, 13, 2)]:
            need((h <= a) == ((bb <= a) + (h <= a < bb) == 1), "prefix split")
            need((bb <= a) + (h <= a < bb) <= 1, "disjoint events")


@item("F03")
def f03():
    br, brp, bf, be, Dl = sp.symbols("b_r b_rp beta_f beta_e Delta")
    for short, nonpermit in itertools.product((0, 1), repeat=2):
        w = [brp - Dl * short, -br - be, bf + Dl * nonpermit, 0, 0]
        printed = brp - br + bf - be + Dl * (nonpermit - short)
        need(sp.expand(sum(w) - printed) == 0, "G coordinate sum")


@item("F04")
def f04():
    count = 0
    for toy in TOY_GRID:
        T = toy_geometry(*toy, deg=toy[3])
        b, beta, D_, g = T["b"], T["beta"], T["Delta"], T["g"]
        for r in b:
            for rp in b:
                for f in beta:
                    for short, nonpermit in itertools.product((0, 1), repeat=2):
                        s = b[rp] - b[r] + beta[f] - beta[r[0]] \
                            + D_ * (nonpermit - short)
                        count += 1
                        if rp > r or f > r[0]:
                            need(s >= g - D_ > 0, f"exclusion {toy} {r} {rp} {f}")
                        if s <= 0:
                            need(rp <= r and f <= r[0], "order conclusion")
                        if rp == r and f == r[0]:
                            need((s <= 0) == (short == 1 or nonpermit == 0),
                                 "exact position rule")
                        if rp == r and short == 0 and s <= 0:
                            need(f < r[0] or nonpermit == 0, "long row resource")
    VALUES["key_cases"] = str(count)


# ------------------------------------------------------------------- trees

def build_tree(d):
    """The auxiliary tree of trees.tex:56-89 with 2d-1 phases.  Returns
    parent, depth, colour (0 none, 1 red, 2 blue) arrays and the quotas."""
    parent, depth, colour = [-1], [0], [0]
    leaves = [0]
    h = 0
    quota = {}
    for _phase in range(2 * d - 1):
        N = len(leaves)
        for i in range(1, N + 1):
            quota[h + i] = 2 ** (i - 1)
        new_leaves = []
        for i, u in enumerate(leaves, start=1):
            M = 2 ** i
            for s in range(M):
                prev = u
                for step in range(1, i + 1):
                    parent.append(prev)
                    depth.append(h + step)
                    colour.append(0)
                    prev = len(parent) - 1
                colour[prev] = 1 if s < M // 2 else 2
                if i < N:
                    chains = 1 + sum(2 ** (j - 1) for j in range(i + 1, N + 1))
                    for _c in range(chains):
                        q = prev
                        for step in range(1, N - i + 1):
                            parent.append(q)
                            depth.append(h + i + step)
                            colour.append(0)
                            q = len(parent) - 1
                        new_leaves.append(q)
                else:
                    new_leaves.append(prev)
        leaves = new_leaves
        h += N
    return parent, depth, colour, quota, h


TREES = {}


def tree(d):
    if d not in TREES:
        TREES[d] = build_tree(d)
    return TREES[d]


@item("T01")
def t01():
    i, j = sp.symbols("i j", integer=True, positive=True)
    s = sp.summation(2 ** (j - 1), (j, 1, i))
    need(sp.simplify(s - (2 ** i - 1)) == 0, "sum 2^(j-1) = 2^i - 1")
    for ii in range(1, 64):
        need(sum(2 ** (jj - 1) for jj in range(1, ii + 1)) == 2 ** ii - 1, "finite")
        need(2 ** (ii - 1) * 2 == 2 ** ii, "p = M_i/2")


@item("T02")
def t02():
    for N in range(1, 40):
        for i in range(1, N):
            budget = sum(2 ** (j - 1) for j in range(i + 1, N + 1))
            chains = 1 + budget
            need(chains == 2 ** N - 2 ** i + 1 and chains > budget, "chains")


@item("T03")
def t03():
    vals = []
    for d in (1, 2):
        parent, depth, colour, quota, L = tree(d)
        nchild = [0] * len(parent)
        for p in parent[1:]:
            nchild[p] += 1
        leaves = [v for v in range(len(parent)) if nchild[v] == 0]
        need(all(depth[v] == L for v in leaves), f"leaf depths d={d}")
        need(sorted(quota) == list(range(1, L + 1)), "each depth one quota")
        red, blue = {}, {}
        for v, c in enumerate(colour):
            if c == 1:
                red[depth[v]] = red.get(depth[v], 0) + 1
            elif c == 2:
                blue[depth[v]] = blue.get(depth[v], 0) + 1
        for ell, p in quota.items():
            need(red.get(ell, 0) == p and blue.get(ell, 0) == p,
                 f"colour counts d={d} depth {ell}")
        vals.append(f"d={d}:L={L},V={len(parent)},leaves={len(leaves)},"
                    f"Dmax={max(nchild)}")
    VALUES["aux_trees"] = " ".join(vals)


@item("T04")
def t04():
    for d in (1, 2):
        parent, depth, colour, quota, L = tree(d)
        n = len(parent)
        nred = [0] * n
        ncol = [0] * n
        for v in range(1, n):
            p = parent[v]
            nred[v] = nred[p] + (colour[v] == 1)
            ncol[v] = ncol[p] + (colour[v] != 0)
        nchild = [0] * n
        for p in parent[1:]:
            nchild[p] += 1
        leaves = [v for v in range(n) if nchild[v] == 0]
        need(all(ncol[v] == 2 * d - 1 for v in leaves), "2d-1 coloured per path")
        for sign, want in ((1, lambda v: nred[v] >= d),
                           (2, lambda v: ncol[v] - nred[v] >= d)):
            keep = [False] * n
            for v in leaves:
                if want(v):
                    keep[v] = True
            need(any(keep), "path family nonempty")
            for v in range(n - 1, 0, -1):
                if keep[v]:
                    keep[parent[v]] = True
            kept_child = [0] * n
            for v in range(1, n):
                if keep[v]:
                    kept_child[parent[v]] += 1
            for v in range(n):
                if keep[v] and depth[v] < L:
                    need(kept_child[v] > 0, "no new leaf above depth L")
            marks = {}
            for v in range(n):
                if keep[v] and colour[v] == sign:
                    marks[depth[v]] = marks.get(depth[v], 0) + 1
            need(all(marks.get(e, 0) <= quota[e] for e in quota), "marks <= p")
            nm = [0] * n
            for v in range(1, n):
                nm[v] = nm[parent[v]] + (keep[v] and colour[v] == sign)
            kept_leaves = [v for v in leaves if keep[v]]
            need(all(nm[v] >= d for v in kept_leaves), ">= d marks per path")


@item("T05")
def t05():
    # d = 1: T+ and T- are single red / blue spines of length L = 1, p_1 = 1.
    parent, depth, colour, quota, L = tree(1)
    need(L == 1 and quota == {1: 1}, "d=1 parameters")
    reds = [v for v in range(len(parent)) if colour[v] == 1]
    blues = [v for v in range(len(parent)) if colour[v] == 2]
    need(len(reds) == 1 and len(blues) == 1, "d=1 trees")
    # nonroot vertices of T+ and T-: one each, at depth 1
    for ap, am in itertools.product((0, 1), repeat=2):
        if ap + am <= quota[1]:
            need(not (ap and am), "combined quota hits both trees")
    # separate markings exist: mark each tree's single depth-1 vertex
    need(1 <= quota[1], "separate marking")


# --------------------------------------------------------------- soundness

d, K, n, k, P, x, u, xi, Np, Bv, rho = sp.symbols(
    "d K n k P x u xi Nprime Bv rho", positive=True)


@item("S01")
def s01():
    need(sp.expand((Bv + d - 3 * K) - (Bv + 3 * K) - (d - 6 * K)) == 0, "d-6K")
    need(sp.expand(2 * d * Np - (d * Np - 3 * K) - (d * Np + 3 * K)) == 0, "dN'+3K")


@item("S02")
def s02():
    lhs, rhs = Bv + d - 3 * K, Bv + 3 * K - xi + x + u
    # lhs <= rhs  iff  u - xi >= d - x - 6K  (difference of the two forms)
    need(sp.expand((rhs - lhs) - ((u - xi) - (d - x - 6 * K))) == 0, "xi correction")
    need(sp.expand(d - 3 * K - xi - (d - u) - (u - xi - 3 * K)) == 0, "u-xi-3K")
    need(sp.expand((u - xi - 3 * K) - (d - x - 9 * K) - ((u - xi) - (d - x - 6 * K)))
         == 0, ">= d-x-9K")


@item("S03")
def s03():
    expr = d - d / 8 - 9 * K - sp.Rational(3, 4) * d   # = d/8 - 9K
    need(sp.expand(expr - (d - 72 * K) / 8) == 0, "d - d/8 - 9K - 3d/4 = (d-72K)/8")


@item("S04")
def s04():
    R = R_of(P, n, K)
    excess = 2 * (R - P) * sp.Rational(3, 4) * d - (d * R + 3 * n * K)
    need(sp.expand(excess - (d / 2 * (R - 3 * P) - 3 * n * K)) == 0, "first form")
    printed = sp.Rational(97, 2) * d * P + (50 * d - 3) * n * K + 50 * d
    need(sp.expand(excess - printed) == 0, "second form")
    need(nonneg_poly(excess, {d: 1, P: 0, n: 0, K: 0}, strict=True), "> 0")


@item("S05")
def s05():
    # d >= 72K  =>  d - 6K > d/8: with d = 72K + y, (7/8)d - 6K = 57K + 7y/8
    y = sp.Symbol("y")
    need(nonneg_poly((d - 6 * K - d / 8).subs(d, 72 * K + y), {K: 1, y: 0},
                     strict=True), "d - 6K > d/8")


@item("S06")
def s06():
    # eq. (sound-residual-plus): dn - n(d - 6K) = 6Kn
    need(sp.expand(d * n - n * (d - 6 * K) - 6 * K * n) == 0, "dn - n(d-6K)")
    need(sp.simplify(6 * K * n / (d / 8) - 48 * K * n / d) == 0, "48Kn/d")
    need(sp.simplify(d * k / (d - 6 * K) - k - 6 * K * k / (d - 6 * K)) == 0,
         "dk/(d-6K) - k")
    # 12Kn/d - 6Kk/(d-6K) >= 0 for k <= n, d >= 12K: put n = k + s, d = 12K + y
    s, y = sp.symbols("s y")
    expr = (12 * K * n / d - 6 * K * k / (d - 6 * K)).subs(
        {n: k + s, d: 12 * K + y}, simultaneous=True)
    need(positive_rational(expr, {K: 1, k: 0, s: 0, y: 0}, strict=False), "<= 12Kn/d")


@item("S07")
def s07():
    need(sp.simplify(12 * K * n / d + 48 * K * n / d - 60 * K * n / d) == 0, "60Kn/d")
    for r in (Fr(1, 8), Fr(1, 96)):
        thr = d_threshold(1, r)          # in units of K
        # 60 K n / d <= rho n  iff  d >= 60K/rho; check at the printed minimum
        need(Fr(60) / thr <= r, f"60/(d/K) <= rho at rho={fr(r)}")
    # the soundness chain itself needs only d >= max{72K, 60K/rho}
    VALUES["chain_minimum_over_K"] = f"rho=1/8:{max(72, 60 * 8)} rho=1/96:{max(72, 60 * 96)}"


# ------------------------------------------------------------- consequences

def min_vertex_cover(nv, edges):
    best = nv
    for mask in range(1 << nv):
        if all((mask >> (a - 1)) & 1 or (mask >> (b - 1)) & 1 for a, b in edges):
            best = min(best, bin(mask).count("1"))
    return best


@item("K01")
def k01():
    nv, edges = GRAPHS["K4"]
    tau = min_vertex_cover(nv, edges)
    bound = 2 + Fr(1, 8) * 4
    VALUES["K4"] = f"tau={tau} k+rho*n={fr(bound)}"
    need(tau == 3 and bound == Fr(5, 2) and bound < tau, "K4 gap")
    # the cover from soundness is an integer <= 5/2, so <= 2 < 3
    need(int(bound) == 2, "floor")


@item("K02")
def k02():
    nv, _ = GRAPHS["K4"]
    R = R_of(P, nv, K)
    need(sp.expand(R - 100 * (P + 4 * K + 1)) == 0, "R = 100(P+4K+1)")
    K0 = K_of(0)
    dmin = d_threshold(K0, Fr(1, 8))
    VALUES["d_min_c0_rho_1_8"] = fr(dmin)
    need(dmin == 960 * K0, "d_min = 960K at rho = 1/8")
    need(dmin >= 1 and Fr(dmin).denominator == 1, "d_min is a natural number")


@item("K03")
def k03():
    eta = Fr(1, 16)
    need(Fr(7, 8) + Fr(1, 16) == 1 - eta, "7/8 + 1/16 = 1 - eta")
    need(Fr(1, 96) < eta / 3, "rho = 1/96 < eta/3")
    M = sp.Symbol("M", positive=True)
    nn, kk = 3 * M, 2 * M
    e = sp.Rational(1, 16)
    need(sp.expand((2 + e) * M - (kk + e / 3 * nn)) == 0, "(2+eta)M = k + eta n/3")


@item("K04")
def k04():
    # all formulas with M in {1, 2} clauses of three literal slots over two
    # variables (literals +-1, +-2, repeats allowed)
    lits = (1, -1, 2, -2)
    clauses = list(itertools.product(lits, repeat=3))
    count = 0
    for M in (1, 2):
        for F in itertools.product(clauses, repeat=M):
            slots = [lit for cl in F for lit in cl]
            nv = len(slots)
            edges = set()
            for c in range(M):
                for a, b in itertools.combinations(range(3 * c, 3 * c + 3), 2):
                    edges.add((a + 1, b + 1))
            for a, b in itertools.combinations(range(nv), 2):
                if slots[a] == -slots[b]:
                    edges.add((a + 1, b + 1))
            maxsat = max(sum(any((lit > 0) == asg[abs(lit) - 1] for lit in cl)
                             for cl in F)
                         for asg in itertools.product((False, True), repeat=2))
            tau = min_vertex_cover(nv, sorted(edges))
            alpha = max(bin(mask).count("1") for mask in range(1 << nv)
                        if not any((mask >> (a - 1)) & 1 and (mask >> (b - 1)) & 1
                                   for a, b in edges))
            need(alpha == maxsat and nv - tau == alpha and tau == 3 * M - maxsat, f"alpha != MAXSAT {F}")
            count += 1
    VALUES["clause_graphs"] = str(count)


# ------------------------------------------------------------ row text

@item("X01")
def x01():
    """Destination row 118 quotes d >= 72K (instance.tex:33-37).  The printed
    condition is d >= max{72K, 120K/rho}; at rho = 1/8 (consequences.tex:10)
    it is d >= 960K, so 72K is implied but not the binding bound."""
    t = d_threshold(1, Fr(1, 8))
    VALUES["row_threshold"] = f"row=72K paper_binding={fr(t)}K"
    if t == 72:
        return "holds"
    need(t > 72, "binding bound below 72K")
    return "corrected"


# ===================================================================== driver

def run_all():
    for ident in ORDER:
        try:
            out = ITEMS[ident]()
            VERDICT[ident] = out if out else "holds"
        except CheckFailure as exc:
            VERDICT[ident] = "fails"
            print(f"# {ident} failure: {exc}")


def summary_text():
    lines = ["family118 canonical summary v1", f"source_commit {SOURCE_COMMIT}"]
    lines += [f"{i} {VERDICT[i]}" for i in ORDER]
    lines += [f"value {k} {VALUES[k]}" for k in sorted(VALUES)]
    lines.append("end")
    return "\n".join(lines) + "\n"


def main(argv=None):
    global CONTROL
    ap = argparse.ArgumentParser()
    ap.add_argument("--negative-control", choices=CONTROLS)
    args = ap.parse_args(argv)
    CONTROL = args.negative_control
    VERDICT.clear()
    VALUES.clear()
    run_all()
    text = summary_text()
    digest = hashlib.sha256(text.encode()).hexdigest()
    sys.stdout.write(text)
    print(f"summary_sha256 = {digest}")
    print(f"# negative control: {CONTROL}")
    ok = all(VERDICT[i] == EXPECTED[i] for i in ORDER)
    if CONTROL is None and digest != PINNED_SUMMARY_SHA256:
        print("# summary hash differs from the pinned hash")
        ok = False
    print("RESULT: holds" if ok else "RESULT: fails")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

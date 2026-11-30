#!/usr/bin/env python3
"""Exact ledger of the numeric margins in "A Coulomb ground-state density
without Kohn-Sham ensemble representation" (openai/math
fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb, build/main.tex and
build/sections/*.tex), family 278.

Implementation 1.  Rational margins use fractions.Fraction.  Margins that
involve pi, square roots or exponentials use python-flint arb balls, and a
comparison counts only when arb certifies it.  Pointwise differential
identities use sympy Function objects in Cartesian (or radial) coordinates
and must cancel to exactly 0.  The finite models of section 4 use exact
rational linear algebra on the 20-dimensional space wedge^3 C^6.

Run:  uv run --no-project --python 3.13 --with-requirements requirements.txt python check.py
No floating point is used for any verdict and no assert is used, so
python -O behaves the same.  --negative-control NAME mutates one hypothesis;
the affected item must then fail and the program exits 1.
"""

import argparse
import hashlib
import itertools
import math
import sys
from fractions import Fraction as Fr

import sympy as sp
from flint import arb, ctx

ctx.prec = 200

SOURCE_COMMIT = "fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb"
CONTROLS = ("mu-fifth", "strip-L5", "a-099", "eta0-1e-200", "cutoff-tenth",
            "C-1000")
ORDER = ("S01 S02 S03 S04 S05 S06 S07 S08 "
         "C01 C02 C03 C04 C05 C06 C07 C08 C09 C10 "
         "A01 A02 A03 A04 A05 A06 A07 A08 A09 A10 A11 A12 A13 A14 "
         "E01 E02 E03 O01 O02 O03 O04 P01 P02 P03 P04 P05 P06").split()
VALUE_ORDER = ("ext_gap_floor_1e8", "strip_series_floor", "third_gap_D100",
               "exp_margin_D100", "a_sq_half", "weighted_div_floor_1e6",
               "spin_ratio_floor_1e6")
# Hash of the canonical summary, agreed with independent/independent_check.py.
PINNED_SUMMARY_SHA256 = (
    "3fef0cccaeb7fb80772699100c0ccffd4f4ad5fe119466a4ee9340b82619bdcb")

CONTROL = None
VERDICT = {}
VALUES = {}
NOTES = []
ITEMS = []


class CheckFailure(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise CheckFailure(msg)


def item(ident):
    def deco(fn):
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
    return deco


def fmt(x):
    x = Fr(x)
    return str(x.numerator) if x.denominator == 1 else \
        f"{x.numerator}/{x.denominator}"


def zero(expr):
    """Exact symbolic zero test."""
    e = sp.simplify(sp.expand(expr))
    if e == 0:
        return True
    return sp.cancel(sp.together(sp.expand(sp.powsimp(e, force=True)))) == 0


def certain_floor(x):
    """floor(x) for an arb ball, certified unique."""
    f = int(math.floor(float(x.mid())))
    for cand in (f - 1, f, f + 1):
        if x >= arb(cand) and x < arb(cand + 1):
            return cand
    raise CheckFailure("floor not certified")


# ------------------------------------------------------------- parameters

D_FIXED = Fr(10) ** 200


def mu():
    return Fr(1, 5) if CONTROL == "mu-fifth" else Fr(1, 10)


def strip_L():
    return 5 if CONTROL == "strip-L5" else 10


def eta0():
    return Fr(1, 10 ** 200) if CONTROL == "eta0-1e-200" else Fr(1, 10 ** 60)


def cutoff():
    """Ratio c in the cutoff region |y| >= c r (02:232-259)."""
    return Fr(1, 10) if CONTROL == "cutoff-tenth" else Fr(1, 3)


def vertical_C():
    return 1000 if CONTROL == "C-1000" else 100


def a_weight():
    return Fr(99, 100) if CONTROL == "a-099" else Fr(49, 50)


PI = arb.pi()


def A(q):
    return arb(q.numerator) / arb(q.denominator) if isinstance(q, Fr) \
        else arb(q)


def holds_for_D_ge_100(poly_in_x, strict=True):
    """poly(x) > 0 (or >= 0) for every 0 < x <= 1/100, x = 1/D.

    Exact: no real root of the polynomial lies in the open interval
    (0, 1/100) (sympy exact real-root isolation over QQ), so its sign is
    constant there; that sign is read off at the interior point 1/200 and
    must be > 0 (a polynomial with no interior root that is zero at 1/200
    is identically zero).  The included endpoint x = 1/100 is checked
    separately: > 0 when strict, >= 0 otherwise."""
    x = sp.Symbol("x")
    p = sp.Poly(sp.expand(poly_in_x).subs(X, x), x)
    if p.is_zero:
        return not strict
    for root in sp.real_roots(p):
        if 0 < root < sp.Rational(1, 100):
            return False
    if not p.eval(sp.Rational(1, 200)) > 0:
        return False
    v = p.eval(sp.Rational(1, 100))
    return bool(v > 0 if strict else v >= 0)


X = sp.Symbol("x", positive=True)


# ---------------------------------------------------------------- section 1

@item("S01")
def s01():
    rho = sp.Symbol("rho", positive=True)
    l = sp.Symbol("l", nonnegative=True)
    f = sp.Function("f")(rho)

    def H(ll, g):
        return (-sp.diff(g, rho, 2) / 2 + ll * (ll + 1) * g / (2 * rho ** 2)
                - g / rho)

    def Aop(ll, g):
        return sp.diff(g, rho) - (ll + 1) * g / rho + g / (ll + 1)

    def Astar(ll, g):
        return -sp.diff(g, rho) - (ll + 1) * g / rho + g / (ll + 1)

    e1 = Astar(l, Aop(l, f)) / 2 - H(l, f) - f / (2 * (l + 1) ** 2)
    e2 = Aop(l, Astar(l, f)) / 2 - H(l + 1, f) - f / (2 * (l + 1) ** 2)
    need(zero(e1), "(1/2)A*A != H_l + 1/(2(l+1)^2)")
    need(zero(e2), "(1/2)AA* != H_{l+1} + 1/(2(l+1)^2)")
    g0 = rho * sp.exp(-rho)
    need(zero(Aop(0, g0)), "rho e^-rho not in ker A_0")
    need(zero(H(0, g0) + g0 / 2), "H_0 rho e^-rho != -1/2 rho e^-rho")
    g1 = rho ** 2 * sp.exp(-rho / 2)
    need(zero(H(1, g1) + g1 / 8), "H_1 rho^2 e^-rho/2 != -1/8")
    # -1/(2(l+1)^2) >= -1/8 for every integer l >= 1:
    # 8 - 2(l+1)^2 ... equivalently (l+1)^2 - 4 = (l-1)(l+3) >= 0.
    li = sp.Symbol("l", integer=True)
    need(sp.expand((li + 1) ** 2 - 4 - (li - 1) * (li + 3)) == 0,
         "(l+1)^2 - 4 = (l-1)(l+3)")
    need(sp.Rational(-1, 2) / (1 + 1) ** 2 == sp.Rational(-1, 8),
         "equality at l = 1")
    need(2 * (Fr(-1, 8) + Fr(1, 2)) == Fr(3, 4), "A0A0* >= 3/4")
    need(Fr(1, 2) * Fr(3, 4) - Fr(1, 2) == Fr(-1, 8), "phi-perp bound -1/8")


@item("S02")
def s02():
    Dd = sp.Symbol("D", positive=True)
    slope = (sp.pi / 2) / (Dd / 2 - Dd / 4)
    need(zero(slope - 2 * sp.pi / Dd), "ramp slope")
    need(zero(slope ** 2 / 2 - 2 * sp.pi ** 2 / Dd ** 2), "IMS cost")
    need(2 * PI ** 2 < 20, "2 pi^2 < 20")
    need(zero(slope ** 2 / 2 / sp.Rational(1, 2) - 4 * sp.pi ** 2 / Dd ** 2),
         "Rayleigh increment")
    need(4 * PI ** 2 < 40, "4 pi^2 < 40")


@item("S03")
def s03():
    # distance from the other nucleus on the inner ball: 2D - D/2 = 3D/2
    need(Fr(1) / Fr(3, 2) == Fr(2, 3) and Fr(2, 3) < 1, "2/(3D) < 1/D")
    need(2 / Fr(1, 4) == 8, "exterior attraction 8/D")
    # Compare the exterior bound with the inner bounds by subtracting the
    # two original sides (the IMS cost -20/D^2 is common to both).
    inner_ground = -sp.Rational(1, 2) - X
    inner_third = -sp.Rational(1, 8) - X
    exterior = -8 * X
    gap1 = sp.expand(exterior - inner_ground)       # 1/2 - 7/D
    gap2 = sp.expand(exterior - inner_third)        # 1/8 - 7/D
    need(holds_for_D_ge_100(gap1, strict=False), "-8/D >= -1/2-1/D")
    need(holds_for_D_ge_100(gap2, strict=False), "-8/D >= -1/8-1/D")
    # exact thresholds: the root in D of each difference
    Dd = sp.Symbol("D", positive=True)
    need(sp.solve(sp.Eq(gap1.subs(X, 1 / Dd), 0), Dd) == [14]
         and sp.solve(sp.Eq(gap2.subs(X, 1 / Dd), 0), Dd) == [56],
         "thresholds D >= 14 and D >= 56")


@item("S04")
def s04():
    rho, R, Dd = sp.symbols("rho R D", positive=True)
    mass = sp.integrate(4 * rho ** 2 * sp.exp(-2 * rho), (rho, R, sp.oo))
    need(zero(mass - sp.exp(-2 * R) * (1 + 2 * R + 2 * R ** 2)), "mass")
    need(sp.integrate(4 * rho ** 2 * sp.exp(-2 * rho), (rho, 0, sp.oo)) == 1,
         "normalization")
    mD = mass.subs(R, Dd / 4)
    need(zero(mD - sp.exp(-Dd / 2) * (1 + Dd / 2 + Dd ** 2 / 8)), "R = D/4")
    need(zero(sp.diff(mD, Dd) + Dd ** 2 * sp.exp(-Dd / 2) / 16),
         "derivative -D^2 e^{-D/2}/16")
    val = arb(-50).exp() * (1 + arb(50) + arb(10000) / 8)
    need(val < arb(1) / 2, "mass at D = 100 < 1/2")


@item("S05")
def s05():
    upper = -sp.Rational(1, 2) + 40 * X ** 2
    lower = -sp.Rational(1, 2) - X - 20 * X ** 2
    need(zero((upper - lower) - (X + 60 * X ** 2)), "d* <= x + 60x^2")
    need(holds_for_D_ge_100(100 * X - X - 60 * X ** 2), "x+60x^2 < 100x")


@item("S06")
def s06():
    lo = 1 - 80 * X ** 2
    hi = 1 + 2 * X + 40 * X ** 2
    # |s^2 - 1| <= max(80x^2, 2x + 40x^2) = 2x + 40x^2 on x <= 1/100
    need(holds_for_D_ge_100((hi - 1) - (1 - lo), strict=False),
         "max is 2x+40x^2")
    need(holds_for_D_ge_100(lo), "1 - 80x^2 > 0")
    # |s - 1| = |s^2 - 1|/(s + 1) <= |s^2 - 1| since s > 0
    total = 2 * (hi - 1)
    need(zero(total - (4 * X + 80 * X ** 2)), "sum bound")
    need(holds_for_D_ge_100(200 * X - total), "4x + 80x^2 < 200x")


@item("S07")
def s07():
    third = -sp.Rational(1, 8) - X - 20 * X ** 2
    second = -sp.Rational(1, 2) + 40 * X ** 2
    gap = third - second
    need(zero(gap - (sp.Rational(3, 8) - X - 60 * X ** 2)), "gap formula")
    need(holds_for_D_ge_100(gap - sp.Rational(1, 5)), "gap > 0.2")
    v = Fr(3, 8) - Fr(1, 100) - Fr(60, 100 ** 2)
    VALUES["third_gap_D100"] = fmt(v)


@item("S08")
def s08():
    c = cutoff()
    fac = 1 + c ** 2
    VALUES["exp_margin_D100"] = fmt(fac - 1 - Fr(2, 100)
                                    - (80 * fac + 40) / Fr(100) ** 2)
    facs = sp.Rational(fac.numerator, fac.denominator)
    k0sq = 1 - 80 * X ** 2
    gsq = 1 + 2 * X + 40 * X ** 2
    margin = facs * k0sq - gsq
    need(holds_for_D_ge_100(margin),
         f"({fmt(fac)})k0^2 - gamma^2 lower bound not > 0 for all D >= 100")
    printed = sp.Rational(1, 9) - 2 * X - sp.Rational(1160, 9) * X ** 2
    need(zero(margin - printed), "(10/9)k0^2 - gamma^2 lower bound differs "
                                 "from 1/9 - 2/D - 1160/(9D^2)")
    need(fac == Fr(10, 9), f"cutoff factor 1 + c^2 = {fmt(fac)}, printed 10/9")
    x = 1 / D_FIXED
    k0_lo = 1 - 200 * x
    g_hi = 1 + 200 * x
    need(k0_lo > 0 and k0_lo ** 2 > Fr(98, 100), "k0 > sqrt(0.98)")
    need(g_hi ** 2 < Fr(98, 100) * fac, "gamma < sqrt(0.98 (1 + c^2))")
    need(Fr(98, 100) * fac == Fr(49, 45), "0.98 * 10/9 = 49/45")


# ---------------------------------------------------------------- section 2

@item("C01")
def c01():
    r, y = sp.symbols("r y", positive=True)
    c = cutoff()
    cs = sp.Rational(c.numerator, c.denominator)
    # on |y| <= 3r/4: r - |y| >= r/4
    need(zero((r - sp.Rational(3, 4) * r) - r / 4), "r - 3r/4 = r/4")
    # rho^2/r^2 = 1 + (|y|/r)^2, minimised at |y| = c r
    need(zero((r ** 2 + (cs * r) ** 2) / r ** 2 - (1 + cs ** 2)), "rho^2")
    need(1 + c ** 2 == Fr(10, 9), f"rho >= sqrt({fmt(1 + c ** 2)}) r, "
                                  "printed sqrt(10/9) r")


@item("C02")
def c02():
    eps = sp.Symbol("epsilon", positive=True)  # 1/r
    w1, w2, w3 = sp.symbols("w1 w2 w3", real=True)
    ys = sp.symbols("a1 a2 a3 b1 b2 b3", real=True)
    om = sp.Matrix([w1, w2, w3])

    def inv_dist(yv):
        # 1/|r omega - y| = eps (1 - 2 eps omega.y + eps^2 |y|^2)^(-1/2),
        # |omega| = 1
        t = -2 * eps * om.dot(yv) + eps ** 2 * yv.dot(yv)
        return eps * sp.series((1 + t) ** sp.Rational(-1, 2), eps, 0, 4) \
            .removeO()

    y1 = sp.Matrix(ys[:3])
    y2 = sp.Matrix(ys[3:])
    W = sp.expand(inv_dist(y1) + inv_dist(y2))
    need(zero(W.coeff(eps, 1) - 2), "W_1 = 2")
    need(zero(W.coeff(eps, 2) - om.dot(y1 + y2)), "W_2 = omega.(y1+y2)")
    Dd = sp.Symbol("D", positive=True)
    ez = sp.Matrix([0, 0, Dd])
    u = sp.expand(-inv_dist(ez) - inv_dist(-ez))
    u = sp.expand(u.subs(w1 ** 2, 1 - w2 ** 2 - w3 ** 2))
    need(zero(u.coeff(eps, 1) + 2), "u = -2/r + ...")
    need(zero(u.coeff(eps, 2)), "U_2 = 0")
    need(zero(u.coeff(eps, 3) + Dd ** 2 * (3 * w3 ** 2 - 1)),
         "U_3 = -D^2(3 omega_z^2 - 1)")


def radial_A():
    r, k = sp.symbols("r k", positive=True)
    lam, M, C = sp.symbols("lambda M C", real=True)
    beta = (2 - 2 * lam) / k - 1
    Arad = sp.exp(-k * r) * r ** beta
    return r, k, lam, M, C, beta, Arad


@item("C03")
def c03():
    r, k, lam, M, C, beta, Arad = radial_A()
    f = Arad * (1 - M / r)
    L = (-(sp.diff(f, r, 2) + 2 * sp.diff(f, r) / r) / 2
         + (k ** 2 / 2 - (2 - 2 * lam) / r - C / r ** 2) * f)
    q = sp.expand(sp.powsimp(sp.expand(L / Arad), force=True))
    q = sp.expand(sp.simplify(q))
    s = sp.Symbol("s", positive=True)  # s = 1/r
    qs = sp.expand(q.subs(r, 1 / s))
    poly = sp.Poly(qs, s)
    coeffs = {m[0]: cf for m, cf in zip(poly.monoms(), poly.coeffs())}
    need(zero(coeffs.get(0, 0)), "r^0 coefficient")
    need(zero(coeffs.get(1, 0)), "r^-1 coefficient")
    need(zero(coeffs.get(2, 0) - (k * M - beta * (beta + 1) / 2 - C)),
         "r^-2 coefficient kM - beta(beta+1)/2 - C")


@item("C04")
def c04():
    r, k, lam, M, C, beta, Arad = radial_A()
    h = sp.Function("h")(r)
    Sh = sp.Function("Sh")(r)     # Delta_S h, an abstract angular operator
    f = Arad * h
    lap = sp.diff(f, r, 2) + 2 * sp.diff(f, r) / r + Arad * Sh / r ** 2
    lhs = (-lap / 2 + (k ** 2 / 2 - (2 - 2 * lam) / r) * f) / Arad
    K0h = -Sh / 2 - beta * (beta + 1) * h / 2
    rhs = (-sp.diff(h, r, 2) / 2 + (k - (beta + 1) / r) * sp.diff(h, r)
           + K0h / r ** 2)
    need(zero(sp.powsimp(sp.expand(lhs - rhs), force=True)),
         "conjugated projected equation")


@item("C05")
def c05():
    r, k, lam, M, C, beta, Arad = radial_A()
    G = sp.Function("G")(r)
    I = sp.Function("I")(r)  # I(r) = int_r^oo e^{-2ks} s^{2(beta+1)} G ds
    Hp = 2 * sp.exp(2 * k * r) * r ** (-2 * (beta + 1)) * I
    Hpp = sp.diff(Hp, r).subs(sp.Derivative(I, r),
                              -sp.exp(-2 * k * r) * r ** (2 * (beta + 1)) * G)
    res = -Hpp / 2 + (k - (beta + 1) / r) * Hp - G
    need(zero(sp.powsimp(sp.expand(res), force=True)), "integrating factor")
    # K_j = -(1/2)Delta_S - (1/2)(beta - j)(beta - j + 1); K_1 - K_0 = beta
    j = sp.Symbol("j")
    Kshift = lambda jj: -(beta - jj) * (beta - jj + 1) / 2
    need(zero(Kshift(1) - Kshift(0) - beta), "K_1 - K_0 = beta")
    # scalar recursion
    s = sp.Symbol("s", positive=True)
    a0, Ka0, Ka1, Ka2, c2, c3 = sp.symbols("a0 Ka0 Ka1 Ka2 c2 c3")
    a1 = (Ka0 + c2 * a0) / k
    a2 = (Ka1 + beta * a1 + c2 * a1 + c3 * a0) / (2 * k)
    hh = a0 + a1 / r + a2 / r ** 2
    Kh = Ka0 + Ka1 / r + Ka2 / r ** 2   # K_0 applied termwise
    expr = (-sp.diff(hh, r, 2) / 2 + (k - (beta + 1) / r) * sp.diff(hh, r)
            + (Kh + c2 * hh) / r ** 2 + c3 * hh / r ** 3)
    es = sp.expand(expr.subs(r, 1 / s))
    need(zero(es.coeff(s, 2)), "order r^-2 cancels")
    need(zero(es.coeff(s, 3)), "order r^-3 cancels")
    need(zero(es.coeff(s, 0)) and zero(es.coeff(s, 1)), "orders 0, 1")


@item("C06")
def c06():
    r, k, lam, M, C, beta, Arad = radial_A()
    s = sp.Symbol("s", positive=True)
    T = {j: sp.Symbol(f"T{j}") for j in (2, 3, 4)}
    ST = {j: sp.Symbol(f"ST{j}") for j in (2, 3, 4)}   # Delta_S T_j
    CT = {(m, j): sp.Symbol(f"C{m}T{j}") for m in (2, 3, 4) for j in (2, 3, 4)}
    BT = {}
    a = sp.symbols("a0 a1 a2")
    QW = {m: sp.Symbol(f"QW{m}phi") for m in (2, 3, 4)}
    # conjugated operator on sum_j A r^-j T_j: kinetic part by direct
    # differentiation, then B_Q, the 1/r Coulomb part and sum_m C_m r^-m
    total = 0
    for j in (2, 3, 4):
        f = Arad * r ** (-j)
        lap = (sp.diff(f, r, 2) + 2 * sp.diff(f, r) / r) * T[j] \
            + f * ST[j] / r ** 2
        kin = (-lap / 2 + (k ** 2 / 2 - (2 - 2 * lam) / r) * f * T[j]) / Arad
        total += kin + r ** (-j) * sp.Symbol(f"BT{j}") \
            + sum(r ** (-j - m) * CT[(m, j)] for m in (2, 3, 4))
    # source -Q W phi f/A
    fa = a[0] + a[1] / r + a[2] / r ** 2
    Wphi = sum(QW[m] / r ** m for m in (2, 3, 4))  # Q W_1 phi = 0
    src = sp.expand(-Wphi * fa)
    S = {2: -a[0] * QW[2],
         3: -a[1] * QW[2] - a[0] * QW[3],
         4: -a[2] * QW[2] - a[1] * QW[3] - a[0] * QW[4]}
    srcs = sp.expand(src.subs(r, 1 / s))
    for j in (2, 3, 4):
        need(zero(srcs.coeff(s, j) - S[j]), f"S_{j}")
    # K_j T acting: K_j = -(1/2)Delta_S - (1/2)(beta-j)(beta-j+1)
    KT = lambda j: -ST[j] / 2 - (beta - j) * (beta - j + 1) * T[j] / 2
    rec = {sp.Symbol("BT2"): S[2],
           sp.Symbol("BT3"): S[3] + 2 * k * T[2],
           sp.Symbol("BT4"): S[4] + 3 * k * T[3] - (KT(2) + CT[(2, 2)])}
    res = sp.expand(sp.powsimp(sp.expand(total), force=True).subs(rec)
                    - src)
    res = sp.expand(sp.simplify(res).subs(r, 1 / s))
    for order in (2, 3, 4):
        need(zero(res.coeff(s, order)), f"order {order} residual")
    need(zero(res.coeff(s, 1)) and zero(res.coeff(s, 0)), "low orders")
    # C_3 enters first at order 5
    need(res.coeff(s, 5).has(CT[(3, 2)]), "C_3 T_2 at order 5")
    # the printed action on a single term r^-j T, for symbolic real j:
    # kinetic + Coulomb part equals -jk r^(-j-1) T + r^(-j-2) K_j T
    # (B_Q and C_m enter linearly by definition of the decomposition)
    jj = sp.Symbol("j", real=True)
    Tg, STg = sp.symbols("Tg STg")
    fj = Arad * r ** (-jj)
    lapj = (sp.diff(fj, r, 2) + 2 * sp.diff(fj, r) / r) * Tg \
        + fj * STg / r ** 2
    kinj = (-lapj / 2 + (k ** 2 / 2 - (2 - 2 * lam) / r) * fj * Tg) / Arad
    Kj = -STg / 2 - (beta - jj) * (beta - jj + 1) * Tg / 2
    need(zero(sp.powsimp(sp.expand(kinj - (-jj * k * r ** (-jj - 1) * Tg
                                           + r ** (-jj - 2) * Kj)),
                         force=True)),
         "action on r^-j T for symbolic j")
    for order in (2, 3, 4):
        need(not sp.expand(total.subs(r, 1 / s)).coeff(s, order)
             .has(*[CT[(3, j)] for j in (2, 3, 4)]), "C_3 below order 5")


@item("C07")
def c07():
    th, ph = sp.symbols("theta phi", real=True)
    c1, c3, c5, Y1, Y2, Yz, b = sp.symbols("c1 c3 c5 Y1 Y2 Yz b", real=True)
    wz = sp.cos(th)
    om = (sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), wz)
    a0 = c1 * wz + c3 * wz ** 3 + c5 * wz ** 5

    def lapS(f):
        return (sp.diff(sp.sin(th) * sp.diff(f, th), th) / sp.sin(th)
                + sp.diff(f, ph, 2) / sp.sin(th) ** 2)

    W2 = om[0] * Y1 + om[1] * Y2 + om[2] * Yz
    eq = {th: sp.pi / 2}
    need(sp.simplify(a0.subs(eq)) == 0, "a0 = 0 at equator")
    need(sp.simplify(lapS(a0).subs(eq)) == 0, "Delta_S a0 = 0 at equator")
    val = sp.simplify(lapS(a0 * W2).subs(eq))
    need(zero(val - 2 * c1 * Yz), "Delta_S(a0 W2) = 2 a0'(0) Y_z")
    # Derive T4|eq from the recursion (02:612-617).  Model: a_i odd
    # quintics in omega_z, Q W_m phi = generic angular polynomials w_m,
    # B_Q^-1 = scalar symbol bi (B_Q acts on ionic variables, so it
    # commutes with functions of omega), C_2 multiplicative in omega.
    d = sp.symbols("d1:4 e1:4 f1:4", real=True)
    a1 = d[0] * wz + d[1] * wz ** 3 + d[2] * wz ** 5
    a2 = d[3] * wz + d[4] * wz ** 3 + d[5] * wz ** 5
    bi, Q, k, beta, C2 = sp.symbols("bi Q k beta C2", real=True)
    w2 = Q * W2
    w3 = Q * (om[0] ** 2 * d[6] + om[2] * d[7] + d[8])
    w4 = Q * (om[1] * om[2] * d[6] + d[7] * om[0] + 1)
    S2 = -a0 * w2
    S3 = -a1 * w2 - a0 * w3
    S4 = -a2 * w2 - a1 * w3 - a0 * w4
    T2 = bi * S2
    T3 = bi * (S3 + 2 * k * T2)
    K2T2 = -lapS(T2) / 2 - (beta - 2) * (beta - 1) * T2 / 2
    T4 = bi * (S4 + 3 * k * T3 - (K2T2 + C2 * T2))
    T4eq = sp.simplify(sp.expand(T4).subs(eq))
    need(zero(sp.simplify(T2.subs(eq))) and zero(sp.simplify(T3.subs(eq))),
         "T2 = T3 = 0 on the equator")
    need(zero(T4eq - sp.simplify((bi * lapS(T2) / 2).subs(eq))),
         "T4|eq = (1/2) B^-1 Delta_S T2|eq")
    need(zero(T4eq + c1 * bi ** 2 * Q * Yz), "T4|eq = -a0'(0) B^-2 Q Y_z phi")


@item("C08")
def c08():
    x, y = sp.symbols("x y", real=True)
    c = 1 / sp.sqrt(2)
    need(zero(c * (2 * x ** 2 + y ** 2) - 2 * x * y
              - c * (sp.sqrt(2) * x - y) ** 2), "minus square identity")
    need(zero(c * (2 * x ** 2 + y ** 2) + 2 * x * y
              - c * (sp.sqrt(2) * x + y) ** 2), "plus square identity")
    # |bG+S|^2 = 2b^2 + s^2 + 2Re<bG,S>, |2Re<bG,S>| <= 2|b|s <= c(2b^2+s^2)
    need(zero((1 - c) * (2 * x ** 2 + y ** 2)
              - (2 * x ** 2 + y ** 2 - c * (2 * x ** 2 + y ** 2))), "bounds")
    # The core ratios b/|F| <= 2 and |bG|/|F| <= 2 sqrt2 follow from the
    # premises |F| >= |M|/2, the down-spin norm b of M and |G| = sqrt2
    # (02:113-124); they are written consequences, not computed here.


@item("C09")
def c09():
    p, k = sp.symbols("p k", positive=True)
    F = [sp.Function(f"F{i}")(p) for i in range(3)]
    D1 = lambda g: sp.diff(g, p) + k * g
    nF = sum(g ** 2 for g in F)
    lhs1 = sp.diff(nF, p) + 2 * k * nF
    need(zero(lhs1 - 2 * sum(g * D1(g) for g in F)), "first identity")
    E = lambda g: sp.diff(g, p) + 2 * k * g
    lhs2 = E(E(nF))
    rhs2 = 2 * sum(D1(g) ** 2 for g in F) + 2 * sum(g * D1(D1(g)) for g in F)
    need(zero(lhs2 - rhs2), "second identity")
    n = sp.Function("n")(p)
    m = sp.exp(2 * k * p) * n
    need(zero(sp.diff(m, p) / m - E(n) / n), "m_p/m")
    need(zero(sp.diff(m, p, 2) / m - E(E(n)) / n), "m_pp/m")
    r2 = sp.sqrt(2)
    need(zero(2 * (2 * r2) - 4 * r2), "first constant 4 sqrt 2")
    need(zero(2 * (2 * r2) ** 2 + 2 * (2 * r2) - (16 + 4 * r2)),
         "second constant 16 + 4 sqrt 2")
    need(arb(4) * arb(2).sqrt() < 100 and 16 + 4 * arb(2).sqrt() < 100,
         "constants < 100")


@item("C10")
def c10():
    c = 1 / sp.sqrt(2)
    ratio = sp.radsimp((1 + c) / (1 - c))
    need(zero(ratio - (3 + 2 * sp.sqrt(2))), "ratio = 3 + 2 sqrt 2")
    need(2 ** 2 * 2 < 3 ** 2, "2 sqrt 2 < 3, so 3 + 2 sqrt 2 < 6")
    need(6 <= 20, "6 <= 20")
    VALUES["spin_ratio_floor_1e6"] = str(
        certain_floor(arb(10) ** 6 * (3 + 2 * arb(2).sqrt())))


# ---------------------------------------------------------------- section 3

@item("A01")
def a01():
    dl, d = sp.symbols("delta d", real=True)
    th = sp.pi / 2 - dl
    need(zero(sp.expand_trig(-d * sp.sin(2 * th)) + d * sp.sin(2 * dl)),
         "sin(2 theta) = sin(2 delta)")
    need(zero(sp.cos(th) ** 2 - sp.sin(dl) ** 2), "cos theta = sin delta")
    need(sp.sin(sp.pi / 2) == 1 and sp.Rational(2) / sp.pi * sp.pi / 2 == 1,
         "endpoint of Jordan's inequality")
    # q(0) = lim d sin(2 delta)/delta = 2d
    need(zero(sp.limit(d * sp.sin(2 * dl) / dl, dl, 0) - 2 * d), "q(0) = 2d")


def cart():
    return sp.symbols("x y z", real=True)


def grad(f, v):
    return [sp.diff(f, c) for c in v]


def lap(f, v):
    return sum(sp.diff(f, c, 2) for c in v)


def dot(a, b):
    return sum(i * j for i, j in zip(a, b))


def div(F, v):
    return sum(sp.diff(Fi, c) for Fi, c in zip(F, v))


def trig_zero(expr, th):
    """Zero test after replacing sin, cos of theta by S, C mod S^2+C^2-1."""
    S, Cc = sp.symbols("S Cc")
    e = sp.expand(sp.expand_trig(expr)).subs({sp.sin(th): S, sp.cos(th): Cc})
    num = sp.numer(sp.together(e))
    num = sp.expand(num)
    _, rem = sp.reduced(num, [S ** 2 + Cc ** 2 - 1], S, Cc)
    return sp.expand(rem) == 0


@item("A02")
def a02():
    v = cart()
    q = sp.Function("q")(*v)         # sqrt(n), positive
    th = sp.Function("theta")(*v)
    d = sp.Symbol("d", positive=True)
    n = q ** 2
    # Euler equation div(n grad theta) = -d n sin(2 theta), solved for th_zz
    tzz = sp.Derivative(th, v[2], 2)
    euler = div([n * gi for gi in grad(th, v)], v) + d * n * sp.sin(2 * th)
    sol = sp.solve(euler, tzz)[0]
    g = q * sp.cos(th)
    h = q * sp.sin(th)
    V = lap(q, v) / (2 * q) - dot(grad(th, v), grad(th, v)) / 2 \
        + d * sp.sin(th) ** 2
    e1 = (lap(g, v) / (2 * g) - V).subs(tzz, sol)
    e2 = (lap(h, v) / (2 * h) - (V - d)).subs(tzz, sol)
    e3 = dot(grad(g, v), grad(g, v)) + dot(grad(h, v), grad(h, v)) \
        - dot(grad(q, v), grad(q, v)) - n * dot(grad(th, v), grad(th, v))
    need(trig_zero(e1, th), "V formula")
    need(trig_zero(e2, th), "h equation energy d")
    need(trig_zero(e3, th), "kinetic identity")


@item("A03")
def a03():
    v = cart()
    g = sp.Function("g")(*v)
    ph = sp.Function("phi")(*v)
    hh = sp.Function("h")(*v)
    d = sp.Symbol("d", positive=True)
    V = lap(g, v) / (2 * g)
    u = g * ph
    e = dot(grad(u, v), grad(u, v)) / 2 + V * u ** 2 \
        - g ** 2 * dot(grad(ph, v), grad(ph, v)) / 2 \
        - div([ph ** 2 * g * gi / 2 for gi in grad(g, v)], v)
    need(zero(e), "positive-orbital identity")
    w = g ** 2
    f = hh / g
    e2 = div([w * gi for gi in grad(f, v)], v) - (g * lap(hh, v)
                                                  - hh * lap(g, v))
    need(zero(e2), "div(g^2 grad(h/g)) = g Lap h - h Lap g")
    # with Lap g = 2Vg, Lap h = 2(V-d)h this is -2dgh
    Vs = sp.Symbol("V")
    need(zero(g * 2 * (Vs - d) * hh - hh * 2 * Vs * g + 2 * d * g * hh),
         "= -2dgh")
    # odd ground-state transform: div(w grad F) = -2 d w F
    Ff = sp.Function("F")(*v)
    xi = sp.Function("xi")(*v)
    W = sp.Function("w")(*v)
    Fzz = sp.Derivative(Ff, v[2], 2)
    rel = div([W * gi for gi in grad(Ff, v)], v) + 2 * d * W * Ff
    sol = sp.solve(rel, Fzz)[0]
    expr = (W * dot(grad(xi, v), grad(xi, v)) / 2 - d * W * xi ** 2
            - W * Ff ** 2 * dot(grad(xi / Ff, v), grad(xi / Ff, v)) / 2
            - div([xi ** 2 / Ff * W * gi / 2 for gi in grad(Ff, v)], v))
    need(zero(sp.expand(expr).subs(Fzz, sol)), "odd ground-state transform")


@item("A04")
def a04():
    v = cart()
    n = sp.Function("n")(*v)
    dl = sp.Function("delta")(*v)
    xi = sp.Function("xi")(*v)
    q = div([n * gi for gi in grad(dl, v)], v) / (n * dl)
    F1 = dl * xi
    Xf = [n * dl * xi ** 2 * gi for gi in grad(dl, v)]
    e = n * dl ** 2 * dot(grad(xi, v), grad(xi, v)) \
        - (n * dot(grad(F1, v), grad(F1, v)) + n * q * F1 ** 2) + div(Xf, v)
    need(zero(e), "delta transform pointwise identity")
    # -int_{Omega+} div X = +int_{z=0} X_z (outward normal -e_z), and
    # X_z = n delta xi^2 delta_z = -n(-delta_z/delta) F1^2
    need(zero(Xf[2] + n * (-sp.diff(dl, v[2]) / dl) * F1 ** 2),
         "boundary term sign")
    # Caccioppoli factor 4 (03:438-446): testing with chi^2 v_- gives
    # a^2 + 2ab + (q term) <= 0 with a = chi|grad v|, b = v|grad chi|; the
    # square a^2/2 + 2ab + 2b^2 = (a/sqrt2 + sqrt2 b)^2 gives
    # a^2 + 2 q-term <= 4 b^2, which implies the printed bound for q >= 0
    aa, bb = sp.symbols("a b", real=True)
    need(zero(aa ** 2 / 2 + 2 * aa * bb + 2 * bb ** 2
              - (aa / sp.sqrt(2) + sp.sqrt(2) * bb) ** 2),
         "Young square behind the factor 4")


@item("A05")
def a05():
    z = sp.Symbol("z", real=True)
    a, Lz = sp.symbols("a L", positive=True)
    m = mu()
    ms = sp.Rational(m.numerator, m.denominator)
    n = sp.Function("n")(z)
    U = sp.Function("U")(z)
    Uzz = sp.Derivative(U, z, 2)
    rel = sp.diff(n * sp.diff(U, z), z) - ms ** 2 * n * U
    sol = sp.solve(rel, Uzz)[0]
    e = (n * (sp.diff(U, z) ** 2 + ms ** 2 * U ** 2)
         - sp.diff(n * sp.diff(U, z) * U, z)).subs(Uzz, sol)
    need(zero(e), "strip energy identity")
    F = sp.Function("F")(z)
    t = (sp.diff(F, z) ** 2 + a ** 2 * F ** 2
         - sp.diff(sp.cos(a * z) * F, z) ** 2
         - (sp.sin(a * z) * sp.diff(F, z) + a * sp.cos(a * z) * F) ** 2)
    need(zero(sp.expand(sp.trigsimp(sp.expand(t)))), "trial identity")
    need(sp.cos(sp.pi / (2 * Lz) * Lz) == 0, "cos(aL) = 0")


@item("A06")
def a06():
    s = sp.Symbol("s", positive=True)
    p = sp.Symbol("p", positive=True)
    zz = s * p
    gradsq = (zz / p ** 2) ** 2 + (1 / p) ** 2
    rsq = p ** 2 + zz ** 2
    need(zero(gradsq * rsq - (1 + s ** 2) ** 2), "r^2|grad(z/p)|^2")
    need((1 + Fr(1, 2) ** 2) ** 2 == Fr(5, 4) ** 2, "<= (5/4)^2 at s = 1/2")
    need(1 + Fr(1, 2) ** 2 == Fr(5, 4), "(r/p)^2 <= 5/4")
    v = cart()
    pp = sp.sqrt(v[0] ** 2 + v[1] ** 2)
    rr = sp.sqrt(v[0] ** 2 + v[1] ** 2 + v[2] ** 2)
    need(zero(div([v[0] / pp, v[1] / pp, 0], v) - 1 / pp), "div e_p = 1/p")
    need(zero(div([c / rr for c in v], v) - 2 / rr), "div e_r = 2/r")
    bound = arb(5).sqrt() / 2 + 2 + 8 * arb(5) / 4 * 2
    need(bound < 100, "|div Y| <= (sqrt5/2 + 2 + 20)/r < 100/r")
    # Cauchy-Schwarz factor 1/4 (03:512-516): div(n Y F^2) =
    # F^2 div(nY) + 2 n F Y.grad F; with n^-1 div(nY) <= -1 this gives
    # int n F^2 <= 2 (int n F^2)^(1/2) (int n |Y.grad F|^2)^(1/2)
    nn = sp.Function("n")(*v)
    Fq = sp.Function("F")(*v)
    Yv = [sp.Function(f"Y{i}")(*v) for i in range(3)]
    need(zero(div([nn * Yi * Fq ** 2 for Yi in Yv], v)
              - Fq ** 2 * div([nn * Yi for Yi in Yv], v)
              - 2 * nn * Fq * dot(Yv, grad(Fq, v))),
         "div(n Y F^2) product rule")
    X_, Y_ = sp.symbols("X Y", positive=True)
    # X <= 2 sqrt(X Y)  <=>  X <= 4 Y  (X, Y > 0)
    need(zero((2 * sp.sqrt(X_ * Y_)) ** 2 - 4 * X_ * Y_), "factor 1/4")


@item("A07")
def a07():
    m, L = mu(), strip_L()
    G = (2 / PI ** 2) * (arb(1) / 4 - A(m) ** 2 - PI ** 2 / (4 * L ** 2))
    VALUES["ext_gap_floor_1e8"] = str(certain_floor(G * arb(10) ** 8))
    need(G > A(Fr(436, 10000)), f"gap {G.str(8)} not > 0.0436")
    need(G > A(Fr(3, 100)), f"gap {G.str(8)} not > 0.03")
    need(m == Fr(1, 10) and L == 10, "printed mu = 1/10, L = 10")


@item("A08")
def a08():
    x, y, z = cart()
    P, Z = sp.symbols("P Z", positive=True)
    U = sp.Function("U")
    n = sp.Function("n")
    pp = sp.sqrt(x ** 2 + y ** 2)
    Uc = U(pp, z)
    nc = n(pp, z)
    lhs = div([nc * gi for gi in grad(Uc, (x, y, z))], (x, y, z)) / nc
    Up = U(P, Z)
    nP = n(P, Z)
    rhs = (sp.diff(nP * sp.diff(Up, Z), Z) / nP + sp.diff(Up, P, 2)
           + (1 / P + sp.diff(nP, P) / nP) * sp.diff(Up, P))
    # evaluate at a point with x = P, y = 0 (axisymmetry)
    lhs0 = lhs.subs(y, 0).doit()
    lhs0 = lhs0.subs(x, P).subs(z, Z)
    lhs0 = sp.simplify(lhs0.doit())
    need(zero(sp.simplify(lhs0 - rhs)), "cylindrical operator")


def series_terms(C, L, lmax):
    m2 = mu() ** 2
    return [20 * (1 + l) ** 2 * (m2 * C) ** l * Fr(L) ** (2 * l)
            / math.factorial(2 * l) for l in range(lmax + 1)]


def series_bracket(C, L):
    """Exact bracket [lo, hi] for sum_l 20(1+l)^2 (mu^2 C)^l L^2l/(2l)!."""
    lmax = 200
    t = series_terms(C, L, lmax + 1)
    lo = sum(t[:lmax + 1])
    q = Fr((lmax + 3) ** 2, (lmax + 2) ** 2) * mu() ** 2 * C * L ** 2 \
        / ((2 * lmax + 3) * (2 * lmax + 4))
    # term ratio t_{l+1}/t_l is decreasing in l, so the tail from lmax+1 is
    # <= t_{lmax+1}/(1 - q) when q < 1
    need(q < 1, "tail ratio")
    return lo, lo + t[lmax + 1] / (1 - q)


@item("A09")
def a09():
    C, L = vertical_C(), strip_L()
    m2 = mu() ** 2
    lo, hi = series_bracket(C, L)
    fl = math.floor(lo)
    VALUES["strip_series_floor"] = str(fl) if math.floor(hi) == fl \
        else "ambiguous"
    need(math.floor(hi) == fl, "series floor ambiguous")
    need(m2 * C <= 1, f"mu^2 C = {fmt(m2 * C)} > 1: term bound "
                      "(mu^2 C)^l (L-z)^2l/(2l)! <= 10^2l/(2l)! fails")
    need(Fr(L) <= 10, "L - z <= 10")
    need(hi < 10 ** 8, f"series sum {float(lo):.4e} >= 10^8")


@item("A10")
def a10():
    p = sp.Symbol("p", real=True)
    mt = sp.Function("mt")(p)
    ms = sp.Function("ms")(p)
    K = mt / ms
    xt, yt = sp.diff(mt, p) / mt, sp.diff(mt, p, 2) / mt
    xs, ys = sp.diff(ms, p) / ms, sp.diff(ms, p, 2) / ms
    need(zero(sp.diff(K, p) / K - (xt - xs)), "K_p/K")
    need(zero(sp.diff(K, p, 2) / K
              - ((yt - xt ** 2) - (ys - xs ** 2) + (xt - xs) ** 2)), "K_pp/K")
    need(zero(sp.diff(1 / mt, p) * mt + xt), "(1/m)_p m = -x")
    need(zero(sp.diff(1 / mt, p, 2) * mt - (2 * xt ** 2 - yt)),
         "(1/m)_pp m = 2x^2 - y")
    # bounds under |x| + |y| <= eta <= 1, with u = |x| in [0, eta]:
    # max |y - x^2| = eta - u + u^2 <= eta  <=>  u(u - 1) <= 0
    # max |2x^2 - y| = eta - u + 2u^2 <= eta + u^2 <= 2 eta <= 3 eta
    u, eta = sp.symbols("u eta", nonnegative=True)
    need(zero((eta - u + u ** 2) - eta - u * (u - 1)), "|y-x^2| certificate")
    need(zero((eta - u + 2 * u ** 2) - (eta + u ** 2) - u * (u - 1)),
         "|2x^2-y| certificate")
    # kernel: |K_p/K| <= 2 eta; |K_pp/K| <= 2 eta + (2 eta)^2 <= 6 eta
    # product of l kernels: first <= 2 l eta, second <= 2l eta + 4 l^2 eta^2
    l = sp.Symbol("l", nonnegative=True)
    need(sp.Poly(sp.expand(20 * (1 + l) ** 2 - (4 * l ** 2 + 2 * l)), l)
         .all_coeffs() == [16, 38, 20], "20(1+l)^2 - (4l^2+2l) coefficients")
    need(all(cf >= 0 for cf in sp.Poly(20 * (1 + l) ** 2 - 2 * l, l)
             .all_coeffs()), "first-derivative product bound")
    need(Fr(2) + Fr(2) ** 2 == 6, "6 eta")


@item("A11")
def a11():
    C, L = vertical_C(), strip_L()
    lo, sigma = series_bracket(C, L)
    # |J_p|,|J_pp| <= Sigma eta J; g = J/m: |g_p| <= (Sigma+1) eta g,
    # |g_pp| <= (Sigma + 2 Sigma + 3) eta g (eta <= 1); U~ inherits these;
    # U = U~(z)/U~(0): |U_p| <= 2(Sigma+1) eta U,
    # |U_pp| <= [2(3Sigma+3) + 2(Sigma+1)^2 + 4(Sigma+1)^2] eta U.
    s1 = sigma + 1
    c_p = 2 * s1
    c_pp = 2 * (3 * sigma + 3) + 6 * s1 ** 2
    C2 = c_p + c_pp
    need(C2 < Fr(10) ** 30, f"C2 bound {float(C2):.3e} >= 10^30")
    if CONTROL is None:
        need(C2 < Fr(432) * Fr(10) ** 12, "explicit C2 < 4.32 * 10^14 (slack)")


@item("A12")
def a12():
    k = Fr(99, 100)
    val = -2 * A(k) * 2 / arb(5).sqrt()
    VALUES["weighted_div_floor_1e6"] = str(certain_floor(val * arb(10) ** 6))
    S = Fr(10) ** 6
    need(val + A(eta0()) + A(Fr(100) / S) < -1, "weighted divergence")
    # monotone in k: the bound at k = 0.99 covers all k > 0.99
    # Y horizontal in the whole strip for r >= S (03:490-494, 711-712):
    # p^2 = r^2 - z^2 >= S^2 - L^2 >= 16 L^2 >= 16 z^2 when S^2 >= 17 L^2,
    # so z <= p/4 (the horizontal regime of zeta)
    L = strip_L()
    need(S ** 2 >= 17 * L ** 2, "S^2 >= 17 L^2")


@item("A13")
def a13():
    e0 = eta0()
    drift = Fr(1, 10 ** 4) + 2 * Fr(101, 100) + e0
    need(drift < 3, "drift coefficient < 3")
    C2max = Fr(10) ** 30
    herr = 3 * C2max * e0          # |U_pp| + 3|U_p| <= 3 C_2 eta0 U
    need(herr <= 4 * C2max * e0, "3 C2 eta0 <= 4 10^30 eta0")
    need(4 * C2max * e0 <= Fr(4, 10 ** 30), "4 * 10^30 eta0 <= 4 * 10^-30")
    m = mu()
    need(m ** 2 - 2 * Fr(1, 1000) >= Fr(8, 1000), "mu^2 - 2d > 0.008")
    need(Fr(8, 1000) > 4 * C2max * e0, "0.008 > horizontal error")
    need(2 / PI < 1, "2/pi < 1")
    # inner ordering: difference has z-derivative < alpha/2, reference
    # >= alpha z, so alpha z - alpha z/2 > 0 for 0 < z <= L (= 0 at z = 0)
    need(Fr(1) - Fr(1, 2) > 0, "alpha z - alpha z/2 > 0")


@item("A14")
def a14():
    need(PI ** 2 / 8 < 10, "pi^2/8 < 10")
    need(Fr(2, 10) / 4 == Fr(5, 100), "Delta_ev/4 > 0.05 when Delta_ev > 0.2")
    S = Fr(10) ** 6
    need(Fr(3, 100) - 10 / S ** 2 > Fr(1, 1000), "0.03 - 10/S^2 > 0.001")
    w = sp.symbols("w1:5", positive=True)
    xi = sp.symbols("xi1:5", real=True)
    c = sp.Symbol("c", real=True)
    W = sum(w)
    mean = sum(a * b for a, b in zip(w, xi)) / W
    var = sum(a * b ** 2 for a, b in zip(w, xi)) - W * mean ** 2
    lhs = sum(a * (b - c) ** 2 for a, b in zip(w, xi))
    need(zero(lhs - var - W * (c - mean) ** 2), "variance identity")
    dstar = 100 / D_FIXED
    for s in (Fr(0), Fr(1)):
        need(Fr(2, 10) * s + Fr(3, 100) * (1 - s) > dstar, "even contradiction")
    need(dstar < Fr(3, 100), "d* < 0.03")


# ---------------------------------------------------------------- section 4

def rational_orthogonal(n, seed):
    """Cayley transform of a rational skew matrix: exact orthogonal."""
    import random
    rnd = random.Random(seed)
    Aq = sp.zeros(n, n)
    for i in range(n):
        for j in range(i + 1, n):
            v = sp.Rational(rnd.randint(-3, 3), rnd.randint(1, 3))
            Aq[i, j], Aq[j, i] = v, -v
    I = sp.eye(n)
    Q = (I - Aq) * (I + Aq).inv()
    return Q


def wedge_basis(nso):
    return list(itertools.combinations(range(nso), 3))


def wedge_vector(orbs, basis):
    """Coefficients of o1 ^ o2 ^ o3 in the basis e_i ^ e_j ^ e_k (i<j<k)."""
    M = sp.Matrix.hstack(*orbs)
    return sp.Matrix([M.extract(list(b), [0, 1, 2]).det() for b in basis])


def one_body(op, basis):
    """Matrix of sum_i op_i on wedge^3, op an nso x nso matrix."""
    idx = {b: i for i, b in enumerate(basis)}
    nso = op.shape[0]
    Mx = sp.zeros(len(basis), len(basis))
    for col, b in enumerate(basis):
        for pos in range(3):
            for a in range(nso):
                cf = op[a, b[pos]]
                if cf == 0:
                    continue
                new = list(b)
                new[pos] = a
                if len(set(new)) < 3:
                    continue
                perm = sorted(range(3), key=lambda t: new[t])
                sign = sp.Matrix(3, 3, lambda i, j: 1 if perm[i] == j else 0)\
                    .det()
                Mx[idx[tuple(sorted(new))], col] += sign * cf
    return Mx


def spin_orbital(spatial, spin):
    """Spatial vector in R^3 tensored with up (0) or down (1): index 2i+s."""
    v = sp.zeros(6, 1)
    for i in range(3):
        v[2 * i + spin] = spatial[i]
    return v


def is_psd(M):
    M = sp.Matrix(M)
    n = M.shape[0]
    # exact: all principal minors >= 0
    for size in range(1, n + 1):
        for rows in itertools.combinations(range(n), size):
            if M.extract(list(rows), list(rows)).det() < 0:
                return False
    return True


@item("E01")
def e01():
    basis = wedge_basis(6)
    Q6 = rational_orthogonal(6, 278)
    f = Q6[:, 0]
    need(zero((f.T * f)[0] - 1), "unit spin orbital")
    N = one_body(f * f.T, basis)
    need(N * N == N and N.T == N, "number operator is a projection")
    need(N.trace() == 10, f"trace {N.trace()}")
    # an ensemble: rational mixture of normalized rank-one projectors
    import random
    rnd = random.Random(7)
    Gam = sp.zeros(20, 20)
    weights = [sp.Rational(1, 2), sp.Rational(1, 3), sp.Rational(1, 6)]
    for wgt in weights:
        vec = sp.Matrix([rnd.randint(-2, 2) for _ in range(20)])
        Gam += wgt * vec * vec.T / (vec.T * vec)[0]
    need(Gam.trace() == 1, "trace one")
    gam = sp.zeros(6, 6)
    for a in range(6):
        for b in range(6):
            E = sp.zeros(6, 6)
            E[a, b] = 1
            gam[b, a] = (Gam * one_body(E, basis)).trace()
    need(gam.trace() == 3, "Tr gamma = 3")
    need(is_psd(gam) and is_psd(sp.eye(6) - gam), "0 <= gamma <= 1")
    Q3 = rational_orthogonal(3, 11)
    gh, hh = Q3[:, 0], Q3[:, 1]
    Pg = spin_orbital(gh, 0) * spin_orbital(gh, 0).T \
        + spin_orbital(gh, 1) * spin_orbital(gh, 1).T
    need((gam * Pg).trace() <= 2, "Tr(gamma P~) <= 2")
    phi = wedge_vector([spin_orbital(gh, 0), spin_orbital(gh, 1),
                        spin_orbital(hh, 0)], basis)
    need((phi.T * phi)[0] == 1, "determinant normalized")
    GamP = phi * phi.T
    gamP = sp.zeros(6, 6)
    for a in range(6):
        for b in range(6):
            E = sp.zeros(6, 6)
            E[a, b] = 1
            gamP[b, a] = (GamP * one_body(E, basis)).trace()
    need((gamP * Pg).trace() == 2 and gamP.trace() == 3, "equality case")


@item("E02")
def e02():
    basis = wedge_basis(6)
    Q3 = rational_orthogonal(3, 11)
    gh, hh = Q3[:, 0], Q3[:, 1]
    qs = sp.Matrix([[2, sp.Rational(1, 3), -1], [sp.Rational(1, 3), -5, 4],
                    [-1, 4, sp.Rational(7, 2)]])
    q6 = sp.zeros(6, 6)
    for i in range(3):
        for j in range(3):
            for s in range(2):
                q6[2 * i + s, 2 * j + s] = qs[i, j]
    H = one_body(q6, basis)
    phi = wedge_vector([spin_orbital(gh, 0), spin_orbital(gh, 1),
                        spin_orbital(hh, 0)], basis)
    qf = lambda a, b: (a.T * qs * b)[0]
    for f in (sp.Matrix([1, -2, 3]), sp.Matrix([sp.Rational(1, 2), 0, 5]),
              Q3[:, 2], gh):
        xi = wedge_vector([spin_orbital(gh, 0), spin_orbital(f, 1),
                           spin_orbital(hh, 0)], basis)
        lhs = (phi.T * H * xi)[0]
        ip = (gh.T * f)[0]
        rhs = qf(gh, f) + ip * (qf(gh, gh) + qf(hh, hh))
        need(zero(lhs - rhs), "Slater-Condon expansion")
        if ip == 0:
            need((phi.T * xi)[0] == 0, "orthogonal when <g,f> = 0")


@item("E03")
def e03():
    v = cart()
    q = sp.Function("q")(*v)     # sqrt(n)
    n = q ** 2
    need(zero(q * lap(q, v) - (lap(n, v) / 2 - dot(grad(q, v), grad(q, v)))),
         "sqrt n Lap sqrt n")
    # n * Lap(sqrt n)/(2 sqrt n) = (1/2)(Lap n/2 - |grad sqrt n|^2):
    need(Fr(1, 2) * Fr(1, 2) == Fr(1, 4), "coefficient 1/4")
    t = sp.Symbol("t", real=True)
    nu = sp.symbols("nu1:4", positive=True)
    ps = [sp.Function(f"psi{i}")(t) for i in range(3)]
    A1 = sum(a * b ** 2 for a, b in zip(nu, ps))
    B1 = sum(a * sp.diff(b, t) ** 2 for a, b in zip(nu, ps))
    C1 = sum(a * b * sp.diff(b, t) for a, b in zip(nu, ps))
    lag = sum(nu[i] * nu[j] * (ps[i] * sp.diff(ps[j], t)
                               - ps[j] * sp.diff(ps[i], t)) ** 2
              for i in range(3) for j in range(i + 1, 3))
    need(zero(A1 * B1 - C1 ** 2 - lag), "Lagrange identity")
    # |grad sqrt(n)|^2 = C1^2/A1 <= B1 = 2 * (kinetic density)
    need(zero(sp.diff(sp.sqrt(A1), t) ** 2 - C1 ** 2 / A1), "|d sqrt n|^2")


# ---------------------------------------------------------------- section 5

@item("O01")
def o01():
    v = cart()
    k, d = sp.symbols("k d", positive=True)
    al = sp.Symbol("alpha", real=True)
    w1, w2 = sp.cos(al), sp.sin(al)
    h = v[2] * sp.exp(-k * (w1 * v[0] + w2 * v[1]))
    need(zero(sp.trigsimp(lap(h, v) - k ** 2 * h)), "Lap h = k^2 h")
    W = sp.Symbol("W")
    need(sp.solve(-k ** 2 / 2 + W - d, W) == [d + k ** 2 / 2], "W = d+k^2/2")
    # bulk drift identity for a general direction omega (three components;
    # |omega| = 1 is not needed for this identity)
    wf = sp.Function("w")(*v)
    om = sp.symbols("o1:4", real=True)
    N = sp.exp(-2 * k * sum(o * c for o, c in zip(om, v)))
    e = div([N * gi for gi in grad(wf, v)], v) / N \
        - (lap(wf, v) - 2 * k * sum(o * sp.diff(wf, c)
                                    for o, c in zip(om, v)))
    need(zero(e), "N^-1 div(N grad w)")


@item("O02")
def o02():
    v = cart()
    rho = sp.sqrt(1 + sum(c ** 2 for c in v))
    s2 = sum(c ** 2 for c in v)
    need(zero(dot(grad(rho, v), grad(rho, v)) - s2 / (1 + s2)), "|grad rho|^2")
    need(zero(lap(rho, v) - (3 + 2 * s2) / rho ** 3), "Lap rho")
    s = sp.Symbol("s", nonnegative=True)
    cert = sp.expand(9 * (1 + s) ** 3 - (3 + 2 * s) ** 2)
    need(all(cf >= 0 for cf in sp.Poly(cert, s).all_coeffs()),
         "9 rho^6 - (3+2s)^2 >= 0")
    need(sp.Poly(cert, s).all_coeffs() == [9, 23, 15, 0], "certificate")


@item("O03")
def o03():
    v = cart()
    tau = sp.Function("tau")(*v)
    u = sp.Function("u")(*v)
    ch = [sp.cos(tau), sp.sin(tau)]
    need(zero(sp.trigsimp(sum(c ** 2 for c in ch)) - 1), "partition")
    cross = [sp.trigsimp(sum(c * sp.diff(c, x) for c in ch)) for x in v]
    need(all(zero(cc) for cc in cross), "sum chi grad chi = 0")
    lhs = sum(dot(grad(c * u, v), grad(c * u, v)) for c in ch)
    rhs = dot(grad(u, v), grad(u, v)) \
        + sum(dot(grad(c, v), grad(c, v)) for c in ch) * u ** 2
    need(zero(sp.trigsimp(sp.expand(lhs - rhs))), "no cross term")
    eps, K = sp.symbols("epsilon K", positive=True)
    eta = eps / (1 + K)
    need(zero(eta * (1 + K) - eps), "eta (1 + K) = eps")
    need(zero(eps - eta - eps * K / (1 + K)), "eps - eta = eps K/(1+K) >= 0")


@item("O04")
def o04():
    a, k, d, c, p = sp.symbols("a k d c p", positive=True)
    beta = sp.Symbol("beta", real=True)
    cinf = d + k ** 2 / 2
    need(zero((cinf - a ** 2 / 2) * 2 - (k ** 2 + 2 * d - a ** 2)),
         "a^2/2 < c_inf iff a^2 < k^2 + 2d")
    # nonempty interval: k^2 < k^2 + 2d for d > 0
    need(sp.simplify(k ** 2 + 2 * d - k ** 2) == 2 * d, "interval")
    Ap = sp.exp(-k * p) * p ** beta
    integrand = sp.exp(2 * a * p) * c ** 2 * Ap ** 2 * p ** -8 * 2 * sp.pi * p
    target = 2 * sp.pi * c ** 2 * sp.exp(2 * (a - k) * p) * p ** (2 * beta - 7)
    need(zero(sp.powsimp(sp.expand(integrand / target), force=True) - 1),
         "plane integrand exponent 2 beta - 7")
    e = sp.Symbol("e", positive=True)   # e = a - k > 0
    # for every real beta: log(integrand)/p -> 2(a - k) > 0
    logq = (2 * e * p + (2 * beta - 7) * sp.log(p)) / p
    need(sp.limit(logq, p, sp.oo) == 2 * e, "log integrand / p -> 2(a-k)")


# ---------------------------------------------------------------- section 6

@item("P01")
def p01():
    x = 1 / D_FIXED
    k0_lo, g_hi = 1 - 200 * x, 1 + 200 * x
    need(k0_lo > Fr(99, 100), "k0 > 0.99")
    need(k0_lo ** 2 / 2 > Fr(49, 100), "k0^2/2 > 0.49")
    need(g_hi < Fr(101, 100), "gamma < 1.01")
    need(100 * x < Fr(1, 1000) and 100 * x < Fr(3, 100), "d* < 0.001, 0.03")
    need(mu() == Fr(1, 10) or CONTROL == "mu-fifth", "mu")
    need(eta0() <= 1, "eta0 <= 1")
    need(10 * D_FIXED >= 10 ** 4, "M > 10D >= 10^4")
    # fourth term of H_t (06:93-96) is (1/100) sup n(z1)/n(z2); H < 1 gives
    # a ratio below 1/(1/100), which must not exceed the strip lemma's C
    h_weight = Fr(1, 100)
    need(1 / h_weight <= vertical_C(),
         "H < 1 gives vertical ratio < 100 <= C of lem:strip-solution")


@item("P02")
def p02():
    x = 1 / D_FIXED
    d0 = 200 * x
    slack = 100 * (d0 + d0 ** 2)
    need(slack < Fr(1, 10 ** 195), "100(delta0 + delta0^2) < 10^-195")
    e0 = eta0()
    need(Fr(1, 10 ** 195) < e0, "10^-195 not < eta0")
    # vertical term: eventual ratio 20 (C10) times the weight 1/100
    need(Fr(20) * Fr(1, 100) == Fr(1, 5), "vertical term 1/5")
    # for every rho_D < eta0 - 10^-195: slack + rho_D < 10^-195 + rho_D
    # < eta0, so the max is < 1; the admissible range of rho_D is nonempty
    need(e0 - Fr(1, 10 ** 195) > 0 and Fr(1, 5) < 1, "H bound < 1")


@item("P03")
def p03():
    q = sp.Symbol("q", positive=True)
    dd = sp.diff(sp.atan(q) - q / (1 + q ** 2), q)
    need(zero(dd - 2 * q ** 2 / (1 + q ** 2) ** 2), "derivative")
    need((sp.atan(q) - q / (1 + q ** 2)).subs(q, 0) == 0, "value at 0")
    need(zero((1 + q ** 2) - (1 - q ** 2) - 2 * q ** 2)
         and zero((1 + q ** 2) + (1 - q ** 2) - 2), "|1-q^2| <= 1+q^2")
    p = sp.Symbol("p", real=True)
    l = sp.Function("l")(p)
    Q = sp.exp(l)
    dlt = sp.atan(Q)
    need(zero(sp.diff(dlt, p) - Q * sp.diff(l, p) / (1 + Q ** 2)), "first")
    need(zero(sp.diff(dlt, p, 2) - (Q * sp.diff(l, p, 2) / (1 + Q ** 2)
                                    + Q * (1 - Q ** 2) * sp.diff(l, p) ** 2
                                    / (1 + Q ** 2) ** 2)), "second")


@item("P04")
def p04():
    x = 1 / D_FIXED
    dstar, d0 = 100 * x, 200 * x
    need(2 * dstar + 3 * d0 + d0 ** 2 < mu() ** 2, "2d*+3delta0+delta0^2 < mu^2")


@item("P05")
def p05():
    a = a_weight()
    VALUES["a_sq_half"] = fmt(a ** 2 / 2)
    need(a ** 2 / 2 < Fr(49, 100), f"a^2/2 = {fmt(a ** 2 / 2)} not < 0.49")
    need(a ** 2 / 2 == Fr(4802, 10000) or CONTROL == "a-099", "0.4802")
    fac = 1 + cutoff() ** 2
    sigma = Fr(102, 100)
    need(a ** 2 * fac > sigma ** 2, "a sqrt(10/9) > 1.02")
    need(fac == Fr(10, 9), "printed sqrt(10/9)")
    need(sigma > Fr(101, 100), "sigma > 1.01 > gamma")


@item("P06")
def p06():
    pool = [Fr(1, q) for q in range(1, 9)] + [Fr(2, 3), Fr(3, 7), Fr(5, 9)]
    count = 0
    for size in range(len(pool) + 1):
        for B in itertools.combinations(pool, size):
            CB = max((1 / t for t in B), default=Fr(0))
            Z = 2 + math.ceil(CB)
            need(Z >= 2 and Z > CB, "Z > C_B")
            need(Fr(1, Z) not in B, f"1/Z in B for B = {B}")
            count += 1
    need(count == 2 ** len(pool), "exhaustive")


# ------------------------------------------------------------------ driver

def canonical_lines():
    lines = ["family278 canonical summary v1", f"source_commit {SOURCE_COMMIT}"]
    for ident in ORDER:
        lines.append(f"{ident} {VERDICT.get(ident, 'unchecked')}")
    for name in VALUE_ORDER:
        lines.append(f"value {name} {VALUES.get(name, 'missing')}")
    lines.append("end")
    return lines


def main(argv=None):
    global CONTROL
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--negative-control", choices=CONTROLS)
    ap.add_argument("--only", help="run only these comma-separated items")
    args = ap.parse_args(argv)
    CONTROL = args.negative_control
    VERDICT.clear()
    VALUES.clear()
    NOTES.clear()
    if [f.ident for f in ITEMS] != list(ORDER):
        print("RESULT: fails (item order)")
        return 1
    only = set(args.only.split(",")) if args.only else None
    for fn in ITEMS:
        if only is None or fn.ident in only:
            fn()
    lines = canonical_lines()
    text = "".join(line + "\n" for line in lines)
    digest = hashlib.sha256(text.encode()).hexdigest()
    sys.stdout.write(text)
    print(f"summary_sha256 = {digest}")
    print(f"# negative control: {CONTROL}")
    for note in NOTES:
        print(f"# {note}")
    bad = [i for i in ORDER if VERDICT.get(i) != "holds"]
    missing = [n for n in VALUE_ORDER if n not in VALUES]
    pinned_ok = PINNED_SUMMARY_SHA256 == digest
    if bad or missing or not pinned_ok:
        if bad:
            print(f"# not holding: {' '.join(bad)}")
        if missing:
            print(f"# missing values: {' '.join(missing)}")
        if not pinned_ok:
            print("# summary hash differs from the pinned hash")
        print("RESULT: fails")
        return 1
    print("RESULT: holds")
    return 0


if __name__ == "__main__":
    sys.exit(main())

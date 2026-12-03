#!/usr/bin/env python3
"""Exact ledger of the explicit constants and closed forms in "Sharp One-Third
Stability of Brenier Maps" (openai/math fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb,
preprints/Sharp-One-Third-Stability-of-Brenier-Maps-September-25-2026/
build/source/sections/*.tex), destination row 374.

Implementation 1 (sympy).  The cube family of sharpness.tex is computed by
exact piecewise integration on the (x1, x2) square, with the pieces of each
maximum of affine functions read off from the proven order of the
breakpoints.  Algebraic steps of moments.tex, finite_stability.tex,
cells.tex and gradient.tex are checked as exact identities (expand to 0) or
as sum-of-squares certificates; constants are exact rationals or elements of
Q(sqrt 2), Q(sqrt 6).  identities.json is the ledger; its "not_checked" list
names the analytic steps this script does not compute.

Run:  uv run --no-project --python 3.13 --with sympy==1.14.0 python check.py
No floating point is used for any verdict and no assert is used, so
python -O behaves the same.  --negative-control NAME mutates one hypothesis
or printed value; the affected item must then fail and the program exits 1.
"""

import argparse
import hashlib
import json
import pathlib
import sys

import sympy as sp

SOURCE_COMMIT = "fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb"
HERE = pathlib.Path(__file__).resolve().parent
# Each control mutates one hypothesis or one printed comparison value; the
# named item is the intended mathematical rejection and must fail.
CONTROL_TARGETS = {
    "b-equals-a": "S01",       # tilt b = a: a + b x2 reaches 0 at x2 = -1
    "lebesgue-slice": "S02",   # density 1, not 1/2: rho is not normalized
    "C0-160": "M10",           # printed comparison value 160 vs the chain
    "slice-24": "G05",         # printed comparison value 24: no strip term
    "h-exponent-half": "C01",  # h = w^(1/2): the bound is not C_*^2 w^(2/3)
}
CONTROLS = tuple(CONTROL_TARGETS)
ORDER = ("S01 S02 S03 S04 S05 S06 S07 S08 S09 S10 S11 S12 "
         "P01 P02 P03 P04 P05 P06 P07 P08 P09 P10 "
         "M01 M02 M03 M04 M05 M06 M07 M08 M09 M10 "
         "E01 E02 G01 G02 G03 G04 G05 G06 G07 C01 C02").split()
VALUE_ORDER = ("map_sq", "w2_sq", "w1", "symdiff_over_b", "pot_sq",
               "pot_over_w2sq", "ratio6_at_third", "moment_A_const",
               "moment_sharp_const", "C0", "cube_moment_eigs",
               "slice_consts", "slice_saturation_cubed", "cstar_sq_cube",
               "h_exponent")
# Hash of the canonical summary, agreed with independent/independent_check.py.
PINNED_SUMMARY_SHA256 = (
    "40ae32877c663c494fd9e18b7393ca881358648fe4f32e269f202523b0658090")

Q = sp.Rational
CONTROL = None
VERDICT = {}
VALUES = {}
NOTES = []

a, x, s, h, w, R, L, d = sp.symbols("a x s h w R L d", positive=True)
t = sp.Symbol("t", real=True)   # the slice coordinate x2, in [-1, 1]
al = sp.Symbol("alpha", positive=True)


class CheckFailure(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise CheckFailure(msg)


def zero(expr):
    return sp.simplify(sp.expand(expr)) == 0


def fmt(v):
    v = sp.Rational(v)
    return str(v.p) if v.q == 1 else f"{v.p}/{v.q}"


def coeffs(expr, var=a):
    """Ascending exact coefficients of a polynomial in var."""
    poly = sp.Poly(sp.expand(expr), var)
    cs = poly.all_coeffs()[::-1]
    return " ".join(fmt(c) for c in cs)


def surd(expr, root):
    """Write expr = p + q*sqrt(root) with p, q rational; return 'p q'."""
    e = sp.expand(expr)
    q_ = e.coeff(sp.sqrt(root))
    p_ = sp.expand(e - q_ * sp.sqrt(root))
    need(p_.is_Rational and sp.sympify(q_).is_Rational,
         f"{expr} is not in Q(sqrt {root})")
    return f"{fmt(p_)} {fmt(q_)}"


# ------------------------------------------------------------ parameters

def b_of(av):
    """sharpness.tex:64, b = a/2."""
    return av if CONTROL == "b-equals-a" else av / 2


def slice_density():
    """Density of x1 (and of x2) under rho: uniform on [-1, 1]."""
    return Q(1) if CONTROL == "lebesgue-slice" else Q(1, 2)


def printed_C0():
    return 160 if CONTROL == "C0-160" else 162


def printed_slice_constant():
    return 24 if CONTROL == "slice-24" else 28


def h_exponent():
    return Q(1, 2) if CONTROL == "h-exponent-half" else Q(2, 3)


B_ = b_of(a)           # b as a function of a
DOMAIN = (0, Q(1, 2))  # 0 < a < 1/2


def sample_a():
    """Exact rational sample points of the open interval (0, 1/2)."""
    return [Q(k, 64) for k in range(1, 32)]


def on_domain_nonneg_linear(expr):
    """expr is affine in a: nonnegative on [0, 1/2] iff at both ends."""
    e = sp.expand(expr)
    need(sp.degree(e, a) <= 1, f"{expr} is not affine in a")
    return all(e.subs(a, v) >= 0 for v in (DOMAIN[0], DOMAIN[1]))


# --------------------------------------------------- piecewise integration

def max_of_affine(pieces, xv):
    """Index of the maximal (slope, intercept) piece at an exact rational
    point; used only to read off the active piece on an interval whose
    endpoints are the proven-ordered breakpoints."""
    vals = [p[0] * xv + p[1] for p in pieces]
    best = max(vals)
    return vals.index(best)


def piecewise_integral(pieces_by_fn, integrand, lo, hi, breaks, sample_subs):
    """Integrate integrand(active pieces) dx over [lo, hi].

    breaks: symbolic breakpoints sorted in increasing order on the domain
    (their order is verified at every rational sample in sample_subs and
    follows from S01).  On each subinterval the active piece of every max is
    constant; it is identified at the midpoint, at every sample, and must
    agree across samples."""
    pts = [lo] + list(breaks) + [hi]
    for sub in sample_subs:
        vals = [sp.sympify(p).subs(sub) for p in pts]
        need(all(vals[i] < vals[i + 1] for i in range(len(vals) - 1)),
             f"breakpoints not ordered at {sub}: {vals}")
    total = 0
    for i in range(len(pts) - 1):
        p, q = pts[i], pts[i + 1]
        active = None
        for sub in sample_subs:
            mid = (sp.sympify(p).subs(sub) + sp.sympify(q).subs(sub)) / 2
            idx = tuple(max_of_affine([(sl, ic.subs(sub)) for sl, ic in pcs],
                                      mid) for pcs in pieces_by_fn)
            if active is None:
                active = idx
            need(active == idx, "active piece changes across samples")
        exprs = [pcs[k][0] * x + pcs[k][1]
                 for pcs, k in zip(pieces_by_fn, active)]
        total += sp.integrate(integrand(exprs), (x, p, q))
    return sp.expand(total)


def slice_samples(sign):
    """Rational (a, t) samples with 0 < a < 1/2 and t of the given sign."""
    out = []
    for av in (Q(1, 7), Q(1, 4), Q(2, 5), Q(49, 100)):
        for tv in (Q(1, 9), Q(1, 2), Q(9, 10), Q(1)):
            out.append({a: av, t: sign * tv})
    return out


# On x1 >= 0 the potentials are max{x1, c}: piece (1, 0) or (0, c).
def pieces_u():
    return [(1, sp.Integer(0)), (0, a)]


def pieces_ut():
    return [(1, sp.Integer(0)), (0, a + B_ * t)]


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


# ======================================================= sharpness.tex

@item("S01")
def s01():
    # sharpness.tex:76  a/2 <= a + b x2 <= 3a/2 < 1 for |x2| <= 1, 0<a<1/2
    low = a + B_ * (-1)
    high = a + B_ * 1
    need(zero(low - a / 2), f"a + b(-1) = {low}, printed a/2")
    need(zero(high - 3 * a / 2), f"a + b(+1) = {high}, printed 3a/2")
    need(on_domain_nonneg_linear(1 - high), "3a/2 < 1 fails on (0,1/2)")
    need((1 - high).subs(a, DOMAIN[1]) > 0, "3a/2 = 1 at a = 1/2")
    need(on_domain_nonneg_linear(low) and all(low.subs(a, v) > 0
                                              for v in sample_a()),
         "a + b x2 is not positive")


def central_prob(c):
    """Probability under the x1-law that |x1| < c, for 0 < c < 1."""
    return 2 * c * slice_density()


@item("S02")
def s02():
    # sharpness.tex:124-131 slice probabilities and the target masses
    dens = slice_density()
    cen = central_prob(a + B_ * t)
    need(zero(cen - (a + B_ * t)), f"central slice probability {cen}")
    outer = (1 - cen) / 2
    need(zero(outer - (1 - a - B_ * t) / 2), "outer slice probability")
    mc = sp.integrate(cen * dens, (t, -1, 1))
    mo = sp.integrate(outer * dens, (t, -1, 1))
    mc0 = sp.integrate(central_prob(a) * dens, (t, -1, 1))
    need(zero(mc - a) and zero(mc0 - a), f"central masses {mc}, {mc0}")
    need(zero(mo - (1 - a) / 2), f"outer mass {mo}")
    need(zero(2 * mo + mc - 1), "masses do not sum to one")
    need(all(mo.subs(a, v) > 0 and mc.subs(a, v) > 0 for v in sample_a()),
         "a mass is not positive")
    atoms = [sp.Matrix([-1, 0]), sp.Matrix([1, 0]), sp.Matrix([0, B_])]
    need(all(atoms[i] != atoms[j] for i in range(3) for j in range(i)),
         "atoms not distinct")


def target_laws():
    """mu_a and nu_a (sharpness.tex:127-131) as (mass, atom) lists in the
    (x1, x2) plane, with masses integrated from the cells as in S02."""
    dens = slice_density()
    cen = sp.integrate(central_prob(a + B_ * t) * dens, (t, -1, 1))
    cen0 = sp.integrate(central_prob(a) * dens, (t, -1, 1))
    out = sp.integrate((1 - central_prob(a + B_ * t)) / 2 * dens, (t, -1, 1))
    out0 = sp.integrate((1 - central_prob(a)) / 2 * dens, (t, -1, 1))
    e1, e2 = sp.Matrix([1, 0]), sp.Matrix([0, 1])
    mu = [(out0, -e1), (out0, e1), (cen0, sp.zeros(2, 1))]
    nu = [(out, -e1), (out, e1), (cen, B_ * e2)]
    need(all(zero(m - n) for (m, _), (n, _) in zip(mu, nu)),
         "matched atoms have different masses")
    return mu, nu


@item("S03")
def s03():
    # sharpness.tex:134-145 W2^2 = a b^2
    mu, nu = target_laws()
    # upper bound: the coupling matching the atoms index by index
    matching = sum(m * (y - z).dot(y - z) for (m, y), (_, z) in zip(mu, nu))
    # lower bound: every point of supp mu has second coordinate 0, so every
    # coupling has int |y - z|^2 >= int |y2 - z2|^2 = int z2^2 d nu
    need(all(y[1] == 0 for _, y in mu), "mu has an atom off x2 = 0")
    projected = sum(m * z[1] ** 2 for m, z in nu)
    need(zero(matching - projected), "upper and lower bounds differ")
    need(zero(matching - a * B_ ** 2), "W2^2 != a b^2")
    VALUES["w2_sq"] = coeffs(matching)


@item("S04")
def s04():
    # sharpness.tex:146-150 W1 = ab = a^2/2
    mu, nu = target_laws()
    # upper bound: the index matching; lower bound: every coupling has
    # int |y - z| >= int |y2 - z2| = int |z2| d nu since y2 = 0 on supp mu
    matching = sum(m * sp.sqrt((y - z).dot(y - z))
                   for (m, y), (_, z) in zip(mu, nu))
    projected = sum(m * sp.Abs(z[1]) for m, z in nu)
    need(zero(matching - projected), "W1 upper and lower bounds differ")
    need(zero(matching - a * B_), f"W1 = {matching}, printed ab")
    need(zero(matching - a ** 2 / 2), f"W1 = {matching}, printed a^2/2")
    VALUES["w1"] = coeffs(matching)


@item("S05")
def s05():
    # sharpness.tex:153-158 symmetric difference: b|t| per slice, b/2 total
    dens = slice_density()
    tot = 0
    for sign in (1, -1):
        c0, c1 = a, a + B_ * t
        lo, hi = (c0, c1) if sign > 0 else (c1, c0)
        # x1 >= 0 half: the difference is the interval (lo, hi); double it.
        cond = 2 * sp.integrate(dens, (x, lo, hi))
        need(zero(cond - sign * B_ * t), f"conditional prob {cond}")
        rng = (0, 1) if sign > 0 else (-1, 0)
        tot += sp.integrate(cond * dens, (t, *rng))
    need(zero(tot - B_ / 2), f"rho(A delta B) = {tot}, printed b/2")
    VALUES["symdiff_over_b"] = fmt(sp.cancel(tot / B_))


def map_values(in_a, in_b, sgn):
    """T_mu and T_nu on a region (sharpness.tex:120-122)."""
    tm = sp.Matrix([0, 0]) if in_a else sp.Matrix([sgn, 0])
    tn = sp.Matrix([0, B_]) if in_b else sp.Matrix([sgn, 0])
    return tm, tn


@item("S06")
def s06():
    # sharpness.tex:159-166 |T - T~|^2 = 1_{A delta B} + b^2 1_B
    for in_a in (True, False):
        for in_b in (True, False):
            for sgn in (1, -1):
                tm, tn = map_values(in_a, in_b, sgn)
                lhs = (tm - tn).dot(tm - tn)
                rhs = (1 if in_a != in_b else 0) + (B_ ** 2 if in_b else 0)
                need(zero(lhs - rhs), f"region A={in_a} B={in_b}: {lhs}")


def map_sq_direct():
    """Integrate |T - T~|^2 over the square by pieces, x1 >= 0 doubled."""
    dens = slice_density()
    total = 0
    for sign in (1, -1):
        def integrand(ex):
            u_cen = ex[0] == a          # u active piece is the constant a
            ut_cen = ex[1] == a + B_ * t
            tm, tn = map_values(u_cen, ut_cen, 1)
            return (tm - tn).dot(tm - tn) * dens
        brk = [a, a + B_ * t] if sign > 0 else [a + B_ * t, a]
        cond = 2 * piecewise_integral([pieces_u(), pieces_ut()], integrand,
                                      sp.Integer(0), sp.Integer(1), brk,
                                      slice_samples(sign))
        rng = (0, 1) if sign > 0 else (-1, 0)
        total += sp.integrate(cond * dens, (t, *rng))
    return sp.expand(total)


@item("S07")
def s07():
    # sharpness.tex:167-170 ||T - T~||^2 = b/2 + a b^2
    direct = map_sq_direct()
    need(zero(direct - (B_ / 2 + a * B_ ** 2)),
         f"direct integral {direct}, printed b/2 + a b^2")
    VALUES["map_sq"] = coeffs(direct)


@item("S08")
def s08():
    # sharpness.tex:174-181 W2 = a^(3/2)/2, map = sqrt(a) sqrt(1+a^2)/2
    w2sq = a * B_ ** 2
    msq = B_ / 2 + a * B_ ** 2
    need(zero(w2sq - (a ** Q(3, 2) / 2) ** 2), f"W2^2 = {w2sq}")
    need(zero(msq - (sp.sqrt(a) / 2 * sp.sqrt(1 + a ** 2)) ** 2),
         f"map^2 = {msq}")


@item("S09")
def s09():
    # sharpness.tex:182-188 ratio = 2^(alpha-1) sqrt(1+a^2) a^((1-3 alpha)/2)
    msq = B_ / 2 + a * B_ ** 2
    w2 = sp.sqrt(a * B_ ** 2)
    ratio = sp.sqrt(msq) / w2 ** al
    printed = 2 ** (al - 1) * sp.sqrt(1 + a ** 2) * a ** ((1 - 3 * al) / 2)
    q_ = sp.simplify(sp.powsimp(sp.expand_power_base(
        sp.expand_log(sp.log(ratio) - sp.log(printed), force=True),
        force=True), force=True))
    need(q_ == 0, f"log(ratio/printed) = {q_}")


@item("S10")
def s10():
    # sharpness.tex:187 -> +infinity as a -> 0 for every alpha > 1/3
    printed = 2 ** (al - 1) * sp.sqrt(1 + a ** 2) * a ** ((1 - 3 * al) / 2)
    for alv in (Q(1, 3) + Q(1, 1000), Q(1, 2), Q(2, 3), Q(1), Q(3)):
        lim = sp.limit(printed.subs(al, alv), a, 0, "+")
        need(lim == sp.oo, f"alpha = {alv}: limit {lim}")
    # symbolic: exponent negative, prefactor >= 2^(alpha-1) > 0
    need(sp.solve_univariate_inequality((1 - 3 * al) / 2 < 0, al,
                                        relational=False)
         == sp.Interval.open(Q(1, 3), sp.oo), "exponent sign set")


@item("S11")
def s11():
    # added: the family attains the exponent exactly. At alpha = 1/3 the
    # ratio^6 is (1 + a^2)^3 / 16, bounded between 1/16 and (5/4)^3/16.
    msq = B_ / 2 + a * B_ ** 2
    w2sq = a * B_ ** 2
    r6 = sp.cancel(msq ** 3 / w2sq)      # (map / W2^(1/3))^6
    need(zero(r6 - (1 + a ** 2) ** 3 / 16), f"ratio^6 = {r6}")
    need(sp.limit(r6, a, 0, "+") == Q(1, 16), "limit at 0")
    need(zero(r6.subs(a, Q(1, 2)) - Q(125, 1024)), "value at 1/2")
    need(sp.Poly(sp.diff(r6, a), a).all_coeffs()[-1] == 0
         and all(c >= 0 for c in sp.Poly(sp.diff(r6, a) / a, a).all_coeffs()),
         "ratio^6 not increasing on a > 0")
    # alpha < 1/3: the ratio tends to 0.
    printed = 2 ** (al - 1) * sp.sqrt(1 + a ** 2) * a ** ((1 - 3 * al) / 2)
    need(sp.limit(printed.subs(al, Q(1, 4)), a, 0, "+") == 0, "alpha=1/4")
    VALUES["ratio6_at_third"] = coeffs(r6)


def cstar_sq(dd, c0=None):
    """gradient.tex:101-105 on K = Y = [-1,1]^d: R = L = sqrt(d),
    P_K/|K| = d 2^(d-1) / 2^d = d/2."""
    c0 = printed_C0() if c0 is None else c0
    rr = dd   # R^2
    ll = dd   # L^2
    pk_over_k = Q(1, 2) * dd
    return 12 * dd * rr * (1 + sp.sqrt(c0)) ** 2 + \
        printed_slice_constant() * ll * pk_over_k


@item("S12")
def s12():
    # added: the cube family obeys gradient:finite, map <= C_* W2^(1/3):
    # (map^2)^3 <= C_*^6 W2^2, i.e. ratio^6 <= C_*^6, for every d >= 2.
    msq = B_ / 2 + a * B_ ** 2
    w2sq = a * B_ ** 2
    r6 = sp.cancel(msq ** 3 / w2sq)
    sup_r6 = r6.subs(a, DOMAIN[1])          # r6 is increasing (S11)
    c2 = sp.expand(cstar_sq(d))
    per_d2 = sp.expand(c2 / d ** 2)
    need(sp.expand(c2 - per_d2 * d ** 2) == 0 and not per_d2.has(d),
         "C_*^2 is not d^2 times a constant")
    VALUES["cstar_sq_cube"] = surd(per_d2, 2)
    # per_d2 = p + q sqrt 2 with p, q > 0; C_*^6 >= per_d2^3 * 64 (d >= 2)
    p_, q_ = (sp.Rational(v) for v in VALUES["cstar_sq_cube"].split())
    need(p_ > 0 and q_ >= 0, "C_*^2 sign")
    need(64 * p_ ** 3 > sup_r6, "C_*^6 does not dominate the family")


# ================================================ finite_stability.tex

@item("P01")
def p01():
    # finite_stability.tex:169 weighted intercept mean a^2 for both
    masses = [(1 - a) / 2, (1 - a) / 2, a]
    inter_u = [0, 0, a]
    inter_ut = [0, 0, a]   # a + b x2 has intercept a, slope b e2
    for ic in (inter_u, inter_ut):
        mean = sum(m * c for m, c in zip(masses, ic))
        need(zero(mean - a ** 2), f"intercept mean {mean}")


@item("P02")
def p02():
    # finite_stability.tex:171-173 masses of max{-x1,x1,a+s b x2}, s in [0,1]
    dens = slice_density()
    cen = 2 * (a + s * B_ * t) * dens
    mc = sp.integrate(cen * dens, (t, -1, 1))
    need(zero(mc - a), f"central mass along the path {mc}")
    need(zero(sp.integrate((1 - cen) / 2 * dens, (t, -1, 1)) - (1 - a) / 2),
         "outer mass along the path")


def cond_f_sq(sign):
    """E[f^2 | x2 = t], f = u~ - u, x1 >= 0 doubled (finite_stability:175-183)."""
    dens = slice_density()

    def integrand(ex):
        return (ex[1] - ex[0]) ** 2 * dens
    brk = [a, a + B_ * t] if sign > 0 else [a + B_ * t, a]
    return 2 * piecewise_integral([pieces_u(), pieces_ut()], integrand,
                                  sp.Integer(0), sp.Integer(1), brk,
                                  slice_samples(sign))


@item("P03")
def p03():
    # finite_stability.tex:176-183 E[f^2 | x2=t] = a q^2 + q^3/3 or - 2q^3/3
    for sign in (1, -1):
        qv = B_ * t * sign          # q = b|t|
        got = cond_f_sq(sign)
        want = a * qv ** 2 + (qv ** 3 / 3 if sign > 0 else -2 * qv ** 3 / 3)
        need(zero(got - want), f"t sign {sign}: {sp.factor(got)}")


@item("P04")
def p04():
    # finite_stability.tex:188-193 = a b^2/3 - b^3/24 = 5a^3/64 = 5/16 W2^2
    dens = slice_density()
    tot = sp.integrate(cond_f_sq(1) * dens, (t, 0, 1)) + \
        sp.integrate(cond_f_sq(-1) * dens, (t, -1, 0))
    need(zero(tot - (a * B_ ** 2 / 3 - B_ ** 3 / 24)), f"average {tot}")
    need(zero(tot - 5 * a ** 3 / 64), f"5a^3/64 vs {tot}")
    ratio = sp.cancel(tot / (a * B_ ** 2))
    need(ratio == Q(5, 16), f"ratio to W2^2 {ratio}")
    VALUES["pot_sq"] = coeffs(tot)
    VALUES["pot_over_w2sq"] = fmt(ratio)


@item("P05")
def p05():
    # added: the potential bound (1+sqrt C0) R W2 holds on the family with
    # R = sqrt d: 5/16 <= (1 + sqrt C0)^2 d for d >= 2.
    lhs = Q(5, 16)
    rhs = (1 + sp.sqrt(printed_C0())) ** 2 * 2
    need(sp.expand(rhs - lhs).is_positive, "potential bound fails")


@item("P06")
def p06():
    # finite_stability.tex:52-57 |y_i(t)-y_j(t)|^2 expansion and positivity
    av = sp.Matrix(sp.symbols("a1:4", real=True))
    bv = sp.Matrix(sp.symbols("b1:4", real=True))
    lhs = ((1 - t) * av + t * bv).dot((1 - t) * av + t * bv)
    rhs = (1 - t) ** 2 * av.dot(av) + t ** 2 * bv.dot(bv) + \
        2 * t * (1 - t) * av.dot(bv)
    need(zero(lhs - rhs), "expansion")


@item("P07")
def p07():
    # finite_stability.tex:50-51 swapping changes cost by 2 (y_i0-y_j0).(y_i1-y_j1)
    yi0, yj0, yi1, yj1 = (sp.Matrix(sp.symbols(f"{n}1:4", real=True))
                          for n in ("p", "q", "r", "u"))

    def sq(v):
        return v.dot(v)
    swapped = sq(yi0 - yj1) + sq(yj0 - yi1)
    orig = sq(yi0 - yi1) + sq(yj0 - yj1)
    need(zero(swapped - orig - 2 * (yi0 - yj0).dot(yi1 - yj1)),
         "swap identity")


def cell_system(n, dim):
    g = {}
    bvec = {}
    for i in range(n):
        for j in range(i + 1, n):
            g[(i, j)] = g[(j, i)] = sp.Symbol(f"g{i}{j}")
            bvec[(i, j)] = bvec[(j, i)] = sp.Matrix(
                [sp.Symbol(f"b{i}{j}_{k}") for k in range(dim)])
    q = sp.symbols(f"q0:{n}")
    r = sp.symbols(f"r0:{n}")
    v = [sp.Matrix([sp.Symbol(f"v{i}_{k}") for k in range(dim)])
         for i in range(n)]

    def DM(i, rr, vv):
        return sum(g[(i, j)] * (rr[i] - rr[j]) +
                   bvec[(i, j)].dot(vv[i] - vv[j]) for j in range(n) if j != i)

    def DBq(i, qq):
        return sum((bvec[(i, j)] * (qq[i] - qq[j]) for j in range(n) if j != i),
                   sp.zeros(dim, 1))
    return g, bvec, q, r, v, DM, DBq


@item("P08")
def p08():
    # finite_stability.tex:76-88 symmetric duality; cells.tex:46-55
    n, dim = 4, 2
    g, bvec, q, r, v, DM, DBq = cell_system(n, dim)
    zv = [sp.zeros(dim, 1)] * n
    lhs = sum(q[i] * DM(i, r, v) for i in range(n))
    mass = sum(g[(i, j)] * (q[i] - q[j]) * (r[i] - r[j])
               for i in range(n) for j in range(i + 1, n))
    site = sum((q[i] - q[j]) * bvec[(i, j)].dot(v[i] - v[j])
               for i in range(n) for j in range(i + 1, n))
    need(zero(lhs - mass - site), "pairwise form of sum q_i DM_i[r,v]")
    need(zero(site - sum(v[i].dot(DBq(i, q)) for i in range(n))),
         "site part != sum v_i . DB_i[q,0]")
    # duality: sum r_i DM_i[q,0] + sum v_i.DB_i[q,0] = sum q_i DM_i[r,v]
    dual = sum(r[i] * DM(i, q, zv) for i in range(n)) + \
        sum(v[i].dot(DBq(i, q)) for i in range(n))
    need(zero(dual - lhs), "duality identity")


@item("P09")
def p09():
    # cells.tex:163-166 q.Gq = sum_{i<j} g_ij (q_i - q_j)^2
    n, dim = 4, 1
    g, bvec, q, r, v, DM, DBq = cell_system(n, dim)
    zv = [sp.zeros(dim, 1)] * n
    qgq = sum(q[i] * DM(i, q, zv) for i in range(n))
    need(zero(qgq - sum(g[(i, j)] * (q[i] - q[j]) ** 2
                        for i in range(n) for j in range(i + 1, n))),
         "q.Gq")


@item("P10")
def p10():
    # finite_stability.tex:95-131 constant propagation: E_r <= sqrt(C0) R w
    # sqrt(E_r) gives sqrt(E_r) <= sqrt(C0) R w; then R w + sqrt(C0) R w.
    c0 = printed_C0()
    need(sp.sqrt(c0) == 9 * sp.sqrt(2), f"sqrt({c0}) is not 9 sqrt 2")
    Er = sp.Symbol("E_r", nonnegative=True)
    k = sp.sqrt(c0) * R * w
    # E <= k sqrt(E) with E >= 0  <=>  sqrt(E)(sqrt(E) - k) <= 0
    need(zero(Er - k * sp.sqrt(Er) - sp.sqrt(Er) * (sp.sqrt(Er) - k)),
         "factorization")
    need(zero(R * w + k - (1 + sp.sqrt(c0)) * R * w), "(1 + sqrt C0) R w")


# ======================================================== moments.tex

@item("M01")
def m01():
    # moments.tex:170-172 Phi((X+Z)/2) = (Phi X + Phi Z)/2 + |X - Z|^2/4
    X = sp.Matrix(sp.symbols("X1:4", real=True))
    Z = sp.Matrix(sp.symbols("Z1:4", real=True))

    def phi(v):
        return R ** 2 - v.dot(v)
    need(zero(phi((X + Z) / 2) - (phi(X) + phi(Z)) / 2 - (X - Z).dot(X - Z) / 4),
         "midpoint identity")


al_, be_, Am, Ap = sp.symbols("alpha_i beta_i A_m A_p", positive=True)


@item("M02")
def m02():
    # moments.tex:188-197 subtracting the averaged endpoint terms
    gam = sp.sqrt(al_ * be_)
    dl = al_ - be_
    lhs = (al_ * Am + be_ * Ap) / 2 - gam * (Am + Ap) / 2
    rhs = ((al_ + be_) / 2 - gam) * (Am + Ap) / 2 + dl / 4 * (Am - Ap)
    need(zero(lhs - rhs), "subtraction identity")


@item("M03")
def m03():
    # moments.tex:199-203 (alpha+beta)/2 - gamma = delta^2/(2(sqrt a+sqrt b)^2)
    #                     <= delta^2/(8 gamma)
    p_, q_ = sp.symbols("p q", positive=True)    # alpha = p^2, beta = q^2
    al2, be2, gam = p_ ** 2, q_ ** 2, p_ * q_
    dl = al2 - be2
    need(zero(sp.cancel((al2 + be2) / 2 - gam - dl ** 2 / (2 * (p_ + q_) ** 2))),
         "first equality")
    # delta^2/(8 gamma) - delta^2/(2(p+q)^2) = delta^2 (p-q)^2 / (8 pq (p+q)^2)
    diff = sp.cancel(dl ** 2 / (8 * gam) - dl ** 2 / (2 * (p_ + q_) ** 2))
    need(zero(diff - dl ** 2 * (p_ - q_) ** 2 / (8 * gam * (p_ + q_) ** 2)),
         "SOS certificate for the second inequality")


@item("M04")
def m04():
    # moments.tex:204-208 |Phi X - Phi Z| = |(Z-X).(Z+X)| <= 2R|X-Z|
    X = sp.Matrix(sp.symbols("X1:4", real=True))
    Z = sp.Matrix(sp.symbols("Z1:4", real=True))
    need(zero((R ** 2 - X.dot(X)) - (R ** 2 - Z.dot(Z)) - (Z - X).dot(Z + X)),
         "difference of squares")
    # |Z + X| <= |Z| + |X| <= 2R, then Cauchy-Schwarz: constant 2
    need(zero(R + R - 2 * R), "constant 2R")


@item("M05")
def m05():
    # moments.tex:209-214 A/4 <= R^2 B/8 + (R/2) sqrt(A B)
    n = 4
    xs = sp.symbols(f"x0:{n}", real=True)   # x_i = |delta_i|/sqrt(gamma_i)
    ys = sp.symbols(f"y0:{n}", real=True)   # y_i = sqrt(gamma_i D_i)
    lag = (sum(v ** 2 for v in xs) * sum(v ** 2 for v in ys)
           - sum(p * q for p, q in zip(xs, ys)) ** 2)
    need(zero(lag - sum((xs[i] * ys[j] - xs[j] * ys[i]) ** 2
                        for i in range(n) for j in range(i + 1, n))),
         "Lagrange identity")
    # coefficients: (delta^2/(8 gamma)) R^2 sums to R^2 B / 8;
    # (|delta|/4) 2R sqrt(D) sums to (R/2) sum x_i y_i <= (R/2) sqrt(AB)
    need(Q(1, 4) * 2 == Q(1, 2), "1/4 * 2R = R/2")


@item("M06")
def m06():
    # moments.tex:215-221 AM-GM and A <= 5 R^2 B
    sA, sB = sp.symbols("sA sB", positive=True)  # A = sA^2, B = sB^2
    gap = sA ** 2 / 8 + R ** 2 * sB ** 2 / 2 - R / 2 * sA * sB
    need(zero(gap - (sA - 2 * R * sB) ** 2 / 8), "AM-GM SOS certificate")
    # A/4 <= R^2 B/8 + A/8 + R^2 B/2  ->  (1/4 - 1/8) A <= (1/8 + 1/2) R^2 B
    const = (Q(1, 8) + Q(1, 2)) / (Q(1, 4) - Q(1, 8))
    need(const == 5, f"rearranged constant {const}")
    VALUES["moment_A_const"] = fmt(const)


@item("M07")
def m07():
    # added: the quadratic A/4 <= R^2B/8 + (R/2)sqrt(AB) gives directly
    # sqrt A <= (1 + sqrt(3/2)) R sqrt B, A <= (5/2 + sqrt 6) R^2 B < 5 R^2 B.
    z = sp.Symbol("z", positive=True)    # z = sqrt(A)/(R sqrt(B))
    roots = sp.solve(sp.Eq(z ** 2 / 4, Q(1, 8) + z / 2), z)
    need(len(roots) == 1, f"roots {roots}")
    sharp = sp.expand(roots[0] ** 2)
    need(zero(sharp - (Q(5, 2) + sp.sqrt(6))), f"sharp constant {sharp}")
    # 5 - (5/2 + sqrt 6) = 5/2 - sqrt 6 > 0 since 25/4 > 6
    need(Q(25, 4) > 6, "5/2 > sqrt 6")
    VALUES["moment_sharp_const"] = surd(sharp, 6)


@item("M08")
def m08():
    # moments.tex:224-233 alpha X - beta Z = delta Z + alpha (X - Z)
    X = sp.Matrix(sp.symbols("X1:4", real=True))
    Z = sp.Matrix(sp.symbols("Z1:4", real=True))
    need(zero((al_ * X - be_ * Z - ((al_ - be_) * Z + al_ * (X - Z))).norm()),
         "Delta B identity")


@item("M09")
def m09():
    # moments.tex:234-238 alpha, beta, gamma in [M/2, 2M] give
    # alpha^2/M <= 8 gamma and B <= 2E  (scale M = 1, gamma = sqrt(alpha beta))
    # Enlarged box (alpha and gamma independent): max alpha^2 = 4 against
    # min 8 gamma = 4, so the factor 8 suffices even there.
    need(Q(2) ** 2 <= 8 * Q(1, 2), "alpha^2/M <= 8 gamma on the enlarged box")
    # Coupled box: (alpha^2/gamma)^2 = alpha^3/beta is increasing in alpha and
    # decreasing in beta, so its maximum is at alpha = 2, beta = 1/2.
    ab, bb = sp.symbols("alpha_b beta_b", positive=True)
    ratio_sq = ab ** 3 / bb
    need(sp.diff(ratio_sq, ab).is_positive and sp.diff(ratio_sq, bb).is_negative,
         "monotonicity of alpha^3/beta")
    worst = ratio_sq.subs({ab: 2, bb: Q(1, 2)})
    need(worst == 16, f"max alpha^3/beta = {worst}")
    need(worst <= 8 ** 2, "alpha^2/gamma <= 8 on the coupled box")
    # gamma = sqrt(alpha beta) >= 1/2 gives delta^2/gamma <= 2 delta^2 / M
    need(sp.sqrt(Q(1, 2) * Q(1, 2)) == Q(1, 2) and 1 / Q(1, 2) <= 2,
         "1/gamma <= 2/M")


@item("M10")
def m10():
    # moments.tex:240-245 2R^2 E + 2 sum (alpha^2/M) D <= 2R^2E + 16A
    #                      <= 162 R^2 E
    u_, v_ = sp.symbols("u v", real=True)
    need(zero(2 * u_ ** 2 + 2 * v_ ** 2 - (u_ + v_) ** 2 - (u_ - v_) ** 2),
         "(u+v)^2 <= 2u^2 + 2v^2")
    total = 2 + 2 * 8 * 5 * 2       # 2R^2E + 16 * (5 R^2 B), B <= 2E
    VALUES["C0"] = str(total)
    need(total == printed_C0(), f"chain gives {total}, printed "
                                f"{printed_C0()}")


# ============================ the cube family through the cell calculus

def cube_cells(cl, cr, cc):
    """Cells of max{-x1 + cl, x1 + cr, cc} on the cube (sites -e1, e1, 0);
    masses and first moments (e1 component) under rho."""
    dens = slice_density()
    lo, hi = cl - cc, cc - cr       # central cell lo <= x1 <= hi
    m = {"L": (lo + 1) * dens, "R": (1 - hi) * dens, "C": (hi - lo) * dens}
    mom = {"L": (lo ** 2 - 1) / 2 * dens, "R": (1 - hi ** 2) / 2 * dens,
           "C": (hi ** 2 - lo ** 2) / 2 * dens}
    return m, mom


@item("E01")
def e01():
    # cells.tex:27-55 on the cube family: g = 1/2 on both faces,
    # b = (1/2)(face position) e1; the s -> 0 limits of moments.tex:246-249
    qL, qR, qC = sp.symbols("qL qR qC", real=True)
    base = (0, 0, a)
    qq = (qL, qR, qC)
    minus = cube_cells(*(c - s * q for c, q in zip(base, qq)))
    plus = cube_cells(*(c + s * q for c, q in zip(base, qq)))
    # face coefficients from (cells:face-coefficients): face {x1 = const}
    # has measure 2^(d-1), |K| = 2^d, |y_i - y_j| = 1
    g = Q(1, 2)
    faces = {("C", "L"): -a, ("C", "R"): a}
    nb = {"C": ["L", "R"], "L": ["C"], "R": ["C"]}
    qv = {"L": qL, "R": qR, "C": qC}

    def face(i, j):
        return faces.get((i, j), faces.get((j, i)))
    for i in ("L", "R", "C"):
        dm = sum(g * (qv[i] - qv[j]) for j in nb[i])
        db = sum(g * face(i, j) * (qv[i] - qv[j]) for j in nb[i])
        dl = minus[0][i] - plus[0][i]
        dB = minus[1][i] - plus[1][i]
        need(zero(sp.limit(sp.cancel(dl / (2 * s)), s, 0) + dm),
             f"cell {i}: delta/(2s) -> {sp.cancel(dl / (2 * s))}")
        need(zero(sp.limit(sp.cancel(dB / (2 * s)), s, 0) + db),
             f"cell {i}: DeltaB/(2s) -> {sp.cancel(dB / (2 * s))}")


@item("E02")
def e02():
    # added: on the cube family, sum |DB|^2/M <= lambda sum |DM|^2/M with
    # best lambda = a (generalized eigenvalues a, a^3), far below 162 R^2.
    xq, yq, lam = sp.symbols("xq yq lam", real=True)  # q_C-q_L, q_C-q_R
    g = Q(1, 2)
    M = {"L": (1 - a) / 2, "R": (1 - a) / 2, "C": a}
    DMv = {"C": g * (xq + yq), "L": -g * xq, "R": -g * yq}
    DBv = {"C": g * (-a) * xq + g * a * yq, "L": g * (-a) * (-xq),
           "R": g * a * (-yq)}
    lhs = sum(DBv[k] ** 2 / M[k] for k in M)
    rhs = sum(DMv[k] ** 2 / M[k] for k in M)
    P = sp.hessian(lhs, (xq, yq)) / 2
    Qm = sp.hessian(rhs, (xq, yq)) / 2
    # the denominator form is positive definite for 0 < a < 1/2, so the best
    # constant is the largest generalized eigenvalue
    for minor in (Qm[0, 0], Qm.det()):
        num = sp.Poly(sp.numer(sp.together(minor)), a)
        den = sp.Poly(sp.denom(sp.together(minor)), a)
        for poly in (num, den):
            at_zero = 1 if poly.eval(0) == 0 else 0
            need(poly.count_roots(0, DOMAIN[1]) - at_zero == 0,
                 "a minor changes sign on (0, 1/2]")
        need(minor.subs(a, Q(1, 4)) > 0, "denominator form not definite")
    eigs = sp.roots(sp.Poly(sp.factor(sp.det(P - lam * Qm) * a * (1 - a) ** 2),
                            lam))
    eigs = sorted(eigs, key=lambda e: sp.Poly(e, a).degree())
    need([sp.expand(e) for e in eigs] == [a, a ** 3], f"eigenvalues {eigs}")
    need(sp.Poly(a - a ** 3, a).count_roots(0, DOMAIN[1]) == 1,
         "a^3 < a on (0, 1/2]: only the root 0")
    need(DOMAIN[1] <= printed_C0() * 2, "a < 162 R^2 with R^2 >= d >= 2")
    VALUES["cube_moment_eigs"] = "a a^3"


# ======================================================= gradient.tex

@item("G01")
def g01():
    # gradient.tex:44-52 telescoping for a generic quartic g; each side <= Lh
    cs = sp.symbols("c0:5", real=True)
    al1, be1 = sp.symbols("lo hi", real=True)
    gg = sum(c * x ** k for k, c in enumerate(cs))
    lhs = sp.integrate(gg.subs(x, x + h) - gg, (x, al1, be1 - h))
    rhs = sp.integrate(gg, (x, be1 - h, be1)) - sp.integrate(gg, (x, al1, al1 + h))
    need(zero(lhs - rhs), "telescoping identity")
    need(zero(L * h + L * h - 2 * L * h), "bound 2Lh")


@item("G02")
def g02():
    # gradient.tex:55-60 delta^2 <= 2L delta on [0, 2L]; per slice 4L^2 h
    dl = sp.Symbol("delta", nonnegative=True)
    need(zero(2 * L * dl - dl ** 2 - dl * (2 * L - dl)), "certificate")
    per_slice = 2 * L * (2 * L * h)     # int delta^2 <= 2L int delta <= 2L*2Lh
    need(zero(per_slice - 4 * L ** 2 * h), "4 L^2 h")


@item("G03")
def g03():
    # gradient.tex:61-65 excluded strip: measure <= h A_j/|K|, |d_j f| <= 2L
    need(zero((L + L) ** 2 - 4 * L ** 2), "(2L)^2 = 4L^2")


@item("G04")
def g04():
    # gradient.tex:67-72 int |D_{j,h} f|^2 <= (4/h^2) ||f||^2
    f1, f0 = sp.symbols("f1 f0", real=True)
    need(zero(2 * f1 ** 2 + 2 * f0 ** 2 - (f1 - f0) ** 2 - (f1 + f0) ** 2),
         "(a-b)^2 <= 2a^2+2b^2")
    const = 2 * (1 + 1)        # each translate has norm <= ||f||
    need(const == 4, "4/h^2")


@item("G05")
def g05():
    # gradient.tex:73-81 (a+b+c)^2 <= 3(a^2+b^2+c^2); 12/h^2 and 24 + 4 = 28
    p_, q_, r_ = sp.symbols("p q r", real=True)
    need(zero(3 * (p_ ** 2 + q_ ** 2 + r_ ** 2) - (p_ + q_ + r_) ** 2
              - ((p_ - q_) ** 2 + (q_ - r_) ** 2 + (r_ - p_) ** 2)),
         "SOS for the three-term inequality")
    allowed = 3 * 4             # 3 * 4/h^2 ||f||^2
    quotient = 3 * (4 + 4)      # 3 * (4L^2hA + 4L^2hA)/|K|
    excluded = 4                # (2L)^2 * hA/|K|
    need(allowed == 12, "12/h^2")
    need(quotient + excluded == printed_slice_constant(),
         f"24 + 4 = {quotient + excluded}, printed {printed_slice_constant()}")
    VALUES["slice_consts"] = f"{allowed} {quotient} {excluded}"


@item("G06")
def g06():
    # gradient.tex:17-22, 82 summing over j = 1..d gives 12d and 28 P_K
    Aj = sp.symbols("A1:6", positive=True)
    f2, K = sp.symbols("f2 K", positive=True)
    for dd in range(2, 6):
        tot = sum(12 / h ** 2 * f2 + printed_slice_constant() * L ** 2 * h
                  * Aj[j] / K for j in range(dd))
        PK = sum(Aj[:dd])
        need(zero(tot - (12 * dd / h ** 2 * f2
                         + 28 * L ** 2 * PK / K * h)), f"d = {dd}")


@item("G07")
def g07():
    # added: the slice bound on the cube family (L = 1, P_K/|K| = d/2,
    # ||f||^2 = 5a^3/64) holds for every h > 0, and its h-minimum has the
    # same order a as the left side: the scaling is saturated.
    msq = B_ / 2 + a * B_ ** 2
    A_ = 12 * d * Q(5, 64) * a ** 3        # 12 d ||f||^2
    B2 = printed_slice_constant() * 1 * d / 2
    rhs = A_ / h ** 2 + B2 * h
    hs = sp.solve(sp.diff(rhs, h), h)
    need(len(hs) == 1, f"critical points {hs}")
    mn = sp.simplify(rhs.subs(h, hs[0]))
    cube_ratio = sp.simplify(msq ** 3 / mn ** 3)
    lim = sp.limit(cube_ratio, a, 0, "+")
    need(sp.simplify(mn ** 3 - 27 * A_ * B2 ** 2 / 4) == 0, "min value")
    need(sp.simplify(lim * d ** 3).is_Rational, f"limit {lim}")
    need(lim.subs(d, 2) < 1, "slice bound violated on the family")
    # the ratio is increasing in a; check the bound at a = 1/2, d = 2
    need(cube_ratio.subs({a: DOMAIN[1], d: 2}) < 1, "violated at a = 1/2")
    VALUES["slice_saturation_cubed"] = fmt(sp.simplify(lim * d ** 3))


@item("C01")
def c01():
    # gradient.tex:99-124 C_* with h = w^(2/3)
    c0 = printed_C0()
    P, Qc = sp.symbols("P_K K", positive=True)
    hh = w ** h_exponent()
    fsq = ((1 + sp.sqrt(c0)) * R * w) ** 2
    bound = 12 * d / hh ** 2 * fsq + 28 * L ** 2 * P / Qc * hh
    cst2 = 12 * d * R ** 2 * (1 + sp.sqrt(162)) ** 2 + 28 * L ** 2 * P / Qc
    need(zero(sp.powsimp(sp.expand(bound - cst2 * w ** Q(2, 3)), force=True)),
         "bound != C_*^2 w^(2/3)")


@item("C02")
def c02():
    # added: h = w^theta gives order w^min(2 - 2 theta, theta), maximal
    # exactly at theta = 2/3 (exponent 2/3 on the square, 1/3 on the map).
    th = sp.Symbol("theta", positive=True)
    best = sp.solve(sp.Eq(2 - 2 * th, th), th)
    need(best == [Q(2, 3)], f"balance {best}")
    for tv in (Q(1, 2), Q(3, 5), Q(7, 10), Q(4, 5)):
        need(min(2 - 2 * tv, tv) < Q(2, 3), f"theta = {tv} not worse")
    need(h_exponent() == best[0], f"printed h exponent {h_exponent()}")
    VALUES["h_exponent"] = fmt(best[0])


# ---------------------------------------------------------- source check

def source_fragments():
    """Every ledger item's printed fragment occurs in its cited lines."""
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
    lines = ["family374 canonical summary v1", f"source_commit {SOURCE_COMMIT}"]
    for ident in ORDER:
        lines.append(f"{ident} {VERDICT.get(ident, 'unchecked')}")
    for name in VALUE_ORDER:
        lines.append(f"value {name} {VALUES.get(name, 'missing')}")
    lines.append("end")
    return lines


def main(argv=None):
    global CONTROL, B_
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--negative-control", choices=CONTROLS)
    args = ap.parse_args(argv)
    CONTROL = args.negative_control
    B_ = b_of(a)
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
    missing = [n for n in VALUE_ORDER if n not in VALUES]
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

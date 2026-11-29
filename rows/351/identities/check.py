#!/usr/bin/env python3
"""Exact checks of the doubly warped Ricci-flow identities and barrier algebra
in "A closed Ricci flow with bounded scalar curvature and finite-time curvature
blowup" (openai/math fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb,
build/sections/02-construction.tex to 06-barriers.tex), family 351.

Implementation 1.  Part A is a direct coordinate computation (Christoffel
symbols, Riemann and Ricci tensors, Laplacian) of
    g = chi(x)^2 dx^2 + phi(x)^2 g_{S^p} + r(x)^2 g_{S^q}
at explicit (p, q), with the round spheres in stereographic coordinates so
every component is a rational function.  Part B is an x-coordinate jet
calculus: chi, phi, r are jet symbols, d/dx is the total derivative, and d/dt
is defined by d/dt g = -2 Ric with the Ricci eigenvalues confirmed in Part A.
Functions of the evolving radius r are obtained by the chain rule
d/dr = (1/r_s) d/ds, d/dt|_r = d/dt|_x - (d/dt|_x r) d/dr.  Part C checks the
scalar barrier algebra and the exact dimension thresholds; inequalities are
proved by exact identities "difference = sum of products of factors whose
signs are hypotheses" or by exact integer arithmetic.

Run:  uv run --no-project --python 3.13 --with sympy==1.14.0 python check.py
Each check is exact: a symbolic difference must cancel to 0.  No floating
point is used for any verdict, and no assert is used, so python -O behaves
the same.  --negative-control NAME mutates one hypothesis; the affected item
must then fail and the program exits 1.
"""

import argparse
import hashlib
import itertools
import sys
from fractions import Fraction

import sympy as sp

SOURCE_COMMIT = "fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb"
CONTROLS = ("drift-sign", "q-plus-z", "drop-pv3", "L-equals-k", "a-equals-2",
            "q-eleven")
ORDER = ("C01 C02 C03 C04 C05 G01 G02 G03 G04 G05 G06 G07 G08 G09 G10 G11 G12 "
         "K01 K02 K03 K04 K05 K06 R01 R02 R03 R04 R05 R06 R07 R08 R09 R10 "
         "R11 R12 B01 B02 B03 B04 B05 B06 B07 B08 B09 B10").split()
SAMPLES = ((1, 1), (1, 2), (2, 1), (2, 2), (2, 3), (3, 2), (3, 3), (2, 4))
# Hash of the canonical summary, agreed with independent/independent_check.py.
PINNED_SUMMARY_SHA256 = (
    "f399d886b3f6e7a0d70a8c9260d16a8a5788bb99ecba895e7d27c5f2157b3682")

CONTROL = None
VERDICT = {}
NOTES = []


class CheckFailure(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise CheckFailure(msg)


def zero(expr, msg):
    """Exact zero test for a rational expression in symbols and derivatives."""
    e = sp.cancel(sp.together(expr))
    if e != 0:
        e = sp.cancel(sp.together(sp.powsimp(sp.expand(e), force=True)))
    need(e == 0, f"{msg}: residual {sp.sstr(e)[:200]}")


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
        return run
    return deco


def nonneg_certificate(diff, terms, msg):
    """diff must equal sum(coef * prod(factors)); every coef is a positive
    rational and every factor is listed with its sign hypothesis."""
    total = 0
    for coef, factors in terms:
        need(sp.Rational(coef) > 0, f"{msg}: nonpositive coefficient")
        prod = sp.Rational(coef)
        for f in factors:
            prod *= f
        total += prod
    zero(diff - total, msg)


# --------------------------------------------------------------------------
# Common symbols
# --------------------------------------------------------------------------
p, q, m = sp.symbols("p q m", positive=True)
k, d, a, L = sp.symbols("k d a L", positive=True)
delta, T, t = sp.symbols("delta T t", positive=True)
r_, z, v = sp.symbols("r z v", positive=True)
sig = sp.Symbol("sigma", positive=True)


def nu_of(kk, dd):
    return kk - dd / 2


def sigma_of(kk, dd):
    return kk / dd


def heat_op(F, rr, tt, zz, qq):
    """The operator D of 03-geometry.tex:93-95 on F(r, t)."""
    drift = (qq + zz) if CONTROL == "q-plus-z" else (qq - 1 + zz)
    return sp.diff(F, tt) - zz * sp.diff(F, rr, 2) - drift / rr * sp.diff(F, rr)


# --------------------------------------------------------------------------
# Part A: coordinate curvature at explicit (p, q)
# --------------------------------------------------------------------------
X0 = sp.Symbol("x")
CHI, PHI, RAD = [sp.Function(n)(X0) for n in ("chi", "phi", "rfun")]


def s_derivs(f):
    f1 = sp.diff(f, X0) / CHI
    f2 = sp.diff(f1, X0) / CHI
    return f1, f2


def predicted_sectional(pp, qq):
    ph1, ph2 = s_derivs(PHI)
    r1, r2 = s_derivs(RAD)
    return {
        ("0", "p"): -ph2 / PHI, ("0", "q"): -r2 / RAD,
        ("p", "p"): (1 - ph1**2) / PHI**2, ("q", "q"): (1 - r1**2) / RAD**2,
        ("p", "q"): -ph1 * r1 / (PHI * RAD),
    }


def predicted_ricci(pp, qq):
    K = predicted_sectional(pp, qq)
    h, hq, j, ell, mu = (K[("0", "p")], K[("0", "q")], K[("p", "p")],
                         K[("q", "q")], K[("p", "q")])
    return {"0": pp * h + qq * hq, "p": h + (pp - 1) * j + qq * mu,
            "q": hq + (qq - 1) * ell + pp * mu}, (h, hq, j, ell, mu)


def coordinate_geometry(pp, qq, metric=None):
    ys = sp.symbols(f"y1:{pp + 1}")
    ws = sp.symbols(f"w1:{qq + 1}")
    cp = 4 / (1 + sum(s**2 for s in ys))**2
    cq = 4 / (1 + sum(s**2 for s in ws))**2
    X = [X0, *ys, *ws]
    if metric is None:
        G = [CHI**2] + [PHI**2 * cp] * pp + [RAD**2 * cq] * qq
    else:
        G = [metric[0]] + [metric[1] * cp] * pp + [metric[2] * cq] * qq
    types = ["0"] + ["p"] * pp + ["q"] * qq
    n = len(X)
    Gam = [[[sp.cancel((sp.diff(G[i], X[b]) * int(i == c)
                        + sp.diff(G[i], X[c]) * int(i == b)
                        - sp.diff(G[b], X[i]) * int(b == c)) / (2 * G[i]))
             for c in range(n)] for b in range(n)] for i in range(n)]

    def riemann_up(i, b, c, e):
        return (sp.diff(Gam[i][e][b], X[c]) - sp.diff(Gam[i][c][b], X[e])
                + sum(Gam[i][c][l] * Gam[l][e][b] - Gam[i][e][l] * Gam[l][c][b]
                      for l in range(n)))
    return X, G, types, Gam, riemann_up


def pair_type(t1, t2):
    order = {"0": 0, "p": 1, "q": 2}
    return tuple(sorted((t1, t2), key=order.get))


_COORD = {}


def coordinate_data(pp, qq):
    """Cached geometry and lowered Riemann components R_{ibce}, (i,b) <= (c,e)."""
    if (pp, qq) not in _COORD:
        X, G, types, Gam, Rup = coordinate_geometry(pp, qq)
        n = len(X)
        pairs = list(itertools.combinations(range(n), 2))
        low = {}
        for (i, b) in pairs:
            for (c, e) in pairs:
                if (i, b) <= (c, e):
                    low[(i, b, c, e)] = sp.cancel(G[i] * Rup(i, b, c, e))
        _COORD[(pp, qq)] = (X, G, types, Gam, Rup, low)
    return _COORD[(pp, qq)]


def coordinate_riemann_check(pp, qq):
    """G01: every coordinate component equals the pure tensor
    K_ib (g_ic g_be - g_ie g_bc) with the sectional curvatures of
    03-geometry.tex:14-21."""
    X, G, types, Gam, Rup, low = coordinate_data(pp, qq)
    K = predicted_sectional(pp, qq)
    for (i, b, c, e), val in low.items():
        if (i, b) == (c, e):
            pred = K[pair_type(types[i], types[b])] * G[i] * G[b]
        else:
            pred = 0
        zero(val - pred, f"G01 (p,q)=({pp},{qq}) R_{i}{b}{c}{e}")


def coordinate_norm_check(pp, qq):
    """K01: sum_{abcd} R_abcd R^abcd from the raw coordinate components."""
    X, G, types, Gam, Rup, low = coordinate_data(pp, qq)
    _, (h, hq, j, ell, mu) = predicted_ricci(pp, qq)
    norm2 = 0
    for (i, b, c, e), val in low.items():
        if val != 0:
            mult = 4 if (i, b) == (c, e) else 8
            norm2 += sp.cancel(mult * val**2 / (G[i] * G[b] * G[c] * G[e]))
    pred_norm = 4 * (pp * h**2 + qq * hq**2 + sp.Rational(pp * (pp - 1), 2) * j**2
                     + sp.Rational(qq * (qq - 1), 2) * ell**2 + pp * qq * mu**2)
    zero(norm2 - pred_norm, f"K01 (p,q)=({pp},{qq}) |Rm|^2")


def coordinate_ricci_check(pp, qq):
    """G02: Ric_be = R^i_{b i e}, compared with lambda_type g_be; scalar."""
    X, G, types, Gam, Rup, low = coordinate_data(pp, qq)
    n = len(X)
    lam, _ = predicted_ricci(pp, qq)
    scal = 0
    for b in range(n):
        for e in range(b, n):
            ric = sp.cancel(sum(Rup(i, b, i, e) for i in range(n)))
            pred = lam[types[b]] * G[b] if b == e else 0
            zero(ric - pred, f"G02 (p,q)=({pp},{qq}) Ric_{b}{e}")
            if b == e:
                scal += sp.cancel(ric / G[b])
    zero(scal - (lam["0"] + pp * lam["p"] + qq * lam["q"]),
         f"G02 scalar (p,q)=({pp},{qq})")


def coordinate_laplacian_check(pp, qq):
    """G07: Delta F = g^{ab}(F_ab - Gamma^c_ab F_c) for F = F(x)."""
    X, G, types, Gam, Rup, low = coordinate_data(pp, qq)
    n = len(X)
    F = sp.Function("F")(X0)
    lap = sum((sp.diff(F, X[i], 2) - Gam[0][i][i] * sp.diff(F, X0)) / G[i]
              for i in range(n))
    f1, f2 = s_derivs(F)
    ph1, _ = s_derivs(PHI)
    r1, r2 = s_derivs(RAD)
    zero(lap - (f2 + (pp * ph1 / PHI + qq * r1 / RAD) * f1),
         f"G07 (p,q)=({pp},{qq}) Laplacian")
    zero(sp.cancel(lap.subs(F, RAD).doit())
         - (r2 + qq * r1**2 / RAD + pp * ph1 * r1 / PHI),
         f"G07 (p,q)=({pp},{qq}) Delta r")


def cone_coordinate_check(pp, qq):
    """G11: ds^2 + A^2 s^2 g_Sp + B^2 s^2 g_Sq is Ricci-flat."""
    mm = pp + qq
    A2 = sp.Rational(pp - 1, mm - 1)
    B2 = sp.Rational(qq - 1, mm - 1)
    X, G, types, Gam, Rup = coordinate_geometry(
        pp, qq, metric=(sp.Integer(1), A2 * X0**2, B2 * X0**2))
    n = len(X)
    for b in range(n):
        for e in range(b, n):
            ric = sp.cancel(sum(Rup(i, b, i, e) for i in range(n)))
            zero(ric, f"G11 cone (p,q)=({pp},{qq}) Ric_{b}{e}")


# --------------------------------------------------------------------------
# Part B: x-coordinate jet calculus for the flow
# --------------------------------------------------------------------------
NJ = 8
JCHI = sp.symbols(f"chi0:{NJ}", positive=True)
JPHI = sp.symbols(f"phi0:{NJ}", positive=True)
JR = sp.symbols(f"r0:{NJ}", positive=True)
FAMILIES = (JCHI, JPHI, JR)
# Generic function F(x, t) with jets F_{i,j} (for the commutator), and a
# generic function Q(rho, t) composed with r (for the operator identity).
NG = 5
JF = [[sp.Symbol(f"F_{i}_{jj}") for jj in range(NG)] for i in range(NG)]
JQ = [[sp.Symbol(f"Q_{i}_{jj}") for jj in range(NG)] for i in range(NG)]


def Dx(e):
    out = 0
    for fam in FAMILIES:
        for i in range(NJ):
            de = sp.diff(e, fam[i])
            if de != 0:
                need(i + 1 < NJ, "jet order exceeded")
                out += de * fam[i + 1]
    for i in range(NG):
        for jj in range(NG):
            de = sp.diff(e, JF[i][jj])
            if de != 0:
                need(i + 1 < NG, "F jet order exceeded")
                out += de * JF[i + 1][jj]
            de = sp.diff(e, JQ[i][jj])
            if de != 0:
                need(i + 1 < NG, "Q jet order exceeded")
                out += de * JQ[i + 1][jj] * JR[1]
    return out


def Ds(e):
    return Dx(e) / JCHI[0]


def jet_curvatures(pp, qq):
    phs = Ds(JPHI[0])
    phss = Ds(phs)
    rs = Ds(JR[0])
    rss = Ds(rs)
    h = -phss / JPHI[0]
    hq = -rss / JR[0]
    j = (1 - phs**2) / JPHI[0]**2
    ell = (1 - rs**2) / JR[0]**2
    mu = -phs * rs / (JPHI[0] * JR[0])
    lam0 = pp * h + qq * hq
    lamp = h + (pp - 1) * j + qq * mu
    lamq = hq + (qq - 1) * ell + pp * mu
    return dict(phs=phs, phss=phss, rs=rs, rss=rss, h=h, hq=hq, j=j, ell=ell,
                mu=mu, lam0=lam0, lamp=lamp, lamq=lamq)


GEO = jet_curvatures(p, q)
# d/dt g = -2 Ric: d/dt chi = -lam0 chi, d/dt phi = -lamp phi, d/dt r = -lamq r.
EVOL = {JCHI[0]: -GEO["lam0"] * JCHI[0], JPHI[0]: -GEO["lamp"] * JPHI[0],
        JR[0]: -GEO["lamq"] * JR[0]}
_DX_CACHE = {}


def dx_power(sym0, i):
    key = (sym0, i)
    if key not in _DX_CACHE:
        e = EVOL[sym0]
        for _ in range(i):
            e = Dx(e)
        _DX_CACHE[key] = e
    return _DX_CACHE[key]


def Dt(e):
    out = 0
    for fam in FAMILIES:
        for i in range(NJ):
            de = sp.diff(e, fam[i])
            if de != 0:
                out += de * dx_power(fam[0], i)
    rt = dx_power(JR[0], 0)
    for i in range(NG):
        for jj in range(NG):
            de = sp.diff(e, JF[i][jj])
            if de != 0:
                need(jj + 1 < NG, "F time order exceeded")
                out += de * JF[i][jj + 1]
            de = sp.diff(e, JQ[i][jj])
            if de != 0:
                need(i + 1 < NG and jj + 1 < NG, "Q order exceeded")
                out += de * (JQ[i + 1][jj] * rt + JQ[i][jj + 1])
    return out


def laplacian(e):
    """Laplacian of a function of (x, t) on the warped product (Part A)."""
    return Ds(Ds(e)) + (p * GEO["phs"] / JPHI[0] + q * GEO["rs"] / JR[0]) * Ds(e)


def radial(U):
    """r-derivatives and the fixed-r time derivative of a jet expression U."""
    rs = GEO["rs"]
    Ur = Ds(U) / rs
    Urr = Ds(Ur) / rs
    Ut = Dt(U) - Ur * Dt(JR[0])
    return Ur, Urr, Ut


# --------------------------------------------------------------------------
# Items
# --------------------------------------------------------------------------
@item("C01")
def c01():
    zero(nu_of(k, d) / d - (sigma_of(k, d) - sp.Rational(1, 2)), "nu/d")


@item("C02")
def c02():
    e = sp.Rational(1, 2) + nu_of(k, d) / d - sigma_of(k, d)
    zero(e, "exponent of sqrt(delta) delta^(nu/d) / theta")
    Y, tau = sp.symbols("Y tau", positive=True)
    lhs = sp.sqrt(delta) * Y * sp.exp(-(nu_of(k, d) / d) * (-sp.log(delta)))
    rhs = Y * delta**sigma_of(k, d)
    need(sp.simplify(sp.powsimp(sp.expand_log(sp.log(lhs) - sp.log(rhs),
                                              force=True))) == 0,
         "sqrt(delta) Y e^(-alpha tau) = Y theta")


def d_sign_data(qq):
    """For p = 2, m = q+2 >= 9: returns (sign(d-2), sign(d-5/2)) exactly."""
    mm = qq + 2
    S = (mm - 1) * (mm - 9)
    need(S >= 0, "d not real")
    # d > 2  <=>  m-5 > sqrt(S)  (m-5 > 0)  <=>  (m-5)^2 > S
    gt2 = (mm - 5) > 0 and (mm - 5)**2 > S
    # d < 5/2 <=> m-6 < sqrt(S) <=> m-6 < 0 or (m-6)^2 < S
    lt52 = (mm - 6) < 0 or (mm - 6)**2 < S
    return gt2, lt52


VALUES = {}


@item("C03")
def c03():
    mm = sp.Symbol("m")
    zero((mm - 5)**2 - (mm - 1) * (mm - 9) - 16, "(m-5)^2 - S = 16")
    zero((mm - 1) * (mm - 9) - (mm - 6)**2 - (2 * mm - 27), "S - (m-6)^2")
    # (m-1)(m-9) >= 0 with m = q+2 >= 3 iff m >= 9; integer scan plus the
    # factorisation (both factors increase in m).
    real = [qq for qq in range(1, 60) if (qq + 1) * (qq - 7) >= 0]
    need(real == list(range(7, 60)), "real range")
    VALUES["q_min_real_d"] = real[0]
    ok = []
    for qq in range(7, 60):
        gt2, lt52 = d_sign_data(qq)
        need(gt2, f"d <= 2 at q = {qq}")
        if lt52:
            ok.append(qq)
    # For m >= 14 the criterion 2m - 27 > 0 persists (linear, slope 2).
    need(ok == list(range(12, 60)), f"2<d<5/2 set {ok[:5]}")
    VALUES["q_min_d_lt_5_2"] = ok[0]
    if CONTROL == "q-eleven":
        need(d_sign_data(11)[1], "control: 2 < d < 5/2 claimed at q = 11")
    # Monotone decrease and limit: d = 4/(1 + sqrt((m-9)/(m-1))).
    S = sp.Symbol("S", positive=True)  # S = sqrt((m-1)(m-9))
    dd = ((mm - 1) - S) / 2
    expr = sp.expand(dd * ((mm - 1) + S)).subs(S**2, (mm - 1) * (mm - 9))
    zero(expr - 4 * (mm - 1), "d (m-1+S) = 4(m-1)")


@item("C04")
def c04():
    qq = sp.Symbol("q")
    mm = qq + 2
    zero((mm - 1) - (qq + 1), "m-1 = q+1")
    zero((mm - 1) * (mm - 9) - (qq + 1) * (qq - 7), "(m-1)(m-9) = (q+1)(q-7)")
    S = sp.Symbol("S", positive=True)
    M = sp.Symbol("m")
    dd = ((M - 1) - S) / 2
    zero(sp.expand(dd**2 - (M - 1) * dd + 2 * (M - 1)).subs(S**2, (M - 1) * (M - 9)),
         "quadratic for d")


@item("C05")
def c05():
    rr, dl, A, B = sp.symbols("r delta A B", positive=True)
    Ut = sp.Function("Ut")
    g = rr / sp.sqrt(dl)
    u = sp.log(A / B * rr) + Ut(g)
    f = rr * sp.diff(u, rr)
    gs = sp.Symbol("gamma", positive=True)
    U1 = sp.diff(Ut(gs), gs)
    U2 = sp.diff(Ut(gs), gs, 2)
    zero((f - (1 + g * U1.subs(gs, g))).doit(), "f = 1 + gamma Ut_gamma")
    fr = sp.diff(f, rr).doit()
    pred = (g / sp.sqrt(dl)) * (U2 + U1 / gs).subs(gs, g)
    zero(sp.simplify(fr - pred.doit()), "f_r")


@item("G01")
def g01():
    for pq in SAMPLES:
        coordinate_riemann_check(*pq)


@item("G02")
def g02():
    for pq in SAMPLES:
        coordinate_ricci_check(*pq)
    # Part B's flow uses the jet eigenvalues GEO with symbolic p, q.  Map the
    # jets to derivatives of chi, phi, r and compare them with the coordinate
    # Ricci tensor Ric_bb / g_bb at every sample.
    to_fun = {}
    for fam, fun in ((JCHI, CHI), (JPHI, PHI), (JR, RAD)):
        for i in range(4):
            to_fun[fam[i]] = sp.diff(fun, X0, i) if i else fun
    for pp, qq in SAMPLES:
        X, G, types, Gam, Rup, low = coordinate_data(pp, qq)
        seen = set()
        for b, ty in enumerate(types):
            if ty in seen:
                continue
            seen.add(ty)
            ric = sp.cancel(sum(Rup(i, b, i, b) for i in range(len(X))) / G[b])
            key = {"0": "lam0", "p": "lamp", "q": "lamq"}[ty]
            jet = GEO[key].subs({p: pp, q: qq}).subs(to_fun, simultaneous=True)
            zero(ric - jet, f"G02 jet {key} vs coordinates (p,q)=({pp},{qq})")


@item("G03")
def g03():
    G = GEO
    zero(EVOL[JR[0]] - (G["rss"] + (q - 1) * (G["rs"]**2 - 1) / JR[0]
                        + p * G["phs"] * G["rs"] / JPHI[0]), "r_t")
    zero(EVOL[JPHI[0]] - (G["phss"] + (p - 1) * (G["phs"]**2 - 1) / JPHI[0]
                          + q * G["rs"] * G["phs"] / JR[0]), "phi_t")
    F = JF[0][0]
    zero(Dt(Ds(F)) - Ds(Dt(F)) - G["lam0"] * Ds(F), "[d_t, d_s] = lam0 d_s")
    # 04-cap.tex:49: d_t r^2 = -2 lam_q r^2.
    zero(Dt(JR[0]**2) + 2 * G["lamq"] * JR[0]**2, "d_t r^2")


@item("G04")
def g04():
    G = GEO
    rs = G["rs"]
    lhs = Dt(rs)
    rhs = (Ds(Ds(rs)) + (p * G["phs"] / JPHI[0] + (q - 2) * rs / JR[0]) * Ds(rs)
           + ((q - 1) * (1 - rs**2) / JR[0]**2 - p * G["phs"]**2 / JPHI[0]**2) * rs)
    zero(lhs - rhs, "slope flow")


@item("G05")
def g05():
    z_ = GEO["rs"]**2
    ur, urr, ut = radial(sp.log(JPHI[0]))
    zero(ut - (z_ * urr + (q - 1 + z_) / JR[0] * ur - (p - 1) / JPHI[0]**2),
         "u sideways")


@item("G06")
def g06():
    vv = GEO["rs"]
    z_ = vv**2
    ur, _, _ = radial(sp.log(JPHI[0]))
    vr, vrr, vt = radial(vv)
    src = 0 if CONTROL == "drop-pv3" else -p * vv**3 * ur**2
    zero(vt - (z_ * vrr + (q - 1 - z_) / JR[0] * vr
               + (q - 1) * vv * (1 - vv**2) / JR[0]**2 + src), "v sideways")


@item("G07")
def g07():
    for pq in SAMPLES:
        coordinate_laplacian_check(*pq)
    G = GEO
    z_ = G["rs"]**2
    zero(laplacian(JR[0]) - (G["rss"] + q * G["rs"]**2 / JR[0]
                             + p * G["phs"] * G["rs"] / JPHI[0]), "Delta r")
    zero(Dt(JR[0]) - laplacian(JR[0]) + (q - 1 + z_) / JR[0], "r_t - Delta r")
    Qc = JQ[0][0]
    drift = (q + z_) if CONTROL == "q-plus-z" else (q - 1 + z_)
    zero(Dt(Qc) - laplacian(Qc)
         - (JQ[0][1] - z_ * JQ[2][0] - drift / JR[0] * JQ[1][0]),
         "operator D on F(r,t)")


@item("G08")
def g08():
    e = sp.log(JPHI[0]) - sp.log(JR[0])
    zero(Dt(e) - laplacian(e) - ((q - 1) / JR[0]**2 - (p - 1) / JPHI[0]**2),
         "ratio-heat")


@item("G09")
def g09():
    Y1, c1 = sp.symbols("Y1 c1", positive=True)
    g1 = Y1 * delta**(nu_of(k, d) / d)
    need(sp.simplify(sp.powsimp(delta**nu_of(k, d) * g1**(-d), force=True)
                     - Y1**(-d)) == 0, "delta^nu gamma1^-d")
    ur, _, _ = radial(sp.log(JPHI[0]))
    f = JR[0] * ur
    # d/dlog r of log(phi/r) = r * d/dr = r * Ds/r_s.
    e = sp.log(JPHI[0]) - sp.log(JR[0])
    zero(JR[0] * Ds(e) / GEO["rs"] - (f - 1), "d log(phi/r)/d log r")
    A, B, c = sp.symbols("A B c", positive=True)
    zero(A / B * sp.exp(c) - (A / B + A / B * (sp.exp(c) - 1)), "eps_1 formula")


@item("G10")
def g10():
    qq = sp.Symbol("q", positive=True)
    B2 = (qq - 1) / (qq + 1)          # p = 2, m - 1 = q + 1
    zero(1 - B2 - 2 / (qq + 1), "1 - B^2")
    rr, dl, A, B = sp.symbols("r delta A B", positive=True)
    Ut = sp.Function("Ut")
    gs = sp.Symbol("gamma", positive=True)
    u = sp.log(A / B * rr) + Ut(rr / sp.sqrt(dl))
    zero((rr * sp.diff(u, rr) - 1
          - (gs * sp.diff(Ut(gs), gs)).subs(gs, rr / sp.sqrt(dl))).doit(), "r u_r")
    pp_ = sp.Symbol("p", positive=True)
    A2 = (pp_ - 1) / (pp_ + qq - 1)
    Bb2 = (qq - 1) / (pp_ + qq - 1)
    U = sp.Symbol("U")
    phi2 = A2 / Bb2 * rr**2 * sp.exp(2 * U)
    zero(sp.simplify((pp_ - 1) * rr**2 / phi2 - (qq - 1) * sp.exp(-2 * U)),
         "(p-1) r^2 e^-2u")
    # |z-1| <= 3/q: 3/q - (1/q + 2/(q+1)) = 2/(q(q+1)) >= 0 and
    # 3/q - 2/(q+1) = (q+3)/(q(q+1)) >= 0.
    zero(3 / qq - (1 / qq + 2 / (qq + 1)) - 2 / (qq * (qq + 1)), "3/q bound 1")
    zero(3 / qq - 2 / (qq + 1) - (qq + 3) / (qq * (qq + 1)), "3/q bound 2")
    # e^(2/q) <= 1 + 4/q exactly for integer q >= 2: convexity on [0,1] gives
    # e^x <= 1 + (e-1)x, and e < 3; at q = 1, e^2 > 5.
    lower = sum(Fraction(1, sp.factorial(n)) for n in range(0, 10))
    upper = lower + Fraction(1, int(sp.factorial(9)) * 9)
    need(upper < 3, "e < 3")
    need(lower**2 > 5, "e^2 > 5 (q = 1 fails)")
    VALUES["q_min_exp_bound"] = 2
    # C_0 = 4: 3/q <= 4/q, 1 + 1/q <= 2, (q-1) e^(2/q) <= (q-1)(1 + 4/q).
    need(all(Fraction(3, n) <= Fraction(4, n) and 1 + Fraction(1, n) <= 2
             for n in range(1, 200)), "C_0 = 4")


@item("G11")
def g11():
    # Pulled-back metric: ds^2 = dr^2/z, r = sqrt(delta) gamma,
    # phi = (A/B) r e^Ut.
    gs, dl, A, B, Z, U = sp.symbols("gamma delta A B z U", positive=True)
    rr = sp.sqrt(dl) * gs
    zero(dl * (1 / Z) / dl - 1 / Z, "radial coefficient")
    zero(((A / B) * rr * sp.exp(U))**2 / dl - (A / B)**2 * gs**2 * sp.exp(2 * U),
         "S^p coefficient")
    zero(rr**2 / dl - gs**2, "S^q coefficient")
    # z = B^2, U = 0, s = gamma/B: d gamma^2/B^2 = ds^2, (A/B)^2 gamma^2 = A^2 s^2.
    s = sp.Symbol("s", positive=True)
    zero((A / B)**2 * (B * s)**2 - A**2 * s**2, "cone link A^2")
    zero((B * s)**2 - B**2 * s**2, "cone link B^2")
    # Ricci-flat for general p, q: put chi = 1, phi = A x, r = B x into the
    # jet eigenvalues (symbolic p, q), with A^2 = (p-1)/(m-1), B^2 = (q-1)/(m-1).
    Ac = sp.sqrt((p - 1) / (p + q - 1))
    Bc = sp.sqrt((q - 1) / (p + q - 1))
    sub = {JCHI[0]: 1, JPHI[0]: Ac * s, JPHI[1]: Ac, JR[0]: Bc * s, JR[1]: Bc}
    for fam in FAMILIES:
        for i in range(1 if fam is JCHI else 2, NJ):
            sub[fam[i]] = 0
    for key in ("lam0", "lamp", "lamq"):
        zero(sp.simplify(GEO[key].subs(sub, simultaneous=True)), f"cone {key}")
    for pq in ((2, 2), (2, 3), (3, 2), (2, 4)):
        cone_coordinate_check(*pq)


@item("G12")
def g12():
    G = GEO
    R = G["lam0"] + p * G["lamp"] + q * G["lamq"]
    ric2 = G["lam0"]**2 + p * G["lamp"]**2 + q * G["lamq"]**2
    zero(Dt(R) - laplacian(R) - 2 * ric2, "(d_t - Delta) R = 2|Ric|^2")


@item("K01")
def k01():
    for pq in SAMPLES:
        coordinate_norm_check(*pq)
    pp_, qq_ = sp.symbols("p q", positive=True)
    n = 1 + pp_ + qq_
    zero(n * (n - 1) / 2 - (pp_ + qq_ + pp_ * (pp_ - 1) / 2 + qq_ * (qq_ - 1) / 2
                            + pp_ * qq_), "plane count")


def radial_quantities():
    vv = GEO["rs"]
    z_ = vv**2
    ur, urr, _ = radial(sp.log(JPHI[0]))
    zr = Ds(z_) / vv
    f = JR[0] * ur
    fr = Ds(f) / vv
    return vv, z_, ur, urr, zr, f, fr


@item("K02")
def k02():
    vv, z_, ur, urr, zr, f, fr = radial_quantities()
    G = GEO
    R = G["lam0"] + p * G["lamp"] + q * G["lamq"]
    rr = JR[0]
    pred = (p * (p - 1) * (rr / JPHI[0])**2 + q * (q - 1) * (1 - z_)
            - p * z_ * ((p + 1) * f**2 + (2 * q - 2) * f + 2 * rr * fr)
            - (p * f + q) * rr * zr)
    zero(rr**2 * R - pred, "scalar-f")
    zero(G["phss"] / JPHI[0] - (z_ * (urr + ur**2) + zr * ur / 2), "phi_ss/phi")
    zero(G["rss"] - zr / 2, "r_ss")


@item("K03")
def k03():
    rho, Z, eps = sp.symbols("rho z epsilon", positive=True)
    pp_, qq_ = sp.symbols("p q", positive=True)
    mm = pp_ + qq_
    f = 1
    N = (pp_ * (pp_ - 1) / rho**2 + qq_ * (qq_ - 1) * (1 - Z)
         - pp_ * Z * ((pp_ + 1) * f**2 + (2 * qq_ - 2) * f))
    zero(N - (pp_ * (pp_ - 1) / rho**2 + qq_ * (qq_ - 1) - mm * (mm - 1) * Z),
         "f = 1 reduction")
    A2 = (pp_ - 1) / (mm - 1)
    B2 = (qq_ - 1) / (mm - 1)
    zero(N.subs({rho**2: A2 / B2, Z: B2}).subs(rho, sp.sqrt(A2 / B2)), "vanishing")
    # kappa: N(rho, z) <= N(A/B + eps, B^2) = -kappa with
    # kappa = p(p-1)(B^2/A^2 - 1/(A/B+eps)^2) > 0.
    AB = sp.Symbol("AB", positive=True)  # A/B
    rho0 = AB + eps
    Nfun = lambda rr, zz: (pp_ * (pp_ - 1) / rr**2 + qq_ * (qq_ - 1)
                           - mm * (mm - 1) * zz)
    zero(Nfun(rho0, B2).subs(AB, sp.sqrt(A2 / B2))
         - pp_ * (pp_ - 1) * (1 / rho0**2 - B2 / A2).subs(AB, sp.sqrt(A2 / B2)),
         "N at the gap")
    zero(1 / AB**2 - 1 / rho0**2 - eps * (2 * AB + eps) / (AB**2 * rho0**2),
         "kappa > 0 factorisation")
    F = sp.Symbol("f")
    zero(mm - (pp_ * F + qq_) - pp_ * (1 - F), "pf + q <= m")


@item("K04")
def k04():
    vv, z_, ur, urr, zr, f, fr = radial_quantities()
    w = 1 - vv
    wr, wrr, wt = radial(w)
    lhs = (wt - z_ * wrr - (q - 1 - z_) / JR[0] * wr
           + (q - 1) * vv * (1 + vv) / JR[0]**2 * w)
    zero(lhs - p * vv**3 * ur**2, "w-operator")
    zero(ur - GEO["phs"] / (JPHI[0] * vv), "u_r = phi_s/(phi v)")


@item("K05")
def k05():
    rr, tt, TT, s_, Z, V, qq = sp.symbols("r t T sigma z v q", positive=True)
    th = (TT - tt)**s_
    F = rr / th
    lhs = (sp.diff(F, tt) - Z * sp.diff(F, rr, 2) - (qq - 1 - Z) / rr * sp.diff(F, rr)
           + (qq - 1) * V * (1 + V) / rr**2 * F)
    rhs = s_ * rr / ((TT - tt) * th) + ((qq - 1) * (V * (1 + V) - 1) + Z) / (rr * th)
    need(sp.simplify(lhs - rhs) == 0, "operator on r/theta")


@item("K06")
def k06():
    qq = sp.Symbol("q", positive=True)
    B2 = (qq - 1) / (qq + 1)
    # B(1+B) > 1 <=> B > 1 - B^2 = 2/(q+1) <=> B^2 (q+1)^2 > 4 <=> q^2 > 5.
    zero(B2 * (qq + 1)**2 - 4 - (qq**2 - 5), "B^2(q+1)^2 - 4")
    zero(1 - B2 - 2 / (qq + 1), "1 - B^2")
    ok = [n for n in range(1, 100) if n * n > 5]
    need(ok == list(range(3, 100)), "q^2 > 5 range")
    VALUES["q_min_B_one_plus_B"] = ok[0]


@item("R01")
def r01():
    y, rho = sp.symbols("y rho")
    zeta, H, A_, B_, F_ = [sp.Function(n)(y, rho) for n in ("zeta", "H", "a", "b", "F")]
    V = zeta * H
    Hrho = A_ * sp.diff(H, y, 2) + B_ * sp.diff(H, y) + F_
    lhs = (sp.diff(zeta, rho) * H + zeta * Hrho) - sp.diff(V, y, 2)
    rhs = ((A_ - 1) * sp.diff(V, y, 2) + B_ * sp.diff(V, y) + zeta * F_
           + (sp.diff(zeta, rho) - A_ * sp.diff(zeta, y, 2) - B_ * sp.diff(zeta, y)) * H
           - 2 * A_ * sp.diff(zeta, y) * sp.diff(H, y))
    zero(sp.expand(lhs - rhs), "cutoff-heat")


@item("R02")
def r02():
    jj = sp.Symbol("j", integer=True, nonnegative=True)
    Rj = sp.Rational(7, 4) - 2**(-jj) / 4
    dj = sp.simplify(Rj.subs(jj, jj + 1) - Rj)
    need(sp.simplify(dj - 2**(-jj - 3)) == 0, "d_j = 2^(-j-3)")
    need(Rj.subs(jj, 0) == sp.Rational(3, 2), "R_0 = 3/2")
    total = sp.summation(sp.Rational(1, 16)**jj * dj**(-2), (jj, 0, sp.oo))
    total = sp.nsimplify(sp.simplify(total))
    need(total.is_Rational, "series not rational")
    # d_j^(-2) = 64 * 4^j, so the series is 64 * sum 4^(-j) = 64/(1 - 1/4).
    need(Fraction(int(total.p), int(total.q)) == 64 / (1 - Fraction(1, 4)),
         "series closed form")
    VALUES["heat_iteration_series"] = Fraction(int(total.p), int(total.q))


@item("R03")
def r03():
    qq, rc, rho, y, dc = sp.symbols("q r_c rho y delta_c", positive=True)
    hc = rc / sp.sqrt(qq)
    Rc2 = rc**2 + 2 * (qq - 1) * (-hc**2 * rho)     # t_c - t = -h_c^2 rho
    zero(Rc2 / rc**2 - (1 - 2 * (qq - 1) * rho / qq), "(R_c/r_c)^2")
    # rho in [-4, 0]: 1 <= 1 - 2(q-1)rho/q <= 1 + 8(q-1)/q = 9 - 8/q < 9.
    zero((1 - 2 * (qq - 1) * (-4) / qq) - (9 - 8 / qq), "endpoint")
    # r/r_c = R_c/r_c + y/sqrt(q); lower bound 1 - 2/sqrt(q) >= 1/2 iff q >= 16;
    # upper sqrt(9 - 8/q) + 2/sqrt(q) < 3 + 1/2 when q >= 16.
    ok = [n for n in range(1, 200) if 4 * 4 <= n]       # 2/sqrt(n) <= 1/2
    need(ok[0] == 16, "cylinder threshold")
    # q = 15 fails on the closed cylinder (y = -2, rho = 0): the criterion
    # 4^2 <= q is false, i.e. 1 - 2/sqrt(15) < 1/2.
    need(not (4 * 4 <= 15), "q = 15 counterexample")
    VALUES["q_min_cylinder"] = ok[0]
    # r^2 <= (7/2)^2 r_c^2 <= (49/4)(delta_c/64) = (49/256) delta_c < delta_c.
    need(Fraction(7, 2)**2 * Fraction(1, 64) == Fraction(49, 256), "49/256")
    need(Fraction(49, 256) < 1, "49/256 < 1")
    # earliest time t_c - 4 h_c^2 = t_c - 4 r_c^2/q >= t_c - delta_c/(16 q).
    zero(4 * hc**2 - 4 * rc**2 / qq, "4 h_c^2")
    zero(4 * (dc / 64) / qq - dc / (16 * qq), "delta_c/(16q)")


def Rc_and_derivative():
    rc, tc, tt, qq = sp.symbols("r_c t_c t q", positive=True)
    Rc = sp.sqrt(rc**2 + 2 * (qq - 1) * (tc - tt))
    dRc = sp.diff(Rc, tt)
    if CONTROL == "drift-sign":
        dRc = -dRc
    return rc, tc, tt, qq, Rc, dRc


@item("R04")
def r04():
    rc, tc, tt, qq, Rc, dRc = Rc_and_derivative()
    zero(sp.diff(Rc, tt) + (qq - 1) / Rc, "R_c' = -(q-1)/R_c")


@item("R05")
def r05():
    rc, tc, tt, qq, Rc, dRc = Rc_and_derivative()
    hc = rc / sp.sqrt(qq)
    rr, V, Vr, Vrr, Ur, P = sp.symbols("r v v_r v_rr u_r p", positive=True)
    Z = V**2
    vt = (Z * Vrr + (qq - 1 - Z) / rr * Vr + (qq - 1) * V * (1 - V**2) / rr**2
          - P * V**3 * Ur**2)
    # H(y, rho) = q (v(R_c(t) + h_c y, t) - 1), t = t_c + h_c^2 rho.
    H_rho = qq * hc**2 * (vt + Vr * dRc)
    H_y = qq * hc * Vr
    H_yy = qq * hc**2 * Vrr
    b = hc * ((qq - 1) * (1 / rr - 1 / Rc) - Z / rr)
    F = qq * hc**2 * ((qq - 1) * V * (1 - Z) / rr**2 - P * V**3 * Ur**2)
    zero(H_rho - (Z * H_yy + b * H_y + F), "H-coefficients")


@item("R06")
def r06():
    qq, V, rc, y, rr = sp.symbols("q v r_c y r", positive=True)
    Z = V**2
    zero(qq * (V - 1) - qq * (Z - 1) / (V + 1), "q(v-1)")
    rc_, tc, tt, qq2, Rc, dRc = Rc_and_derivative()
    hc = rc / sp.sqrt(qq)
    Rcs = sp.Symbol("R_c", positive=True)
    r_of = Rcs + hc * y
    zero(hc * (qq - 1) * (1 / r_of - 1 / Rcs) + (qq - 1) * hc**2 * y / (r_of * Rcs),
         "drift identity")
    zero(qq * hc**2 - rc**2, "q h_c^2 = r_c^2")
    # Bound on P_2 (q >= 16): |y| <= 2, r >= r_c/2, R_c >= r_c, so the drift
    # is at most (q-1)(r_c^2/q) * 2 / (r_c^2/2) = 4(q-1)/q < 4.
    zero((qq - 1) * (rc**2 / qq) * 2 / (rc / 2 * rc) - 4 * (qq - 1) / qq, "drift bound")


@item("R07")
def r07():
    qq, rc, Rcs, yy, tt = sp.symbols("q r_c R_c y t", positive=True)
    hc = rc / sp.sqrt(qq)
    vf = sp.Function("v")
    rr = sp.Symbol("r", positive=True)
    H = qq * (vf(Rcs + hc * yy, tt) - 1)
    Hy = sp.diff(H, yy)
    zr = sp.diff(vf(rr, tt)**2, rr).subs(rr, Rcs + hc * yy)
    need(sp.simplify((zr - 2 * vf(Rcs + hc * yy, tt) / (qq * hc) * Hy).doit()) == 0,
         "z_r = 2 v H_y/(q h_c)")


@item("R08")
def r08():
    vv, z_, ur, urr, zr, f, fr = radial_quantities()
    w = ur
    wr, wrr, wt = radial(w)
    rhs = (z_ * wrr + (zr + (q - 1 + z_) / JR[0]) * wr
           + (zr / JR[0] - (q - 1 + z_) / JR[0]**2 + 2 * (p - 1) / JPHI[0]**2) * w)
    zero(wt - rhs, "u_r equation")


@item("R09")
def r09():
    rc, tc, tt, qq, Rc, dRc = Rc_and_derivative()
    hc = rc / sp.sqrt(qq)
    rr, Z, Zr, Wr, Wrr, Ww, E2u, P = sp.symbols("r z z_r w_r w_rr w e2u p", positive=True)
    wt = (Z * Wrr + (Zr + (qq - 1 + Z) / rr) * Wr
          + (Zr / rr - (qq - 1 + Z) / rr**2 + 2 * (P - 1) * E2u) * Ww)
    W_rho = rc * hc**2 * (wt + Wr * dRc)
    W_y = rc * hc * Wr
    W_yy = rc * hc**2 * Wrr
    W = rc * Ww
    bW = hc * (qq - 1) * (1 / rr - 1 / Rc) + hc * (Zr + Z / rr)
    cW = hc**2 * (Zr / rr - (qq - 1 + Z) / rr**2 + 2 * (P - 1) * E2u)
    zero(W_rho - (Z * W_yy + bW * W_y + cW * W), "W equation")
    # W(y, rho) = r_c u_r(R_c(t) + h_c y, t): W_y = r_c h_c u_rr, and the
    # centre (y, rho) = (0, 0) is t = t_c, r = R_c(t_c) = r_c.
    zero(Rc.subs(tt, tc) - rc, "R_c(t_c) = r_c")
    yy = sp.Symbol("y")
    u_r = sp.Function("u_r")
    Wfun = rc * u_r(Rc + hc * yy, tt)
    Wy = sp.diff(Wfun, yy).subs(yy, 0).subs(tt, tc).doit()
    rs_ = sp.Symbol("rho_")
    target = rc * hc * sp.diff(u_r(rs_, tc), rs_).subs(rs_, rc)
    need(sp.simplify(Wy - target) == 0, "W_y(0,0) = r_c h_c u_rr(r_c, t_c)")


@item("R10")
def r10():
    al, be, ch = sp.symbols("alpha beta chi")
    h, hq, j, ell, mu = sp.symbols("h h_q j l mu")
    pp_, qq_ = sp.symbols("p q", positive=True)
    M = sp.Matrix([[0, sp.sqrt(pp_) * h, sp.sqrt(qq_) * hq],
                   [sp.sqrt(pp_) * h, (pp_ - 1) * j, sp.sqrt(pp_ * qq_) * mu],
                   [sp.sqrt(qq_) * hq, sp.sqrt(pp_ * qq_) * mu, (qq_ - 1) * ell]])
    X = sp.Matrix([al, sp.sqrt(pp_) * be, sp.sqrt(qq_) * ch])
    form = (2 * pp_ * h * al * be + 2 * qq_ * hq * al * ch + 2 * pp_ * qq_ * mu * be * ch
            + pp_ * (pp_ - 1) * j * be**2 + qq_ * (qq_ - 1) * ell * ch**2)
    zero(sp.expand((X.T * M * X)[0, 0] - form), "matrix form")
    zero(sp.expand((X.T * X)[0, 0] - (al**2 + pp_ * be**2 + qq_ * ch**2)), "norm")
    # Literal enumeration of ordered pairs for explicit (p, q).
    Kt = {("0", "p"): h, ("0", "q"): hq, ("p", "p"): j, ("q", "q"): ell, ("p", "q"): mu}
    for pp, qq in ((2, 3), (3, 4), (2, 10)):
        types = ["0"] + ["p"] * pp + ["q"] * qq
        D = {"0": al, "p": be, "q": ch}
        tot = sum(Kt[pair_type(types[i], types[jj])] * D[types[i]] * D[types[jj]]
                  for i in range(len(types)) for jj in range(len(types)) if i != jj)
        zero(sp.expand(tot - form.subs({pp_: pp, qq_: qq})), f"pairs ({pp},{qq})")


@item("R11")
def r11():
    vv, z_, ur, urr, zr, f, fr = radial_quantities()
    G = GEO
    zero(G["h"] - (-z_ * (urr + ur**2) - zr * ur / 2), "h")
    zero(G["hq"] + zr / (2 * JR[0]), "h_q")
    zero(G["mu"] + z_ * ur / JR[0], "mu")
    zero(G["j"] - (1 / JPHI[0]**2 - z_ * ur**2), "j")
    zero(G["ell"] - (1 - z_) / JR[0]**2, "l")


@item("R12")
def r12():
    vv, z_, ur, urr, zr, f, fr = radial_quantities()
    G = GEO
    rr = JR[0]
    zero(rr**2 * sp.sqrt(p) * G["h"]
         + sp.sqrt(p) * (z_ * (rr**2 * urr + (rr * ur)**2) + (rr * zr) * (rr * ur) / 2),
         "M12 r^2")
    zero(rr**2 * sp.sqrt(q) * G["hq"] + sp.sqrt(q) * (rr * zr) / 2, "M13 r^2")
    zero(rr**2 * sp.sqrt(p * q) * G["mu"] + sp.sqrt(p * q) * z_ * (rr * ur), "M23 r^2")
    zero(rr**2 * (p - 1) * G["j"] - (p - 1) * (rr**2 / JPHI[0]**2 - z_ * (rr * ur)**2),
         "M22 r^2")
    zero(rr**2 * (q - 1) * G["ell"] - (q - 1) * (1 - z_), "M33 r^2")
    # Diagonal upper bounds with p = 2: M22 <= (q-1)(1+C0/q) <= q-1+C0 and
    # M33 = (q-1)(1-z) <= (q-1)C0/q <= C0; differences are C0/q and C0/q.
    qq, C0 = sp.symbols("q C_0", positive=True)
    zero((qq - 1 + C0) - (qq - 1) * (1 + C0 / qq) - C0 / qq, "M22 bound")
    zero(C0 - (qq - 1) * C0 / qq - C0 / qq, "M33 bound")


def exponents(aa, kk, dd):
    LL = kk if CONTROL == "L-equals-k" else kk - 1
    ss = sigma_of(kk, dd)
    return LL, ss, aa - LL / ss


def a_value():
    return sp.Integer(2) if CONTROL == "a-equals-2" else sp.Rational(5, 2)


def d_between(qq, lo, hi):
    """Exact test of lo < d < hi for p = 2, m = q + 2 >= 9, lo, hi rational.

    d = (m-1-S)/2 with S = sqrt((m-1)(m-9)) >= 0.  d > lo iff m-1-2lo > S,
    d < hi iff m-1-2hi < S; each is decided by a sign test and squaring."""
    mm = qq + 2
    S2 = (mm - 1) * (mm - 9)
    if S2 < 0:
        return False
    x = Fraction(mm - 1) - 2 * Fraction(lo)
    gt = x > 0 and x * x > S2
    y = Fraction(mm - 1) - 2 * Fraction(hi)
    lt = y < 0 or y * y < S2
    return gt and lt


@item("B01")
def b01():
    aa = a_value()
    LL, ss, e = exponents(a, k, d)
    zero(e - (a - d + d / k), "e = a - d + d/k")
    # 06-barriers.tex:25 requires 2 < d < a; with a = 5/2 this is q >= 12 (C03).
    window = [n for n in range(7, 80) if d_between(n, 2, Fraction(aa.p, aa.q))]
    need(window == list(range(12, 80)), f"2 < d < a window {window[:3]}")
    # With 2 < d < a = 5/2 and even k >= 4:
    #   e = (a - d) + d/k > 0,
    #   1 - e = (1 - 1/k)(d - 2) + (3 - a - 2/k)   [3 - a - 2/k >= 0],
    #   nu - 1 = (k - 4) + (5/2 - d)/2 + 7/4,
    #   sigma - 1/2 = (2k - d)/(2d).
    LL, ss, e = exponents(aa, k, d)
    zero(e - ((aa - d) + d / k), "e > 0 decomposition")
    zero(1 - e - ((1 - 1 / k) * (d - 2) + (3 - aa - 2 / k)), "1 - e")
    need(3 - aa - sp.Rational(2, 4) >= 0, "3 - a - 2/k >= 0 at k = 4")
    zero(nu_of(k, d) - 1 - ((k - 4) + (sp.Rational(5, 2) - d) / 2 + sp.Rational(7, 4)),
         "nu - 1")
    zero(ss - sp.Rational(1, 2) - (2 * k - d) / (2 * d), "sigma - 1/2")
    # k = 2 fails: e = a - d/2 > 5/4 > 1 for d < 5/2.
    e2 = exponents(aa, 2, d)[2]
    zero(e2 - (aa - d / 2), "e at k = 2")
    VALUES["k_min_even_exponents"] = 4
    # Dimension margin at a = 5/2.
    C = sp.Symbol("C", positive=True)
    mfrak = (aa - 2) * (q - 1) - C * sp.sqrt(q) - 2 * aa**2 - 1
    zero(mfrak.subs(C, 0) - (q - 28) / 2, "m_frak at C = 0")
    ok = [n for n in range(1, 200) if mfrak.subs({C: 0, q: n}) > 0]
    need(ok == list(range(29, 200)), "margin C = 0")
    VALUES["q_min_margin_C0"] = ok[0]


def inner_barrier():
    rr, tt, TT, b0, s_, aa, LL, Z, qq = sp.symbols("r t T b_0 sigma a L z q",
                                                    positive=True)
    dl = TT - tt
    th = dl**s_
    D0 = rr**2 + b0 * th**2
    H = dl**LL * D0**(-aa / 2)
    return rr, tt, TT, b0, s_, aa, LL, Z, qq, dl, th, D0, H


@item("B02")
def b02():
    rr, tt, TT, b0, s_, aa, LL, Z, qq, dl, th, D0, H = inner_barrier()
    DH = heat_op(H, rr, tt, Z, qq) / H
    eq = (-LL / dl + aa * s_ * b0 * th**2 / (dl * D0)
          + (aa * (qq - 1) + 2 * aa * Z) / D0 - aa * (aa + 2) * Z * rr**2 / D0**2)
    need(sp.simplify(DH - eq) == 0, "inner barrier equality")
    low = -LL / dl + (aa * (qq - 1) - aa**2 * Z) / D0
    # eq - low = a sigma b0 theta^2/(delta D0) + a(a+2) z (D0 - r^2)/D0^2.
    nonneg_certificate(eq - low,
                       [(1, [aa, s_, b0, th**2, 1 / dl, 1 / D0]),
                        (1, [aa, aa + 2, Z, D0 - rr**2, 1 / D0**2])],
                       "inner barrier inequality")


@item("B03")
def b03():
    xi, b0, s_, LL, dl = sp.symbols("xi b_0 sigma L delta", positive=True)
    D0max = xi**2 * dl + b0 * dl**(2 * s_)
    need(sp.simplify(sp.powsimp(LL * D0max / dl - (LL * xi**2
                                                   + LL * b0 * dl**(2 * s_ - 1)),
                                force=True)) == 0, "L D0/delta")
    # xi <= 1/(2 sqrt L): L xi^2 <= 1/4.
    zero(LL * (1 / (2 * sp.sqrt(LL)))**2 - sp.Rational(1, 4), "L xi^2")


@item("B04")
def b04():
    aa = a_value()
    qq, C, b0, Cs, rr, th = sp.symbols("q C b_0 C_* r theta", positive=True)
    c = sp.Symbol("c", real=True)   # the reaction quotient may be negative
    # c r^2 <= 2(q-1) + C sqrt q and c theta^2 <= C_*: c D0 <= ... (b0 > 0).
    D0 = rr**2 + b0 * th**2
    zero(c * D0 - (c * rr**2 + b0 * c * th**2), "c D0")
    num = -1 + aa * (qq - 1) - 2 * aa**2 - 2 * (qq - 1) - C * sp.sqrt(qq) - b0 * Cs
    mfrak = (aa - 2) * (qq - 1) - C * sp.sqrt(qq) - 2 * aa**2 - 1
    zero(num - (mfrak - b0 * Cs), "numerator")
    # Lower bound -L/delta + (a(q-1) - a^2 z)/D0 - c >= num/D0 given
    # L/delta <= 1/D0, z <= 2, c D0 <= 2(q-1) + C sqrt q + b0 C_*:
    Ld, Z = sp.symbols("Ld z", positive=True)
    cD = sp.Symbol("cD", real=True)
    lhs = -Ld + (aa * (qq - 1) - aa**2 * Z) / D0 - cD / D0
    nonneg_certificate(lhs - num / D0,
                       [(1, [1 / D0 - Ld]), (1, [aa**2, 2 - Z, 1 / D0]),
                        (1, [2 * (qq - 1) + C * sp.sqrt(qq) + b0 * Cs - cD, 1 / D0])],
                       "strict-ricci-super")
    # The margin (06-barriers.tex:27) must be positive for some q even with
    # C = 0; this needs a > 2 (06-barriers.tex:13-14).
    need(any(mfrak.subs({qq: n, C: 0}) > 0 for n in range(1, 400)),
         "margin never positive")


@item("B05")
def b05():
    xi, b0, s_, dl, aa, LL = sp.symbols("xi b_0 sigma delta a L", positive=True)
    Hlat = dl**LL * (xi**2 * dl + b0 * dl**(2 * s_))**(-aa / 2)
    pred = dl**(LL - aa / 2) * (xi**2 + b0 * dl**(2 * s_ - 1))**(-aa / 2)
    need(sp.simplify(sp.powsimp(sp.expand_power_base(Hlat / pred, force=True),
                                force=True)) == 1, "lateral H")
    LLk, ss, e = exponents(a, k, d)
    zero(nu_of(k, d) - 1 - (LLk - a / 2) - (a - d) / 2, "lateral exponent")


@item("B06")
def b06():
    LL, ss, e = exponents(a, k, d)
    zero(LL / ss - (a - e), "delta^L = theta^(a-e)")
    # a - e = L/sigma > 0; for r >= theta: theta^(a-e) D0^(-a/2) <=
    # theta^(a-e) r^(-a) = (theta/r)^(a-e) r^(-e) <= r^(-e); for r <= theta:
    # D0 >= b0 theta^2 gives H <= b0^(-a/2) theta^(-e) <= b0^(-a/2) r^(-e).
    th, rr, b0 = sp.symbols("theta r b_0", positive=True)
    E = sp.Symbol("e", positive=True)
    need(sp.simplify(sp.powsimp(th**(a - E) * rr**(-a) - (th / rr)**(a - E) * rr**(-E),
                                force=True)) == 0, "r >= theta")
    need(sp.simplify(sp.powsimp(th**(a - E) * (b0 * th**2)**(-a / 2)
                                - b0**(-a / 2) * th**(-E), force=True)) == 0,
         "r <= theta")


@item("B07")
def b07():
    rr, tt, Z, qq, al = sp.symbols("r t z q alpha")
    zero(heat_op(rr**al, rr, tt, Z, qq) + al * (qq - 1 + al * Z) * rr**(al - 2),
         "power operator")
    E = sp.Symbol("e")
    l0 = 2 - 2 * E
    zero(heat_op(-rr**l0, rr, tt, Z, qq) - l0 * (qq - 1 + l0 * Z) * rr**(-2 * E),
         "D(-r^l0)")
    zero(heat_op(1 / rr, rr, tt, Z, qq) - (qq - 1 - Z) * rr**(-3), "D(1/r)")


@item("B08")
def b08():
    rr, tt, Z, qq, E, C1, C2, eps, KR = sp.symbols("r t z q e C_1 C_2 epsilon K_R",
                                                   positive=True)
    l0 = 2 - 2 * E
    S = C1 - C2 * rr**l0 + eps / rr
    DS = heat_op(S, rr, tt, Z, qq)
    nonneg_certificate(DS - 2 * KR**2 * rr**(-2 * E),
                       [(1, [C2 * l0 * (qq - 1) - 2 * KR**2, rr**(-2 * E)]),
                        (1, [C2, l0**2, Z, rr**(-2 * E)]),
                        (1, [eps, qq - 1 - Z, rr**(-3)])],
                       "D S_eps >= 2 K_R^2 r^(-2e)")
    ok = [n for n in range(1, 50) if 2 < n - 1]
    VALUES["q_min_z_le_2_lt_q_minus_1"] = ok[0]
    need(ok[0] == 4, "2 < q-1")


@item("B09")
def b09():
    rr, tt, TT, Z, qq, b1, D1, Gam = sp.symbols("r t T z q b_1 D_1 Gamma",
                                                positive=True)
    dl = TT - tt
    Ho = 1 - b1 * dl / rr**2
    DH = heat_op(Ho, rr, tt, Z, qq)
    zero(DH - b1 / rr**2 * (1 - (2 * (qq - 1) - 4 * Z) * dl / rr**2), "outer barrier")
    W = sp.Symbol("w", positive=True)   # w = delta/r^2 <= 1/Gamma^2
    # 1 - (2(q-1) - 4z) w - 1/2 = 2(q-1)(1/(4(q-1)) - w) + 4 z w  (w <= 1/(4(q-1)))
    nonneg_certificate(1 - (2 * (qq - 1) - 4 * Z) * W - sp.Rational(1, 2),
                       [(2, [qq - 1, 1 / (4 * (qq - 1)) - W]), (4, [Z, W])],
                       "D H_o >= b_1/(2 r^2)")
    Hw = 1 - b1 * W
    nonneg_certificate(Hw - sp.Rational(1, 2), [(1, [b1, 1 / (2 * b1) - W])],
                       "H_o >= 1/2")
    nonneg_certificate(1 - Hw, [(1, [b1, W])], "H_o <= 1")
    # b_1/2 - D_1 H_o = (b_1 - 2 D_1 - 1)/2 + 1/2 + D_1 (1 - H_o) > 0.
    nonneg_certificate(b1 / 2 - D1 * Hw - sp.Rational(1, 2),
                       [(sp.Rational(1, 2), [b1 - 2 * D1 - 1]), (1, [D1, b1, W])],
                       "b_1/2 > D_1 H_o")


@item("B10")
def b10():
    ph = sp.Symbol("phi", positive=True)
    zero((1 - 0**2) / ph**2 - 1 / ph**2, "j at phi_s = 0")
    zero(sigma_of(k, d) - k / d, "theta exponent")
    # 2k/d > 1 for k >= 4, d < 5/2: 2k - d >= 8 - 5/2 > 0.
    zero((2 * k - d) - ((2 * (k - 4)) + (sp.Rational(5, 2) - d) + sp.Rational(11, 2)),
         "2k - d")
    n_ = sp.Symbol("n", integer=True, positive=True)
    need(sp.simplify((n_ + 3) - 4 - (n_ - 1)) == 0, "dimension q + 3 = 4 + (q - 1)")


ITEMS = [c01, c02, c03, c04, c05, g01, g02, g03, g04, g05, g06, g07, g08, g09,
         g10, g11, g12, k01, k02, k03, k04, k05, k06, r01, r02, r03, r04, r05, r06,
         r07, r08, r09, r10, r11, r12, b01, b02, b03, b04, b05, b06, b07, b08,
         b09, b10]
VALUE_ORDER = ("q_min_real_d", "q_min_d_lt_5_2", "q_min_B_one_plus_B",
               "q_min_exp_bound", "q_min_z_le_2_lt_q_minus_1", "q_min_cylinder",
               "k_min_even_exponents", "q_min_margin_C0", "heat_iteration_series")


def canonical_lines():
    lines = ["family351 canonical summary v1", f"source_commit {SOURCE_COMMIT}"]
    for ident in ORDER:
        lines.append(f"{ident} {VERDICT.get(ident, 'unchecked')}")
    for name in VALUE_ORDER:
        val = VALUES.get(name, "missing")
        lines.append(f"value {name} {val}")
    lines.append("end")
    return lines


def main(argv=None):
    global CONTROL
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--negative-control", choices=CONTROLS)
    args = ap.parse_args(argv)
    CONTROL = args.negative_control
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
    for note in NOTES:
        print(f"# {note}")
    bad = [i for i in ORDER if VERDICT.get(i) != "holds"]
    missing = [n for n in VALUE_ORDER if n not in VALUES]
    pinned_ok = PINNED_SUMMARY_SHA256 == digest
    if bad or missing or not pinned_ok:
        if bad:
            print(f"# not holding: {' '.join(bad)}")
        if not pinned_ok:
            print("# summary hash differs from the pinned hash")
        print("RESULT: fails")
        return 1
    print("RESULT: holds")
    return 0


if __name__ == "__main__":
    sys.exit(main())

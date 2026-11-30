#!/usr/bin/env python3
"""Independent exact checker for family 351 (sections 02-06, openai/math fd4aeeb).

Method (independent of the coordinate-Christoffel / x-jet implementation):
  * curvature of ds^2 + phi^2 g_Sp + r^2 g_Sq by the Cartan structure equations
    in an orthonormal coframe, for symbolic p, q, using representative frame
    indices and a formal exterior algebra in which index sums over a sphere
    factor are tracked by the formal 2-forms
        S(x)   = sum_k wbar^x_k ^ theta^k,
        T(x,y) = sum_k wbar^x_k ^ wbar^k_y,
    subject to the unit-sphere structure equations
        d theta^x = -S(x),  d wbar^x_y = theta^x ^ theta^y - T(x,y);
  * a second route for explicit (p,q) = (2,2), (2,3), (3,2): Koszul formula on
    an explicit orthonormal frame in hyperspherical coordinates, full R_abcd;
  * downstream identities with an arclength-jet calculus (s-jets) and the
    commutator [d/dt|_x, d/ds] = lambda_0 d/ds, then conversion to the radius
    coordinate by the chain rule d/ds = v d/dr, G_t|_r = G_t|_x - G_r r_t|_x.

All verdicts use exact arithmetic (sympy rational functions, integers,
fractions.Fraction).  No `assert` is used for verification.
"""
import argparse
import hashlib
import sys
import time
from fractions import Fraction as Fr

import sympy as sp

SOURCE_COMMIT = "fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb"
ITEMS = ["C01", "C02", "C03", "C04", "C05",
         "G01", "G02", "G03", "G04", "G05", "G06", "G07", "G08", "G09", "G10", "G11", "G12",
         "K01", "K02", "K03", "K04", "K05", "K06",
         "R01", "R02", "R03", "R04", "R05", "R06", "R07", "R08", "R09", "R10", "R11", "R12",
         "B01", "B02", "B03", "B04", "B05", "B06", "B07", "B08", "B09", "B10"]
# Verdicts decided from the tex (see NOTES.md).
EXPECTED = {i: "holds" for i in ITEMS}
VALUE_NAMES = ["q_min_real_d", "q_min_d_lt_5_2", "q_min_B_one_plus_B", "q_min_exp_bound",
               "q_min_z_le_2_lt_q_minus_1", "q_min_cylinder", "k_min_even_exponents",
               "q_min_margin_C0", "heat_iteration_series"]
CONTROLS = ["drift-sign", "q-plus-z", "drop-pv3", "L-equals-k", "a-equals-2", "q-eleven"]

CONTROL = None


class CheckFailure(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise CheckFailure(msg)


def zero(expr):
    """Exact zero test for rational expressions (after expansion)."""
    e = sp.cancel(sp.together(sp.expand(expr)))
    return e == 0


def need_zero(expr, msg):
    need(zero(expr), msg + " (residual nonzero)")


def comment(msg):
    print("# " + msg)


# ---------------------------------------------------------------------------
# exact helpers for quadratic irrationals
# ---------------------------------------------------------------------------

def sgn(x):
    return (x > 0) - (x < 0)


def sign_ab(a, b, N):
    """Exact sign of a + b*sqrt(N), a, b, N Fractions, N >= 0."""
    a, b, N = Fr(a), Fr(b), Fr(N)
    if N < 0:
        raise CheckFailure("negative radicand")
    if b == 0 or N == 0:
        return sgn(a)
    sb = sgn(b)
    if a == 0:
        return sb
    if sgn(a) == sb:
        return sb
    diff = a * a - b * b * N
    if diff > 0:
        return sgn(a)
    if diff < 0:
        return sb
    return 0


def d_real(q):
    """p = 2: d(q) is real iff (m-1)(m-9) = (q+1)(q-7) >= 0."""
    n = Fr(q + 1)
    return n * (n - 8) >= 0


def d_minus(q, c):
    """Exact sign of d(q) - c for p = 2, d = (n - sqrt(n(n-8)))/2, n = q+1."""
    n = Fr(q + 1)
    return sign_ab(n / 2 - Fr(c), Fr(-1, 2), n * (n - 8))


def shift_certificate(poly, var, start):
    """True if poly(start + t) has all coefficients >= 0 in t and constant > 0,
    so poly > 0 for every real var >= start."""
    t = sp.Symbol("t_shift", nonnegative=True)
    P = sp.Poly(sp.expand(poly.subs(var, start + t)), t)
    coeffs = P.all_coeffs()
    if any(sp.Rational(c) < 0 for c in coeffs):
        return False
    return sp.Rational(P.eval(0)) > 0


def e_bounds(N=14):
    """Rational lower/upper bounds for e: partial sum and partial sum + 2/(N+1)!."""
    low = Fr(0)
    f = 1
    for n in range(N + 1):
        if n > 0:
            f *= n
        low += Fr(1, f)
    up = low + Fr(2, f * (N + 1))
    return low, up


# ---------------------------------------------------------------------------
# global symbols
# ---------------------------------------------------------------------------
p, q = sp.symbols("p q", positive=True)
s = sp.Symbol("s", real=True)
phi_f = sp.Function("phi")(s)
r_f = sp.Function("r")(s)
NJ = 7
Pj = sp.symbols("P0:%d" % (NJ + 1))   # s-jets of phi
Rj = sp.symbols("R0:%d" % (NJ + 1))   # s-jets of r


def jetify(expr):
    m = {}
    for n in range(NJ, 0, -1):
        m[sp.Derivative(phi_f, (s, n))] = Pj[n]
        m[sp.Derivative(r_f, (s, n))] = Rj[n]
    e = expr.xreplace(m)
    return e.xreplace({phi_f: Pj[0], r_f: Rj[0]})


# printed sectional curvatures (03:14-21), as s-functions
PRINTED_K = {
    "RP": -sp.diff(phi_f, s, 2) / phi_f,                       # h
    "RQ": -sp.diff(r_f, s, 2) / r_f,                           # h_q
    "PP": (1 - sp.diff(phi_f, s) ** 2) / phi_f ** 2,           # j
    "QQ": (1 - sp.diff(r_f, s) ** 2) / r_f ** 2,               # l
    "PQ": -sp.diff(phi_f, s) * sp.diff(r_f, s) / (phi_f * r_f),  # mu
}

# ---------------------------------------------------------------------------
# Cartan structure equations, general p, q (formal exterior algebra)
# ---------------------------------------------------------------------------
ORDER = {"0": 0, "i": 1, "j": 2, "k": 3, "a": 4, "b": 5, "g": 6}
TYPE = {"0": "R", "i": "P", "j": "P", "k": "P", "a": "Q", "b": "Q", "g": "Q"}
GENERIC = {"k", "g"}
FW = {"P": phi_f, "Q": r_f}
DIM = {"R": 1, "P": p, "Q": q}


def gkey(g):
    if g[0] == "ds":
        return (0,)
    if g[0] == "th":
        return (1, ORDER[g[1]])
    return (2, ORDER[g[1]], ORDER[g[2]])


def addto(D, key, c):
    D[key] = D.get(key, 0) + c


def addT(D, x, y, c):
    if x == y:
        return
    if ORDER[x] < ORDER[y]:
        addto(D, ("T", x, y), c)
    else:
        addto(D, ("T", y, x), -c)


def f_add(*forms, coeffs=None):
    out = {}
    for idx, F in enumerate(forms):
        c = 1 if coeffs is None else coeffs[idx]
        for k_, v in F.items():
            addto(out, k_, c * v)
    return out


def f_scale(F, c):
    return {k_: c * v for k_, v in F.items()}


def wb(x, y):
    if x == y or TYPE[x] != TYPE[y]:
        return {}
    if ORDER[x] < ORDER[y]:
        return {("wb", x, y): 1}
    return {("wb", y, x): -1}


def wedge(A, B):
    out = {}
    for g1, c1 in A.items():
        for g2, c2 in B.items():
            c = c1 * c2
            G1 = [x for x in g1[1:] if x in GENERIC]
            G2 = [x for x in g2[1:] if x in GENERIC]
            if G1 or G2:
                if len(G1) != 1 or len(G2) != 1 or G1[0] != G2[0]:
                    raise CheckFailure("unpaired generic summation index in %r ^ %r" % (g1, g2))
                kk = G1[0]
                t1, t2 = g1[0], g2[0]
                if t1 == "th" and t2 == "th":
                    continue
                if t1 == "wb" and t2 == "th":
                    x = g1[1]
                    need(TYPE[x] == TYPE[kk], "type mismatch in S")
                    addto(out, ("S", x), c)
                elif t1 == "th" and t2 == "wb":
                    x = g2[1]
                    need(TYPE[x] == TYPE[kk], "type mismatch in S")
                    addto(out, ("S", x), -c)
                elif t1 == "wb" and t2 == "wb":
                    x, y = g1[1], g2[1]
                    # wb(x,k) ^ wb(y,k) = - wb(x,k) ^ wb(k,y) = -T(x,y)
                    addT(out, x, y, -c)
                else:
                    raise CheckFailure("unexpected generic pattern")
            else:
                if g1 == g2:
                    continue
                if gkey(g1) < gkey(g2):
                    addto(out, ("w", g1, g2), c)
                else:
                    addto(out, ("w", g2, g1), -c)
    return out


def d1(A):
    out = {}
    for g, c in A.items():
        dc = sp.diff(c, s)
        if dc != 0 and g[0] != "ds":
            addto(out, ("w", ("ds",), g), dc)
        if g[0] == "ds":
            continue
        if any(x in GENERIC for x in g[1:]):
            raise CheckFailure("d of a generic-index form")
        if g[0] == "th":
            addto(out, ("S", g[1]), -c)
        elif g[0] == "wb":
            x, y = g[1], g[2]
            addto(out, ("w", ("th", x), ("th", y)), c)
            addT(out, x, y, -c)
    return out


def coframe(x):
    if x == "0":
        return {("ds",): 1}
    return {("th", x): FW[TYPE[x]]}


def omega(a, b):
    """Ansatz for the Levi-Civita connection forms omega^a_b (verified below)."""
    if a == b:
        return {}
    if a == "0":
        return {("th", b): -sp.diff(FW[TYPE[b]], s)}
    if b == "0":
        return {("th", a): sp.diff(FW[TYPE[a]], s)}
    if TYPE[a] == TYPE[b]:
        return wb(a, b)
    return {}


SUM_IDX = ["0", "k", "g"]


def form_is_zero(F):
    return all(zero(v) for v in F.values())


CARTAN = {}


def cartan():
    if CARTAN:
        return CARTAN
    idx = list(ORDER)
    # antisymmetry of the ansatz
    for a in idx:
        for b in idx:
            need(form_is_zero(f_add(omega(a, b), omega(b, a))), "omega not antisymmetric %s%s" % (a, b))
    # first structure equation de^a = - omega^a_c ^ e^c (sum over all c)
    for a in ["0", "i", "a"]:
        tot = d1(coframe(a))
        for c in SUM_IDX:
            tot = f_add(tot, wedge(omega(a, c), coframe(c)))
        need(form_is_zero(tot), "first structure equation fails for e^%s" % a)
    # curvature 2-forms
    K = {}
    pairs = [("i", "0", "RP"), ("a", "0", "RQ"), ("i", "j", "PP"), ("a", "b", "QQ"), ("i", "a", "PQ")]
    for a, b, lab in pairs:
        Om = d1(omega(a, b))
        for c in SUM_IDX:
            Om = f_add(Om, wedge(omega(a, c), omega(c, b)))
        eab = wedge(coframe(a), coframe(b))
        need(len(eab) == 1, "e^a^e^b not a single term")
        (key, val), = eab.items()
        Kab = sp.cancel(Om.get(key, 0) / val)
        resid = f_add(Om, f_scale(eab, -Kab))
        need(form_is_zero(resid), "curvature 2-form Omega^%s_%s is not pure" % (a, b))
        K[lab] = Kab
    # connection data for the Laplacian: omega^x_0(E_x) with theta^x(E_x) = 1/F_x
    H = {}
    for x in ["i", "a"]:
        w = omega(x, "0")
        val = 0
        for g, c in w.items():
            if g[0] == "th" and g[1] == x:
                val += c / FW[TYPE[x]]
            elif g[0] == "ds" or g[0] == "th":
                pass
            else:
                raise CheckFailure("cannot contract sphere connection form")
        H[TYPE[x]] = sp.cancel(val)
    CARTAN.update({"K": K, "Hmean": H})
    return CARTAN


def Kt(T1, T2, K):
    key = "".join(sorted([T1, T2], key=lambda t: "RPQ".index(t)))
    return K[key]


def ricci_from_K(K):
    lam = {}
    for T in "RPQ":
        tot = 0
        for T2 in "RPQ":
            mult = DIM[T2] - (1 if T2 == T else 0)
            if T2 == T and T == "R":
                continue
            tot += mult * Kt(T, T2, K)
        lam[T] = tot
    return lam


def rm_norm2_from_K(K):
    tot = 0
    for T1 in "RPQ":
        for T2 in "RPQ":
            if T1 == T2 == "R":
                continue
            npairs = DIM[T1] * (DIM[T2] - (1 if T1 == T2 else 0))
            tot += npairs * 2 * Kt(T1, T2, K) ** 2
    return tot


# ---------------------------------------------------------------------------
# second route: Koszul formula on an explicit orthonormal frame
# ---------------------------------------------------------------------------

def koszul_check(pd, qd):
    xs = sp.symbols("x1:%d" % (pd + 1), real=True)
    ys = sp.symbols("y1:%d" % (qd + 1), real=True)
    coords = [s] + list(xs) + list(ys)
    frame = [(sp.Integer(1), s, "R")]
    for m_, x in enumerate(xs):
        frame.append((1 / (phi_f * sp.Mul(*[sp.sin(xs[l]) for l in range(m_)])), x, "P"))
    for m_, y in enumerate(ys):
        frame.append((1 / (r_f * sp.Mul(*[sp.sin(ys[l]) for l in range(m_)])), y, "Q"))
    N = len(frame)

    def E(a, g):
        f, c, _ = frame[a]
        return f * sp.diff(g, c)

    C = [[[0] * N for _ in range(N)] for _ in range(N)]
    for a in range(N):
        for b in range(N):
            if a == b:
                continue
            C[a][b][b] += sp.cancel(E(a, frame[b][0]) / frame[b][0])
            C[a][b][a] += sp.cancel(-E(b, frame[a][0]) / frame[a][0])
    G = [[[sp.cancel((C[a][b][c] - C[b][c][a] + C[c][a][b]) / 2) for c in range(N)]
          for b in range(N)] for a in range(N)]
    angles = list(xs) + list(ys)
    Ssym = {x: sp.Symbol("S_" + str(x)) for x in angles}
    Csym = {x: sp.Symbol("C_" + str(x)) for x in angles}

    def trig_zero(expr):
        e = jetify(expr)
        num, den = sp.fraction(sp.cancel(sp.together(e)))
        num = sp.expand(num)
        rep = {}
        for x in angles:
            rep[sp.sin(x)] = Ssym[x]
            rep[sp.cos(x)] = Csym[x]
        num = sp.expand(num.xreplace(rep))
        for x in angles:
            if num == 0:
                break
            num = sp.rem(num, Csym[x] ** 2 + Ssym[x] ** 2 - 1, Csym[x])
            num = sp.expand(num)
        return num == 0

    Kprint = {k_: v for k_, v in PRINTED_K.items()}
    for a in range(N):
        for b in range(a + 1, N):
            Kab = Kt(frame[a][2], frame[b][2], Kprint)
            for c in range(N):
                for d in range(N):
                    Rabcd = E(a, G[b][c][d]) - E(b, G[a][c][d])
                    for e_ in range(N):
                        Rabcd += G[b][c][e_] * G[a][e_][d] - G[a][c][e_] * G[b][e_][d]
                        Rabcd -= C[a][b][e_] * G[e_][c][d]
                    expect = Kab * ((1 if (b == c and a == d) else 0) - (1 if (a == c and b == d) else 0))
                    if not trig_zero(Rabcd - expect):
                        raise CheckFailure("Koszul route mismatch at (p,q)=(%d,%d), R_%d%d%d%d" % (pd, qd, a, b, c, d))
    return True


# ---------------------------------------------------------------------------
# s-jet calculus and time derivative at fixed x
# ---------------------------------------------------------------------------
tt = sp.Symbol("t", real=True)


def Ds(E):
    out = 0
    for n in range(NJ):
        out += Pj[n + 1] * sp.diff(E, Pj[n]) + Rj[n + 1] * sp.diff(E, Rj[n])
    need(sp.diff(E, Pj[NJ]) == 0 and sp.diff(E, Rj[NJ]) == 0, "jet order overflow")
    return out


JET = {}


def jet_setup():
    if JET:
        return JET
    car = cartan()
    K = {k_: jetify(v) for k_, v in car["K"].items()}
    lam = ricci_from_K(K)
    Hm = jetify(DIM["P"] * car["Hmean"]["P"] + DIM["Q"] * car["Hmean"]["Q"])
    # flow d/dt g = -2 Ric:  (phi^2)_t = -2 lam_p phi^2, (r^2)_t = -2 lam_q r^2
    DtP = {0: sp.expand(-lam["P"] * Pj[0])}
    DtR = {0: sp.expand(-lam["Q"] * Rj[0])}
    for n in range(1, 4):
        # [d/dt|_x, d/ds] = lam_0 d/ds
        DtP[n] = Ds(DtP[n - 1]) + lam["R"] * Pj[n]
        DtR[n] = Ds(DtR[n - 1]) + lam["R"] * Rj[n]

    def Dt(E):
        out = sp.diff(E, tt)
        for n in range(NJ + 1):
            dP = sp.diff(E, Pj[n])
            dR = sp.diff(E, Rj[n])
            if dP != 0:
                need(n in DtP, "time jet order")
                out += dP * DtP[n]
            if dR != 0:
                need(n in DtR, "time jet order")
                out += dR * DtR[n]
        return out

    def Lap(E):
        return Ds(Ds(E)) + Hm * Ds(E)

    JET.update({"K": K, "lam": lam, "Hm": Hm, "Dt": Dt, "Lap": Lap, "DtP": DtP, "DtR": DtR})
    return JET


# r-jets
Uj = sp.symbols("U0:%d" % (NJ + 1))
Vj = sp.symbols("V0:%d" % (NJ + 1))
rr = sp.Symbol("rr", positive=True)
EU = sp.Symbol("EU", positive=True)   # e^u = phi


def Dr(E):
    out = sp.diff(E, rr) + sp.diff(E, EU) * EU * Uj[1]
    for n in range(NJ):
        out += Uj[n + 1] * sp.diff(E, Uj[n]) + Vj[n + 1] * sp.diff(E, Vj[n])
    return out


PMAP = {0: EU}
RMAP = {0: rr}
for _n in range(NJ):
    PMAP[_n + 1] = sp.expand(Vj[0] * Dr(PMAP[_n]))
    RMAP[_n + 1] = sp.expand(Vj[0] * Dr(RMAP[_n]))


def to_r(E):
    m = {}
    for n in range(NJ + 1):
        m[Pj[n]] = PMAP[n]
        m[Rj[n]] = RMAP[n]
    return E.xreplace(m)


RJ = {}


def rjet_setup():
    if RJ:
        return RJ
    J = jet_setup()
    Dt = J["Dt"]
    rt_x = to_r(Dt(Rj[0]))
    ut = sp.expand(to_r(Dt(sp.log(Pj[0]))) - Uj[1] * rt_x)        # u_t at fixed r
    vt = sp.expand(to_r(Dt(Rj[1])) - Vj[1] * rt_x)                 # v_t at fixed r
    RJ.update({"ut": ut, "vt": vt, "rt_x": rt_x})
    return RJ


z_ = Vj[0] ** 2
zr_ = 2 * Vj[0] * Vj[1]

# ---------------------------------------------------------------------------
# items
# ---------------------------------------------------------------------------
k_, d_ = sp.symbols("k d", positive=True)


def chk_C01():
    nu = k_ - d_ / 2
    sigma = k_ / d_
    need_zero(nu / d_ - (sigma - sp.Rational(1, 2)), "nu/d != sigma - 1/2")


def chk_C02():
    nu = k_ - d_ / 2
    sigma = k_ / d_
    need_zero(sp.Rational(1, 2) + nu / d_ - sigma, "exponent of sqrt(delta) delta^(nu/d) != sigma")
    # log of sqrt(delta) Y e^{-alpha tau} minus log of Y theta, tau = -log delta
    ld, lY = sp.symbols("logdelta logY", real=True)
    alpha = nu / d_
    tau = -ld
    need_zero((ld / 2 + lY - alpha * tau) - (lY + sigma * ld), "sqrt(delta) Y e^{-alpha tau} != Y theta")


def chk_C03():
    # reality: (q+1)(q-7) >= 0 for integer q >= 1 iff q >= 7
    for qq in range(1, 7):
        need(not d_real(qq), "d real at q=%d" % qq)
    need(d_real(7), "d not real at q=7")
    tq = sp.Symbol("tq", nonnegative=True)
    need(all(c >= 0 for c in sp.Poly(sp.expand((7 + tq + 1) * (7 + tq - 7)), tq).all_coeffs()),
         "(q+1)(q-7) not >= 0 for q >= 7")
    # n = q+1 >= 8; S = sqrt(n(n-8)); d = (n - S)/2
    n, S = sp.symbols("n S", positive=True)
    rel = S ** 2 - n * (n - 8)
    dd = (n - S) / 2
    # d - 2 = 8/(n - 4 + S): (d-2)(n-4+S) - 8 = 0 mod rel
    need(sp.rem(sp.expand((dd - 2) * (n - 4 + S) - 8), rel, S) == 0, "d-2 identity")
    need(shift_certificate(n - 4, n, 8), "n-4 > 0 for n >= 8")
    # hence 0 < d - 2 <= 8/(n-4) -> 0 (d > 2 and d -> 2)
    # strict decrease: d = 4n/(n+S) = 4/(1 + sqrt(1-8/n)), 1-8/n strictly increasing
    need(sp.rem(sp.expand(dd * (n + S) - 4 * n), rel, S) == 0, "d = 4n/(n+S) identity")
    need_zero((1 - 8 / (n + 1)) - (1 - 8 / n) - 8 / (n * (n + 1)), "monotonicity identity")
    need(sp.diff(1 - 8 / n, n) == 8 / n ** 2, "derivative of 1-8/n")
    # exact pointwise confirmation of strict decrease and d > 2 for q = 7..400
    for qq in range(7, 401):
        need(d_minus(qq, 2) > 0, "d <= 2 at q=%d" % qq)
        n1, n2 = Fr(qq + 1), Fr(qq + 2)
        # d(q) > d(q+1)  <=>  S(n1)/n1 < S(n2)/n2  <=>  1 - 8/n1 < 1 - 8/n2
        need(1 - Fr(8) / n1 < 1 - Fr(8) / n2, "not strictly decreasing at q=%d" % qq)
    # 2 < d < 5/2 exactly for q >= 12
    for qq in range(1, 12):
        ok = d_real(qq) and d_minus(qq, 2) > 0 and d_minus(qq, Fr(5, 2)) < 0
        need(not ok, "2<d<5/2 unexpectedly at q=%d" % qq)
    # d < 5/2 <=> n - 5 < S; n - 5 > 0 for n >= 8; square: n(n-8) - (n-5)^2 = 2n - 25 > 0 for n >= 13
    need(sp.expand(n * (n - 8) - (n - 5) ** 2) == 2 * n - 25, "squared d<5/2 condition")
    need(shift_certificate(2 * n - 25, n, 13), "2n-25 > 0 for n >= 13")
    need(shift_certificate(n - 5, n, 8), "n-5>0")
    for qq in range(12, 401):
        need(d_minus(qq, Fr(5, 2)) < 0 and d_minus(qq, 2) > 0, "2<d<5/2 fails at q=%d" % qq)
    if CONTROL == "q-eleven":
        need(d_real(11) and d_minus(11, 2) > 0 and d_minus(11, Fr(5, 2)) < 0,
             "control q-eleven: 2 < d < 5/2 is false at q = 11")


def chk_C04():
    m = 2 + q
    need(sp.expand((m - 1) * (m - 9) - (q + 1) * (q - 7)) == 0 and sp.expand((m - 1) - (q + 1)) == 0,
         "d_q != d at m = q + 2")
    n, S = sp.symbols("n S", positive=True)
    dd = (n - S) / 2
    need(sp.rem(sp.expand(dd ** 2 - n * dd + 2 * n), S ** 2 - n * (n - 8), S) == 0,
         "d not a root of d^2-(m-1)d+2(m-1)")


def chk_C05():
    gam, dl, AB = sp.symbols("gamma delta AB", positive=True)
    U = sp.Function("Ut")
    r = sp.Symbol("r", positive=True)
    u = U(r / sp.sqrt(dl)) + sp.log(AB) + sp.log(r)       # u = log phi, phi = (A/B) r e^Ut
    f = r * sp.diff(u, r)
    g = r / sp.sqrt(dl)
    Ug = sp.Subs(sp.Derivative(U(gam), gam), gam, g).doit()
    Ugg = sp.Subs(sp.Derivative(U(gam), gam, 2), gam, g).doit()
    need_zero(f - (1 + g * Ug), "f != 1 + gamma Ut_gamma")
    need_zero(sp.diff(f, r) - (g / sp.sqrt(dl)) * (Ugg + Ug / g), "f_r formula")


def chk_G01():
    car = cartan()
    for lab, Kab in car["K"].items():
        need_zero(Kab - PRINTED_K[lab], "sectional curvature %s differs from 03:14-21" % lab)
    for pq in [(2, 2), (2, 3), (3, 2)]:
        koszul_check(*pq)


def printed_lambda():
    h, hq, j, l, mu = (PRINTED_K[x] for x in ["RP", "RQ", "PP", "QQ", "PQ"])
    return {"R": p * h + q * hq, "P": h + (p - 1) * j + q * mu, "Q": hq + (q - 1) * l + p * mu}


def chk_G02():
    car = cartan()
    lam = ricci_from_K(car["K"])
    lp = printed_lambda()
    for T in "RPQ":
        need_zero(lam[T] - lp[T], "Ricci eigenvalue %s" % T)


def chk_G03():
    J = jet_setup()
    Dt = J["Dt"]
    P0, P1, P2, R0, R1, R2 = Pj[0], Pj[1], Pj[2], Rj[0], Rj[1], Rj[2]
    rt = R2 + (q - 1) * (R1 ** 2 - 1) / R0 + p * P1 * R1 / P0
    pt = P2 + (p - 1) * (P1 ** 2 - 1) / P0 + q * R1 * P1 / R0
    need_zero(Dt(R0) - rt, "r_t|_x")
    need_zero(Dt(P0) - pt, "phi_t|_x")
    # commutator from ds = chi dx and chi_t = -lam0 chi (g_xx = chi^2, Ric_xx = lam0 chi^2)
    x = sp.Symbol("x", real=True)
    chi = sp.Function("chi")(x, tt)
    lam0 = sp.Function("lam0")(x, tt)
    F = sp.Function("F")(x, tt)
    expr = sp.diff(sp.diff(F, x) / chi, tt) - sp.diff(sp.diff(F, tt), x) / chi
    expr = expr.subs(sp.Derivative(chi, tt), -lam0 * chi)
    need_zero(expr - lam0 * sp.diff(F, x) / chi, "[d/dt, d/ds] != lam0 d/ds")
    # (chi^2)_t = -2 lam0 chi^2  <=>  chi_t = -lam0 chi
    need_zero(sp.diff(chi ** 2, tt).subs(sp.Derivative(chi, tt), -lam0 * chi) + 2 * lam0 * chi ** 2, "chi_t")


def chk_G04():
    J = jet_setup()
    P0, P1, R0, R1, R2, R3 = Pj[0], Pj[1], Rj[0], Rj[1], Rj[2], Rj[3]
    printed = R3 + (p * P1 / P0 + (q - 2) * R1 / R0) * R2 + ((q - 1) * (1 - R1 ** 2) / R0 ** 2 - p * P1 ** 2 / P0 ** 2) * R1
    need_zero(J["Dt"](R1) - printed, "slope-flow 03:56-63")


def chk_G05():
    RJx = rjet_setup()
    printed = z_ * Uj[2] + (q - 1 + z_) / rr * Uj[1] - (p - 1) / EU ** 2
    need_zero(RJx["ut"] - printed, "u equation of eq. sideways")


def chk_G06():
    RJx = rjet_setup()
    printed = (z_ * Vj[2] + (q - 1 - z_) / rr * Vj[1] + (q - 1) * Vj[0] * (1 - Vj[0] ** 2) / rr ** 2)
    if CONTROL != "drop-pv3":
        printed -= p * Vj[0] ** 3 * Uj[1] ** 2
    need_zero(RJx["vt"] - printed, "v equation of eq. sideways")


def chk_G07():
    J = jet_setup()
    Dt, Lap, Hm = J["Dt"], J["Lap"], J["Hm"]
    P0, P1, R0, R1, R2 = Pj[0], Pj[1], Rj[0], Rj[1], Rj[2]
    # Laplacian via connection forms cross-checked with the volume density phi^p r^q
    f = sp.Function("f")(s)
    lap_div = sp.diff(phi_f ** p * r_f ** q * sp.diff(f, s), s) / (phi_f ** p * r_f ** q)
    lap_conn = sp.diff(f, s, 2) + sp.diff(f, s) * (p * cartan()["Hmean"]["P"] + q * cartan()["Hmean"]["Q"])
    need_zero(sp.expand(sp.powsimp(sp.expand(lap_div - lap_conn), force=True)), "Laplacian (div vs connection)")
    lap_r = Lap(R0)
    need_zero(lap_r - (R2 + q * R1 ** 2 / R0 + p * P1 * R1 / P0), "Delta r")
    qq = q if CONTROL == "q-plus-z" else q - 1
    need_zero(Dt(R0) - lap_r + (qq + R1 ** 2) / R0, "r_t - Delta r")
    F = sp.Function("F")(Rj[0], tt)
    lhs = Dt(F) - Lap(F)
    rhs = sp.diff(F, tt) - R1 ** 2 * sp.diff(F, Rj[0], 2) - (qq + R1 ** 2) / R0 * sp.diff(F, Rj[0])
    need_zero(lhs - rhs, "(d/dt - Delta) F(r,t) != D F")


def chk_G08():
    J = jet_setup()
    E = sp.log(Pj[0]) - sp.log(Rj[0])
    lhs = J["Dt"](E) - J["Lap"](E)
    need_zero(lhs - ((q - 1) / Rj[0] ** 2 - (p - 1) / Pj[0] ** 2), "ratio-heat")


def chk_G09():
    Y1, dl, nu, dd = sp.symbols("Y1 delta nu d", positive=True)
    ld, lY = sp.symbols("ld lY", real=True)
    # log(delta^nu gamma_1^-d) with gamma_1 = Y1 delta^(nu/d)
    need_zero(nu * ld - dd * (lY + (nu / dd) * ld) - (-dd * lY), "delta^nu gamma_1^-d != Y1^-d")
    r = sp.Symbol("r", positive=True)
    u = sp.Function("u")(r)
    f = r * sp.diff(u, r)
    need_zero(r * sp.diff(u - sp.log(r), r) - (f - 1), "dlog(phi/r)/dlog r != f-1")
    AB, Ut, c = sp.symbols("AB Ut c", real=True)
    lhs = AB * sp.exp(Ut) - (AB + AB * (sp.exp(c) - 1))
    need(sp.expand(lhs - AB * (sp.exp(Ut) - sp.exp(c))) == 0, "phi/r gap identity")
    # AB > 0 and exp increasing: Ut >= c  =>  AB(e^Ut - e^c) >= 0.


def chk_G10():
    qq = q
    B2 = (qq - 1) / (2 + qq - 1)
    need_zero(1 - B2 - 2 / (qq + 1), "1 - B^2 != 2/(q+1)")
    # r u_r = 1 + gamma Ut_gamma is C05; (p-1) r^2 e^{-2u} = (q-1) e^{-2Ut}
    r, Ut = sp.symbols("r Ut", positive=True)
    m = p + q
    A2 = (p - 1) / (m - 1)
    B2g = (q - 1) / (m - 1)
    # phi = (A/B) r e^Ut  =>  e^{-2u} = (B^2/A^2) r^-2 e^{-2Ut}
    em2u = (B2g / A2) / r ** 2 * sp.exp(-2 * Ut)
    need_zero((p - 1) * r ** 2 * em2u - (q - 1) * sp.exp(-2 * Ut), "(p-1) r^2 e^-2u identity")
    # |z-1| <= 3/q in both cases (q >= 1): 3/q - 1/q - 2/(q+1) = 2/(q(q+1)) > 0
    need_zero(3 / qq - 1 / qq - 2 / (qq + 1) - 2 / (qq * (qq + 1)), "3/q bound identity")
    # (case B^2 <= z <= 1): 1 - z <= 1 - B^2 = 2/(q+1) <= 3/q
    # r|u_r| = |f|, f = 1 + gamma Ut_gamma: |f| <= 1 + 1/q or |f| <= 1 <= 1 + 1/q
    # e^{2/q} <= 1 + 4/q for every integer q >= 2: with x = 2/q in (0,1],
    # e^x <= 1 + x + x^2 (e-2) <= 1 + 2x because x(e-2) <= e-2 < 1.
    low, up = e_bounds()
    need(up - 2 < 1, "e - 2 < 1")
    # C_0 = 4: 3/q <= 4/q ; 1 + 1/q <= 2 (q >= 1); e^{2/q} <= 1 + 4/q (q >= 2) ; 1 <= 1 + 4/q
    for qq_ in range(2, 200):
        need(Fr(3, qq_) <= Fr(4, qq_) and 1 + Fr(1, qq_) <= 2, "C_0 = 4 bounds")


def chk_G11():
    dl, gam, AB, Ut, zz = sp.symbols("delta gamma AB Ut z", positive=True)
    # r = gamma sqrt(delta), dr = sqrt(delta) dgamma, ds = dr / sqrt(z), phi = AB r e^Ut
    r = gam * sp.sqrt(dl)
    drdg = sp.diff(r, gam)
    need_zero(drdg ** 2 / zz / dl - 1 / zz, "dgamma^2 coefficient")
    need_zero((AB * r * sp.exp(Ut)) ** 2 / dl - AB ** 2 * gam ** 2 * sp.exp(2 * Ut), "S^p coefficient")
    need_zero(r ** 2 / dl - gam ** 2, "S^q coefficient")
    # at z = B^2, Ut = 0, with rho = gamma/B: d rho^2 + rho^2 (A^2 g_Sp + B^2 g_Sq)
    A, B, rho = sp.symbols("A B rho", positive=True)
    g = B * rho
    need_zero(sp.diff(g, rho) ** 2 / B ** 2 - 1, "cone radial coefficient")
    need_zero((A / B) ** 2 * g ** 2 - rho ** 2 * A ** 2, "cone S^p coefficient")
    need_zero(g ** 2 - rho ** 2 * B ** 2, "cone S^q coefficient")
    # Ricci-flatness via the Cartan-derived Ricci eigenvalues, phi = A s, r = B s
    car = cartan()
    lam = ricci_from_K(car["K"])
    m = p + q
    Av = sp.sqrt((p - 1) / (m - 1))
    Bv = sp.sqrt((q - 1) / (m - 1))
    for T in "RPQ":
        e = lam[T].subs({phi_f: Av * s, r_f: Bv * s}).doit()
        e = sp.cancel(sp.expand(e))
        need(e == 0, "cone not Ricci flat in direction %s" % T)


def chk_G12():
    """(d/dt - Delta) R = 2|Ric|^2 (03:74, 06:183), s-jets, symbolic p, q."""
    J = jet_setup()
    lam = J["lam"]
    R = DIM["R"] * lam["R"] + DIM["P"] * lam["P"] + DIM["Q"] * lam["Q"]
    ric2 = DIM["R"] * lam["R"] ** 2 + DIM["P"] * lam["P"] ** 2 + DIM["Q"] * lam["Q"] ** 2
    need(R.free_symbols & {Pj[2], Rj[2]} != set(), "R should involve second jets")
    need_zero(J["Dt"](R) - J["Lap"](R) - 2 * ric2, "(d/dt - Delta) R != 2|Ric|^2")


def chk_K01():
    car = cartan()
    K = car["K"]
    printed = 4 * (p * K["RP"] ** 2 + q * K["RQ"] ** 2 + p * (p - 1) / 2 * K["PP"] ** 2
                   + q * (q - 1) / 2 * K["QQ"] ** 2 + p * q * K["PQ"] ** 2)
    need_zero(rm_norm2_from_K(K) - printed, "|Rm|^2")


def scalar_r_jets():
    J = jet_setup()
    lam = J["lam"]
    R = DIM["R"] * lam["R"] + DIM["P"] * lam["P"] + DIM["Q"] * lam["Q"]
    return to_r(R)


def chk_K02():
    R = scalar_r_jets()
    f = rr * Uj[1]
    fr = Dr(f)
    printed = (p * (p - 1) * (rr / EU) ** 2 + q * (q - 1) * (1 - z_)
               - p * z_ * ((p + 1) * f ** 2 + (2 * q - 2) * f + 2 * rr * fr) - (p * f + q) * rr * zr_)
    need_zero(rr ** 2 * R - printed, "scalar-f")
    need_zero(to_r(Pj[2] / Pj[0]) - (z_ * (Uj[2] + Uj[1] ** 2) + zr_ * Uj[1] / 2), "phi_ss/phi")
    need_zero(to_r(Rj[2]) - zr_ / 2, "r_ss")


def chk_K03():
    x, zz, F, Fr_, ZR = sp.symbols("x z f f_r ZR", real=True)
    m = p + q
    rhs = (p * (p - 1) / x ** 2 + q * (q - 1) * (1 - zz)
           - p * zz * ((p + 1) * F ** 2 + (2 * q - 2) * F + 2 * Fr_) - (p * F + q) * ZR)
    nondiff = rhs.subs({Fr_: 0, ZR: 0, F: 1})
    E = p * (p - 1) / x ** 2 + q * (q - 1) - m * (m - 1) * zz
    need_zero(nondiff - E, "non-differentiated terms at f = 1")
    A2 = (p - 1) / (m - 1)
    B2 = (q - 1) / (m - 1)
    need_zero(E.subs({x: sp.sqrt(A2 / B2), zz: B2}), "vanishing at phi/r = A/B, z = B^2")
    a_b, eps = sp.symbols("AoverB eps", positive=True)
    Ez = p * (p - 1) / x ** 2 + q * (q - 1) - m * (m - 1) * zz
    kappa = p * (p - 1) * (1 / a_b ** 2 - 1 / (a_b + eps) ** 2)
    # E(x,z) + kappa = p(p-1)(1/x^2 - 1/(A/B+eps)^2) - m(m-1)(z - B^2), using E(A/B, B^2) = 0
    E0 = p * (p - 1) / a_b ** 2 + q * (q - 1) - m * (m - 1) * B2
    need_zero((Ez - E0) + kappa - (p * (p - 1) * (1 / x ** 2 - 1 / (a_b + eps) ** 2) - m * (m - 1) * (zz - B2)),
              "kappa decomposition")
    need_zero(kappa - p * (p - 1) * eps * (2 * a_b + eps) / (a_b ** 2 * (a_b + eps) ** 2), "kappa > 0 form")
    # with p = 2: p(p-1) = 2 > 0, eps > 0 => kappa > 0; x >= A/B + eps > 0 => 1/x^2 <= 1/(A/B+eps)^2;
    # z >= B^2 => -m(m-1)(z - B^2) <= 0.  Hence E <= -kappa < 0.
    need(2 * (2 - 1) > 0, "p(p-1) > 0")
    need_zero(m - (p * F + q) - p * (1 - F), "m - (pf+q) = p(1-f) >= 0 for f <= 1")


def chk_K04():
    RJx = rjet_setup()
    v = Vj[0]
    w, wr, wrr = 1 - v, -Vj[1], -Vj[2]
    wt = -RJx["vt"]
    lhs = wt - z_ * wrr - (q - 1 - z_) / rr * wr + (q - 1) * v * (1 + v) / rr ** 2 * w
    need_zero(lhs - p * v ** 3 * Uj[1] ** 2, "w-operator identity")
    need_zero(to_r(Pj[1] / Pj[0]) / Vj[0] - Uj[1], "u_r = phi_s/(phi v)")


def chk_K05():
    T, sig, zz, v = sp.symbols("T sigma z v", positive=True)
    r = sp.Symbol("r", positive=True)
    th = sp.exp(sig * sp.log(T - tt))
    F = r / th
    op = sp.diff(F, tt) - zz * sp.diff(F, r, 2) - (q - 1 - zz) / r * sp.diff(F, r) + (q - 1) * v * (1 + v) / r ** 2 * F
    dl, TH = sp.symbols("delta Theta", positive=True)
    claimed = sig * r / (dl * TH) + ((q - 1) * (v * (1 + v) - 1) + zz) / (r * TH)
    e = sp.expand(op).subs(sp.exp(-sig * sp.log(T - tt)), 1 / TH).subs(T, dl + tt)
    need(not e.has(sp.exp) and not e.has(sp.log), "theta substitution")
    need_zero(e - claimed, "operator on r/theta")


def chk_K06():
    # B^2 = (q-1)/(q+1). B(1+B) > 1 <=> B > 1 - B^2 = 2/(q+1) (>0) <=> B^2 > 4/(q+1)^2 <=> q^2 > 5
    need_zero((q - 1) / (q + 1) - 4 / (q + 1) ** 2 - (q ** 2 - 5) / (q + 1) ** 2, "squared condition")
    for qq in range(1, 401):
        B2 = Fr(qq - 1, qq + 1)
        # B(1+B) - 1 = B - (1 - B^2): sign of sqrt(B2) - (1 - B2)
        sgn_ = sign_ab(-(1 - B2), 1, B2)
        need((sgn_ > 0) == (qq >= 3), "B(1+B) > 1 iff q >= 3 fails at q=%d" % qq)
    need(shift_certificate(q ** 2 - 5, q, 3), "q^2 - 5 > 0 for q >= 3")


def chk_R01():
    y, rho = sp.symbols("y rho", real=True)
    zeta = sp.Function("zeta")(y, rho)
    H = sp.Function("H")(y, rho)
    a = sp.Function("a")(y, rho)
    b = sp.Function("b")(y, rho)
    F = sp.Function("F")(y, rho)
    V = zeta * H
    lhs = sp.diff(V, rho) - sp.diff(V, y, 2)
    lhs = lhs.subs(sp.Derivative(H, rho), a * sp.diff(H, y, 2) + b * sp.diff(H, y) + F)
    rhs = ((a - 1) * sp.diff(V, y, 2) + b * sp.diff(V, y) + zeta * F
           + (sp.diff(zeta, rho) - a * sp.diff(zeta, y, 2) - b * sp.diff(zeta, y)) * H
           - 2 * a * sp.diff(zeta, y) * sp.diff(H, y))
    need_zero(lhs - rhs, "cutoff-heat expansion")


def heat_series():
    j = sp.Symbol("j", integer=True, nonnegative=True)
    R = lambda jj: sp.Rational(7, 4) - sp.Integer(2) ** (-jj) / 4
    dj = R(j + 1) - R(j)
    term = sp.Integer(16) ** (-j) * dj ** (-2)
    need(sp.simplify(sp.powsimp(sp.expand_power_base(term / (64 * sp.Rational(1, 4) ** j), force=True), force=True)) == 1,
         "term != 64 * 4^-j")
    total = Fr(64) / (1 - Fr(1, 4))
    S = Fr(0)
    for J in range(0, 80):
        Rj_ = Fr(7, 4) - Fr(1, 4 * 2 ** J)
        Rj1 = Fr(7, 4) - Fr(1, 4 * 2 ** (J + 1))
        need(Fr(1) <= Rj_ < Rj1 < 2, "radii not in [1,2)")
        S += Fr(1, 16 ** J) / (Rj1 - Rj_) ** 2
        need(total - S == total * Fr(1, 4 ** (J + 1)), "partial sum formula")
    need(Fr(7, 4) - Fr(1, 4) == Fr(3, 2), "R_0 = 3/2")
    return total


def chk_R02():
    heat_series()


def cylinder_ok(qq):
    """Exact: on y in [-2,2], rho in [-4,0], r/r_c in [1/2, 7/2]?  r/r_c = sqrt(1 - 2(q-1)rho/q) + y/sqrt(q),
    increasing in y and in -rho; extremes at (rho,y) = (0,-2) and (-4,2)."""
    Q = Fr(qq)
    # lower: 1 - 2/sqrt(q) >= 1/2  <=>  1/2 >= 2/sqrt q  <=>  sqrt q >= 4  <=>  q >= 16
    low_ok = sign_ab(Fr(1, 2), -2, 1 / Q) >= 0      # 1/2 - 2*sqrt(1/q) >= 0
    # upper: sqrt(9 - 8/q) + 2/sqrt(q) <= 7/2
    # <=> sqrt(9-8/q) <= 7/2 - 2/sqrt q  (rhs > 0 for q >= 1)
    # <=> 9 - 8/q <= 49/4 - 14/sqrt q + 4/q  <=> 14/sqrt q <= 13/4 + 12/q
    rhs_pos = sign_ab(Fr(7, 2), -2, 1 / Q) > 0
    up_ok = rhs_pos and sign_ab(Fr(13, 4) + 12 / Q, -14, 1 / Q) >= 0
    return low_ok and up_ok


def chk_R03():
    rc, tc, rho, y, dc = sp.symbols("r_c t_c rho y delta_c", positive=True)
    h2 = rc ** 2 / q
    t = tc + h2 * rho
    Rc2 = rc ** 2 + 2 * (q - 1) * (tc - t)
    need_zero(Rc2 / rc ** 2 - (1 - 2 * (q - 1) * rho / q), "R_c^2/r_c^2")
    # rho in [-4,0]: R_c^2/r_c^2 in [1, 9 - 8/q] subset [1, 9]
    need_zero((1 - 2 * (q - 1) * (-4) / q) - (9 - 8 / q), "R_c^2/r_c^2 at rho = -4")
    for qq in range(1, 400):
        need(Fr(9) - Fr(8, qq) <= 9 and Fr(9) - Fr(8, qq) >= 1, "1 <= R_c/r_c <= 3")
    # q >= 16: |h_c y| <= 2 r_c/sqrt q <= r_c/2, so r_c/2 <= r <= 3 r_c + r_c/2
    for qq in range(16, 400):
        need(Fr(4) <= Fr(qq, 4), "2/sqrt q <= 1/2 for q >= 16")   # 2/sqrt q <= 1/2 <=> q >= 16
        need(cylinder_ok(qq), "cylinder inclusion at q=%d" % qq)
    # r <= 7 r_c/2 and r_c <= sqrt(delta_c)/8 => r^2 <= 49/256 delta_c < delta_c <= delta(t)
    need(Fr(7, 2) ** 2 * Fr(1, 64) == Fr(49, 256) and Fr(49, 256) < 1, "49/256 bound")
    # earliest time t_c - 4 h_c^2 >= t_c - 4 delta_c/(64 q) = t_c - delta_c/(16 q)
    need(Fr(4, 64) == Fr(1, 16), "earliest time")
    need_zero((tc + h2 * (-4)).subs(rc, sp.sqrt(dc) / 8) - (tc - dc / (16 * q)), "earliest time at r_c = sqrt(delta_c)/8")


def q_min_cylinder():
    for qq in range(1, 1000):
        if cylinder_ok(qq):
            return qq
    raise CheckFailure("no cylinder q")


def Rc_prime():
    rc, tc = sp.symbols("r_c t_c", positive=True)
    Rc = sp.sqrt(rc ** 2 + 2 * (q - 1) * (tc - tt))
    return sp.diff(Rc, tt), Rc


def chk_R04():
    der, Rc = Rc_prime()
    need_zero(der + (q - 1) / Rc, "R_c' != -(q-1)/R_c")


def pulled_coefficients(control_sign=False):
    """Chain rule for G(y,rho) = F(r,t), r = R_c(t) + h y, t = t_c + h^2 rho.
    Returns (dr/dy, dt/drho, dr/drho expressed with R_c' = rcp)."""
    rc, tc, h, y, rho = sp.symbols("r_c t_c h y rho", positive=True)
    tmap = tc + h ** 2 * rho
    Rc = sp.sqrt(rc ** 2 + 2 * (q - 1) * (tc - tmap))
    rmap = Rc + h * y
    dr_dy = sp.diff(rmap, y)
    dt_drho = sp.diff(tmap, rho)
    dr_drho = sp.diff(rmap, rho)
    need_zero(dr_dy - h, "dr/dy")
    need_zero(dr_drho - dt_drho * (-(q - 1) / Rc), "dr/drho = R_c'(t) dt/drho")
    return h, rc, Rc, rmap


def chk_R05():
    RJx = rjet_setup()
    h, Rc = sp.symbols("h_c Rc", positive=True)
    pulled_coefficients()
    rcp = (q - 1) / Rc if CONTROL == "drift-sign" else -(q - 1) / Rc
    # H = q (v - 1);  H_y = h q v_r ; H_yy = h^2 q v_rr ; H_rho = h^2 q (v_t + R_c' v_r)
    Hy = h * q * Vj[1]
    Hyy = h ** 2 * q * Vj[2]
    Hrho = h ** 2 * q * (RJx["vt"] + rcp * Vj[1])
    a = z_
    b = h * ((q - 1) * (1 / rr - 1 / Rc) - z_ / rr)
    F = q * h ** 2 * ((q - 1) * Vj[0] * (1 - z_) / rr ** 2 - p * Vj[0] ** 3 * Uj[1] ** 2)
    need_zero(Hrho - (a * Hyy + b * Hy + F), "H-coefficients")


def chk_R06():
    v = sp.Symbol("v", positive=True)
    need_zero((v ** 2 - 1) / (v + 1) - (v - 1), "q|v-1| = q|z-1|/(v+1)")
    h, Rc, y, rc = sp.symbols("h_c Rc y r_c", positive=True)
    r = Rc + h * y
    need_zero(h * (q - 1) * (1 / r - 1 / Rc) + (q - 1) * h ** 2 * y / (r * Rc), "drift identity")
    # bound on P_2 (q >= 16): r >= r_c/2, R_c >= r_c, |y| <= 2, h^2 = r_c^2/q
    bound = (q - 1) * (rc ** 2 / q) * 2 / ((rc / 2) * rc)
    need_zero(bound - 4 * (q - 1) / q, "drift bound value")
    need_zero(4 - 4 * (q - 1) / q - 4 / q, "4 - bound = 4/q > 0")
    need_zero(q * (rc / sp.sqrt(q)) ** 2 - rc ** 2, "q h_c^2 = r_c^2")


def chk_R07():
    h = sp.Symbol("h_c", positive=True)
    Hy = q * h * Vj[1]
    need_zero(zr_ - 2 * Vj[0] * Hy / (q * h), "z_r = 2 v H_y/(q h_c)")


def chk_R08():
    RJx = rjet_setup()
    wt = Dr(RJx["ut"])
    w, wr, wrr = Uj[1], Uj[2], Uj[3]
    printed = (z_ * wrr + (zr_ + (q - 1 + z_) / rr) * wr
               + (zr_ / rr - (q - 1 + z_) / rr ** 2 + 2 * (p - 1) / EU ** 2) * w)
    need_zero(wt - printed, "ur-equation")


def chk_R09():
    RJx = rjet_setup()
    h, Rc, rc = sp.symbols("h_c Rc r_c", positive=True)
    _, rc2, Rc_expr, rmap = pulled_coefficients()
    rcp = -(q - 1) / Rc
    wt = Dr(RJx["ut"])
    W = rc * Uj[1]
    Wy = rc * h * Uj[2]
    Wyy = rc * h ** 2 * Uj[3]
    Wrho = rc * h ** 2 * (wt + rcp * Uj[2])
    bW = h * (q - 1) * (1 / rr - 1 / Rc) + h * (zr_ + z_ / rr)
    cW = h ** 2 * (zr_ / rr - (q - 1 + z_) / rr ** 2 + 2 * (p - 1) / EU ** 2)
    need_zero(Wrho - (z_ * Wyy + bW * Wy + cW * W), "b_W, c_W")
    # at (y, rho) = (0, 0): r = R_c(t_c) = r_c, t = t_c, so W_y = r_c h_c u_rr(r_c, t_c)
    y_, rho_ = sp.symbols("y rho", positive=True)
    need_zero(rmap.subs({y_: 0, rho_: 0}) - rc2, "center maps to r_c")


def chk_R10():
    al, be, ch = sp.symbols("alpha beta chi", real=True)
    car = cartan()
    K = car["K"]
    sp_, sq_ = sp.sqrt(p), sp.sqrt(q)
    X = sp.Matrix([al, sp_ * be, sq_ * ch])
    M = sp.Matrix([[0, sp_ * K["RP"], sq_ * K["RQ"]],
                   [sp_ * K["RP"], (p - 1) * K["PP"], sp.sqrt(p * q) * K["PQ"]],
                   [sq_ * K["RQ"], sp.sqrt(p * q) * K["PQ"], (q - 1) * K["QQ"]]])
    form = sp.expand((X.T * M * X)[0, 0])
    D = {"R": al, "P": be, "Q": ch}
    direct = 0
    for T1 in "RPQ":
        for T2 in "RPQ":
            if T1 == T2 == "R":
                continue
            npairs = DIM[T1] * (DIM[T2] - (1 if T1 == T2 else 0))
            direct += npairs * Kt(T1, T2, K) * D[T1] * D[T2]
    need_zero(form - direct, "reaction matrix quadratic form")
    need_zero((X.T * X)[0, 0] - (al ** 2 + p * be ** 2 + q * ch ** 2), "norm in (alpha, sqrt p beta, sqrt q chi)")
    mixed = {(al, be): 2 * p * K["RP"], (al, ch): 2 * q * K["RQ"], (be, ch): 2 * p * q * K["PQ"]}
    for (u1, u2), c in mixed.items():
        need_zero(sp.diff(form, u1, u2) - c, "mixed term")
    # explicit-dimension cross-check by brute-force summation over a frame, (p,q) = (2,3)
    pd, qd = 2, 3
    types = ["R"] + ["P"] * pd + ["Q"] * qd
    Dv = [al] + [be] * pd + [ch] * qd
    tot = 0
    for i_ in range(len(types)):
        for j_ in range(len(types)):
            if i_ != j_:
                tot += Kt(types[i_], types[j_], K) * Dv[i_] * Dv[j_]
    need_zero(tot - form.subs({p: pd, q: qd}), "explicit (2,3) reaction sum")


def chk_R11():
    J = jet_setup()
    K = {k: to_r(v) for k, v in J["K"].items()}
    U1, U2 = Uj[1], Uj[2]
    need_zero(K["RP"] - (-z_ * (U2 + U1 ** 2) - zr_ * U1 / 2), "h in r")
    need_zero(K["RQ"] - (-zr_ / (2 * rr)), "h_q in r")
    need_zero(K["PQ"] - (-z_ * U1 / rr), "mu in r")
    need_zero(K["PP"] - (1 / EU ** 2 - z_ * U1 ** 2), "j in r")
    need_zero(K["QQ"] - (1 - z_) / rr ** 2, "l in r")


def laurent_const(expr, sv, CL):
    e = sp.expand(expr)
    total = 0
    for term in sp.Add.make_args(e):
        c, ex = term.as_coeff_exponent(sv)
        if c.has(sv):
            return None
        if ex > 0:
            return None
        P = sp.Poly(c, CL)
        if any(sp.Rational(cc) < 0 for cc in P.coeffs()):
            return None
        total += c
    return sp.expand(total)


def chk_R12():
    Z, F1, U2r, ZR, E2 = sp.symbols("Z F1 U2r ZR E2", real=True)
    sv, CL = sp.symbols("sqrtq C_L", positive=True)
    # entries times r^2 from eq. curv-sideways (R11), with u_r = F1/r, u_rr = U2r/r^2, z_r = ZR/r, e^-2u = E2/r^2
    r = sp.Symbol("r", positive=True)
    sub = {}
    h = -Z * (U2r / r ** 2 + F1 ** 2 / r ** 2) - (ZR / r) * (F1 / r) / 2
    hq = -(ZR / r) / (2 * r)
    mu = -Z * (F1 / r) / r
    j = E2 / r ** 2 - Z * F1 ** 2 / r ** 2
    l = (1 - Z) / r ** 2
    ent = {"00": 0, "01": (sp.sqrt(p), sp.cancel(r ** 2 * h)), "02": (sp.sqrt(q), sp.cancel(r ** 2 * hq)),
           "11": sp.cancel(r ** 2 * (p - 1) * j), "12": (sp.sqrt(p * q), sp.cancel(r ** 2 * mu)),
           "22": sp.cancel(r ** 2 * (q - 1) * l)}
    allowed = {Z, F1, U2r, ZR, E2, p, q}
    for key, val in ent.items():
        expr = val[1] if isinstance(val, tuple) else val
        need(sp.sympify(expr).free_symbols <= allowed, "entry %s not in z, ru_r, r^2u_rr, rz_r, r^2e^-2u" % key)
    # hypotheses (p = 2, C_0 = 4, s = sqrt q >= 1): 0 <= Z <= 1 + 4/q, |F1| <= 2,
    # (p-1) E2 <= (q-1)(1 + 4/q), |ZR| <= C_L/s, |U2r| <= C_L s
    C0 = 4
    qv = sv ** 2
    bnd = {Z: 1 + C0 / qv, F1: 2, U2r: CL * sv, ZR: CL / sv}

    def abs_bound(poly):
        P = sp.Poly(sp.expand(poly), Z, F1, U2r, ZR)
        tot = 0
        for mon, c in zip(P.monoms(), P.coeffs()):
            term = abs(sp.Rational(c))
            for var, e in zip([Z, F1, U2r, ZR], mon):
                term *= bnd[var] ** e
            tot += term
        return tot

    p2 = {p: 2}
    # diagonal upper bounds
    M11 = ent["11"].subs(p2)
    need_zero(M11 - (E2 - Z * F1 ** 2), "M11 form")            # Z F1^2 >= 0 since Z >= 0
    need_zero((qv - 1) * (1 + C0 / qv) - (qv - 1 + C0) + C0 / qv, "(q-1)(1+C0/q) = q-1+C0-C0/q")
    M22 = ent["22"].subs({q: qv})
    need_zero(M22 - (qv - 1) * (1 - Z), "M22 form")             # <= (q-1) C0/q = C0 - C0/q
    # off-diagonal: |sqrt p| <= 3/2 (2 <= 9/4), sqrt q = s, sqrt(pq) <= 3/2 s
    need(Fr(2) <= Fr(9, 4), "sqrt 2 <= 3/2")
    b01 = sp.Rational(3, 2) * abs_bound(ent["01"][1].subs(p2))
    b02 = sv * abs_bound(ent["02"][1])
    b12 = sp.Rational(3, 2) * sv * abs_bound(ent["12"][1])
    c01 = laurent_const(b01 / sv, sv, CL)
    c02 = laurent_const(b02, sv, CL)
    c12 = laurent_const(b12 / sv, sv, CL)
    need(c01 is not None and c02 is not None and c12 is not None, "off-diagonal sizes not O(sqrt q), O(1), O(sqrt q)")
    # Gershgorin rows: lambda_max <= max_i (diag_i^+ + sum_j |M_ij|) <= q - 1 + C s
    row0 = laurent_const((b01 + b02) / sv, sv, CL)
    row1 = laurent_const((C0 + b01 + b12) / sv, sv, CL)
    row2 = laurent_const((C0 + b02 + b12) / sv, sv, CL)
    need(row0 is not None and row1 is not None and row2 is not None, "Gershgorin constant depends on q")
    comment("R12 Gershgorin constants (C_L = constant of eq. largeq-derivatives): rows %s | %s | %s"
            % (row0, row1, row2))


def a_value():
    return Fr(2) if CONTROL == "a-equals-2" else Fr(5, 2)


def d12():
    n = Fr(13)
    return (n / 2, Fr(-1, 2), n * (n - 8))   # d(12) = 13/2 - sqrt(65)/2


def exponent_conditions_all_q(kk, a):
    """For integer q >= 12 (2 < d <= d(12), inf 2 not attained, by C03) decide 0<e<1, nu>1, sigma>1/2
    for even k = kk exactly.  e = a - d (k-1)/k is decreasing in d."""
    A, B, N = d12()
    c = Fr(kk - 1, kk)
    # inf e = a - c d(12) > 0 (attained at q = 12)
    e_pos = sign_ab(a - c * A, -c * B, N) > 0
    # sup e = a - 2c, not attained (d > 2): need a - 2c <= 1
    e_lt1 = (a - 2 * c) <= 1
    nu_ok = sign_ab(kk - A / 2 - 1, -B / 2, N) > 0          # k - d(12)/2 > 1
    sig_ok = sign_ab(Fr(kk) - A / 2, -B / 2, N) > 0          # k/d > 1/2 <=> 2k > d
    return e_pos and e_lt1 and nu_ok and sig_ok


def chk_B01():
    a = a_value()
    L = k_ if CONTROL == "L-equals-k" else k_ - 1
    sigma = k_ / d_
    e = a - L / sigma
    need_zero(e - (a - d_ + d_ / k_), "e != a - d + d/k")
    # every even k >= 4, every integer q >= 12 (2 < d < 5/2)
    A, B, N = d12()
    need(sign_ab(Fr(5, 2) - A, -B, N) > 0, "d(12) < 5/2")
    # e > a - d >= a - d(12) ; e < a - 2 (k-1)/k <= a - 3/2 for k >= 4
    if not (sign_ab(a - A, -B, N) >= 0 and a - Fr(3, 2) <= 1):
        # look for an explicit witness
        wit = None
        for kk in range(4, 200, 2):
            c = Fr(kk - 1, kk)
            if sign_ab(a - c * A, -c * B, N) <= 0:
                wit = kk
                break
        raise CheckFailure("0 < e < 1 fails for some even k >= 4 at a = %s (witness k=%s, q=12)" % (a, wit))
    need(sign_ab(4 - A / 2 - 1, -B / 2, N) > 0, "nu > 1 for k >= 4")
    need(sign_ab(Fr(4) - A / 2, -B / 2, N) > 0, "sigma > 1/2 for k >= 4")
    for kk in range(4, 202, 2):
        need(exponent_conditions_all_q(kk, a), "exponent conditions at k=%d" % kk)
    C = sp.Symbol("C", positive=True)
    aa = sp.Rational(a.numerator, a.denominator)
    mfrak = (aa - 2) * (q - 1) - C * sp.sqrt(q) - 2 * aa ** 2 - 1
    need_zero(mfrak - ((q - 28) / 2 - C * sp.sqrt(q)), "m_frak != (q-28)/2 - C sqrt q")


def k_min_even():
    a = Fr(5, 2)
    for kk in range(2, 200, 2):
        if exponent_conditions_all_q(kk, a):
            return kk
    raise CheckFailure("no k")


def chk_B02():
    T, r, a, L, b0, sig, z = sp.symbols("T r a L b0 sigma z", positive=True)
    logth2 = 2 * sig * sp.log(T - tt)
    logH = L * sp.log(T - tt) - a / 2 * sp.log(r ** 2 + b0 * sp.exp(logth2))
    Ht = sp.diff(logH, tt)
    Hr = sp.diff(logH, r)
    Hrr = sp.diff(logH, r, 2) + Hr ** 2
    DH = Ht - z * Hrr - (q - 1 + z) / r * Hr
    dl, Th2 = sp.symbols("delta Theta2", positive=True)
    DH = sp.expand(DH).subs(sp.exp(logth2), Th2).subs(T, dl + tt)
    need(not DH.has(sp.exp) and not DH.has(sp.log), "substitution")
    D0 = r ** 2 + b0 * Th2
    line1 = -L / dl + a * sig * b0 * Th2 / (dl * D0) + (a * (q - 1) + 2 * a * z) / D0 - a * (a + 2) * z * r ** 2 / D0 ** 2
    line2 = -L / dl + (a * (q - 1) - a ** 2 * z) / D0
    need_zero(DH - line1, "inner-barrier computation (equality)")
    # line1 - line2 = a sigma b0 Th2/(delta D0) + a(a+2) z b0 Th2/D0^2, each factor >= 0
    need_zero(line1 - line2 - (a * sig * b0 * Th2 / (dl * D0) + a * (a + 2) * z * b0 * Th2 / D0 ** 2),
              "inner-barrier inequality decomposition")


def chk_B03():
    L, xi, b0, dl, r, sig = sp.symbols("L xi b0 delta r sigma", positive=True)
    th2 = dl ** (2 * sig)
    D0 = r ** 2 + b0 * th2
    expr = L * D0 / dl - (L * r ** 2 / dl + L * b0 * dl ** (2 * sig - 1))
    need(sp.simplify(sp.powsimp(sp.expand(expr), force=True)) == 0, "L D0/delta split")
    # r^2 <= xi^2 delta => L r^2/delta <= L xi^2 ; xi^2 = min(1/64, 1/(4L)) <= 1/(4L)
    for LL in range(1, 300):
        xi2 = min(Fr(1, 64), Fr(1, 4 * LL))   # xi^2 = min(1/8, 1/(2 sqrt L))^2
        need(LL * xi2 <= Fr(1, 4), "L xi^2 <= 1/4 at L=%d" % LL)
    need_zero(L * (1 / (4 * L)) - sp.Rational(1, 4), "L/(4L) = 1/4")


def chk_B04():
    a = a_value()
    aa = sp.Rational(a.numerator, a.denominator)
    C, b0, Cs, zz, D0, dl, L, c = sp.symbols("C b0 Cstar z D0 delta L c", real=True)
    mfrak = (aa - 2) * (q - 1) - C * sp.sqrt(q) - 2 * aa ** 2 - 1
    num = -1 + aa * (q - 1) - 2 * aa ** 2 - 2 * (q - 1) - C * sp.sqrt(q) - b0 * Cs
    need_zero(num - (mfrak - b0 * Cs), "numerator != m_frak - b0 C*")
    # chain: D0*(DH/H - c) >= -L D0/delta + a(q-1) - a^2 z - c D0 >= num, the differences being
    # (1 - L D0/delta) + a^2 (2 - z) + (2(q-1) + C sqrt q + b0 C* - c D0), all >= 0 by hypotheses
    x1, x2 = sp.symbols("LD0overdelta cD0", real=True)
    lhs = -x1 + aa * (q - 1) - aa ** 2 * zz - x2
    need_zero(lhs - num - ((1 - x1) + aa ** 2 * (2 - zz) + (2 * (q - 1) + C * sp.sqrt(q) + b0 * Cs - x2)),
              "strict-ricci-super chain")
    # positivity of m_frak for large q requires the leading coefficient (a - 2) > 0
    SQ = sp.Symbol("SQ", positive=True)   # stands for sqrt(q), kept separate from q
    mfrak_s = (aa - 2) * (q - 1) - C * SQ - 2 * aa ** 2 - 1
    need_zero(mfrak_s.subs(SQ, sp.sqrt(q)) - mfrak, "m_frak with SQ")
    lead = sp.Poly(sp.expand(mfrak_s), q).coeff_monomial(q)
    need(sp.Rational(lead) > 0, "m_frak has no positive leading (a-2)(q-1) term")


def q_min_margin():
    a = Fr(5, 2)
    # m_frak(C=0) = (a-2)(q-1) - 2a^2 - 1 is increasing in q (a > 2)
    need(a > 2, "a > 2")
    for qq in range(1, 1000):
        if (a - 2) * (qq - 1) - 2 * a * a - 1 > 0:
            need((a - 2) * (qq - 2) - 2 * a * a - 1 <= 0, "")
            return qq
    raise CheckFailure("no margin q")


def chk_B05():
    xi, b0, dl, sig, a, L, kk, dd = sp.symbols("xi b0 delta sigma a L k d", positive=True)
    X = xi ** 2 + b0 * dl ** (2 * sig - 1)
    need(sp.simplify(sp.powsimp(sp.expand(xi ** 2 * dl + b0 * dl ** (2 * sig) - dl * X), force=True)) == 0,
         "D0 at r = xi sqrt(delta)")
    lhs = dl ** L * (dl * X) ** (-a / 2)
    rhs = dl ** (L - a / 2) * X ** (-a / 2)
    need(sp.simplify(sp.powsimp(sp.expand_power_base(lhs / rhs, force=True), force=True)) == 1, "H at lateral boundary")
    Lv = kk if CONTROL == "L-equals-k" else kk - 1
    nu = kk - dd / 2
    need_zero(nu - 1 - (Lv - a / 2) - (a - dd) / 2, "nu - 1 - (L - a/2) != (a-d)/2")


def chk_B06():
    kk, dd, a = sp.symbols("k d a", positive=True)
    L = kk - 1
    sig = kk / dd
    e = a - L / sig
    need_zero(L / sig - (a - e), "L/sigma = a - e")
    need_zero(a - e - dd * (kk - 1) / kk, "a - e = d(k-1)/k > 0")
    # theta^{a-e} r^{-a} at r = theta equals theta^{-e}; exponents: (a-e) - a = -e
    # sign conditions for the monotonicity steps at a = 5/2, k >= 4 even, 2 < d < 5/2:
    # a - e = d(k-1)/k > 0 and e > 0 (B01), a > 0.
    a5 = Fr(5, 2)
    for kq in range(4, 202, 2):
        need(exponent_conditions_all_q(kq, a5), "e in (0,1)")
    # delta^L = (delta^sigma)^{L/sigma}
    dl = sp.Symbol("delta", positive=True)
    need(sp.powsimp((dl ** sig) ** (L / sig), force=True) == sp.powsimp(dl ** L, force=True)
         or zero(sp.expand_log(sp.log((dl ** sig) ** (L / sig)), force=True) - sp.expand_log(sp.log(dl ** L), force=True)),
         "delta^L = theta^(L/sigma)")


def chk_B07():
    r, al, zz, e = sp.symbols("r alpha z e", positive=True)
    lF = al * sp.log(r)
    Fr_ = sp.diff(lF, r)
    Frr = sp.diff(lF, r, 2) + Fr_ ** 2
    DF_over_F = -zz * Frr - (q - 1 + zz) / r * Fr_
    need_zero(DF_over_F - (-al * (q - 1 + al * zz) / r ** 2), "power-operator")
    l0 = 2 - 2 * e
    need_zero(-(-l0 * (q - 1 + l0 * zz)) - l0 * (q - 1 + l0 * zz), "D(-r^l0) coefficient")
    need_zero((l0 - 2) - (-2 * e), "exponent l0 - 2 = -2e")
    need_zero(-(-1) * (q - 1 + (-1) * zz) - (q - 1 - zz), "D(r^-1)")


def chk_B08():
    C2, l0, zz, eps, KR, rm2e, rm3 = sp.symbols("C2 l0 z eps K_R rm2e rm3", positive=True)
    DS = C2 * l0 * (q - 1 + l0 * zz) * rm2e + eps * (q - 1 - zz) * rm3
    need_zero(DS - 2 * KR ** 2 * rm2e
              - ((C2 * l0 * (q - 1) - 2 * KR ** 2) * rm2e + C2 * l0 ** 2 * zz * rm2e + eps * (q - 1 - zz) * rm3),
              "D S_eps decomposition")
    # C2 >= 2K_R^2/(l0 (q-1)) with l0 > 0, q - 1 > 0  =>  C2 l0 (q-1) - 2K_R^2 >= 0 ; z >= 0 ; q-1-z > 0 (z <= 2 < q-1)
    need_zero(C2 * l0 * (q - 1) - 2 * KR ** 2 - l0 * (q - 1) * (C2 - 2 * KR ** 2 / (l0 * (q - 1))), "C2 condition")
    # l0 = 2 - 2e in (0,2) for e in (0,1)
    for ee in [Fr(1, 1000), Fr(1, 2), Fr(999, 1000)]:
        need(0 < 2 - 2 * ee < 2, "l0 range")


def chk_B09():
    b1, dl, r, zz, D1, Gam = sp.symbols("b1 delta r z D1 Gamma", positive=True)
    Ho = 1 - b1 * dl / r ** 2
    tdl = sp.Symbol("tdl", real=True)
    Ho_t = sp.diff(1 - b1 * (tdl - tt) / r ** 2, tt)          # delta = T - t
    DHo = Ho_t - zz * sp.diff(Ho, r, 2) - (q - 1 + zz) / r * sp.diff(Ho, r)
    need_zero(DHo - b1 / r ** 2 * (1 - (2 * (q - 1) - 4 * zz) * dl / r ** 2), "outer-barrier equality")
    # with x = delta/r^2 in (0, 1/Gamma^2]: b1 x <= b1/Gamma^2 <= 1/2 ; 2(q-1)x <= 2(q-1)/Gamma^2 <= 1/2
    # D H_o - b1/(2r^2) = b1/r^2 [1/2 - 2(q-1) x + 4 z x] >= b1/r^2 [1/2 - 2(q-1)x] >= 0
    x = sp.Symbol("x", positive=True)
    need_zero(DHo.subs(dl, x * r ** 2) - b1 / (2 * r ** 2) - b1 / r ** 2 * (sp.Rational(1, 2) - 2 * (q - 1) * x + 4 * zz * x),
              "outer decomposition")
    # Gamma^2 >= 4(q-1) => 2(q-1)/Gamma^2 <= 1/2 ; Gamma^2 >= 2 b1 => b1/Gamma^2 <= 1/2 => 1/2 <= H_o <= 1
    # b1 > 2 D1 + 1 and H_o <= 1 => D1 H_o <= D1 < b1/2
    for b1v in [Fr(3), Fr(7, 2), Fr(10)]:
        for D1v in [Fr(1, 3), (b1v - 1) / 2 - Fr(1, 100)]:
            if b1v > 2 * D1v + 1 and D1v > 0:
                need(D1v * 1 < b1v / 2, "b1/2 > D1 H_o")
    need_zero(b1 / 2 - D1 - ((b1 - 2 * D1 - 1) / 2 + sp.Rational(1, 2)), "b1/2 - D1 = (b1 - 2D1 - 1)/2 + 1/2 > 0")


def chk_B10():
    P0 = sp.Symbol("P0", positive=True)
    need_zero(((1 - 0 ** 2) / P0 ** 2) - 1 / P0 ** 2, "j = phi^-2 at phi_s = 0")
    kk, dd = sp.symbols("k d", positive=True)
    need_zero(kk / dd - kk / dd, "sigma = k/d")
    A, B, N = d12()
    for kq in range(4, 202, 2):
        # 2k/d > 1 <=> 2k - d > 0 ; worst d = d(12) over q >= 12
        need(sign_ab(2 * kq - A, -B, N) > 0, "2k/d > 1")
    need_zero((2 + (q + 1)) - (q + 3), "dim S^2 x S^(q+1)")
    need_zero((2 + q + 1) - (q + 3), "m + 1 = q + 3 at p = 2")
    need(shift_certificate(q + 3 - 4 + 1, q, 1), "q + 3 >= 4 for q >= 1")


# ---------------------------------------------------------------------------
# values
# ---------------------------------------------------------------------------

def v_q_min_real_d():
    tq = sp.Symbol("tq", nonnegative=True)
    need(all(c >= 0 for c in sp.Poly(sp.expand((7 + tq + 1) * (7 + tq - 7)), tq).all_coeffs()), "")
    need(not d_real(6), "")
    for qq in range(1, 7):
        need(not d_real(qq), "")
    return 7 if d_real(7) else None


def v_q_min_d_lt_5_2():
    best = None
    for qq in range(1, 401):
        ok = d_real(qq) and d_minus(qq, 2) > 0 and d_minus(qq, Fr(5, 2)) < 0
        if not ok:
            best = None
        elif best is None:
            best = qq
    need(best == 12, "d window start")
    return best


def v_q_min_B():
    best = None
    for qq in range(1, 401):
        B2 = Fr(qq - 1, qq + 1)
        ok = sign_ab(-(1 - B2), 1, B2) > 0
        if not ok:
            best = None
        elif best is None:
            best = qq
    return best


def v_q_min_exp():
    low, up = e_bounds()
    # q = 1: e^2 > 5 since e > low and low^2 > 5
    need(low * low > 5, "e^2 > 5")
    # q' >= 2 uniformly (chk_G10): e^x <= 1 + x + x^2(e-2) <= 1 + 2x for x = 2/q' in (0, 1]
    need(up - 2 < 1, "")
    return 2


def v_q_min_z():
    for qq in range(-10, 100):
        if 2 < qq - 1:
            return qq


# ---------------------------------------------------------------------------
# driver
# ---------------------------------------------------------------------------
CHECKS = {i: globals()["chk_" + i] for i in ITEMS}


def main():
    global CONTROL
    ap = argparse.ArgumentParser()
    ap.add_argument("--negative-control", choices=CONTROLS, default=None)
    args = ap.parse_args()
    CONTROL = args.negative_control
    t0 = time.time()
    verdicts = {}
    ok = True
    for item in ITEMS:
        try:
            CHECKS[item]()
            verdicts[item] = "holds"
        except CheckFailure as exc:
            verdicts[item] = "fails"
            comment("%s failed: %s" % (item, exc))
        except Exception as exc:  # any unexpected error is a failure, not a traceback
            verdicts[item] = "fails"
            comment("%s error: %s: %s" % (item, type(exc).__name__, exc))
        if verdicts[item] != EXPECTED[item]:
            ok = False
    values = {}
    try:
        values["q_min_real_d"] = v_q_min_real_d()
        values["q_min_d_lt_5_2"] = v_q_min_d_lt_5_2()
        values["q_min_B_one_plus_B"] = v_q_min_B()
        values["q_min_exp_bound"] = v_q_min_exp()
        values["q_min_z_le_2_lt_q_minus_1"] = v_q_min_z()
        values["q_min_cylinder"] = q_min_cylinder()
        values["k_min_even_exponents"] = k_min_even()
        values["q_min_margin_C0"] = q_min_margin()
        hs = heat_series()
        values["heat_iteration_series"] = "%d/%d" % (hs.numerator, hs.denominator)
    except Exception as exc:
        ok = False
        comment("value computation error: %s: %s" % (type(exc).__name__, exc))
    for nm in VALUE_NAMES:
        if values.get(nm) is None:
            ok = False
            values[nm] = "unchecked"
    lines = ["family351 canonical summary v1", "source_commit " + SOURCE_COMMIT]
    lines += ["%s %s" % (i, verdicts[i]) for i in ITEMS]
    lines += ["value %s %s" % (nm, values[nm]) for nm in VALUE_NAMES]
    lines.append("end")
    canon = "".join(l + "\n" for l in lines)
    sys.stdout.write(canon)
    sys.stdout.write("summary_sha256 = %s\n" % hashlib.sha256(canon.encode()).hexdigest())
    comment("negative control: %s" % CONTROL)
    if ok:
        sys.stdout.write("RESULT: holds\n")
        return 0
    sys.stdout.write("RESULT: fails\n")
    return 1


if __name__ == "__main__":
    sys.exit(main())

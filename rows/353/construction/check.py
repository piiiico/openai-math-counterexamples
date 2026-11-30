#!/usr/bin/env python3
"""Exact checks of the dimension-ten construction core of "A Smooth
Nonquadratic Entire Affine Maximal Graph in Dimension Ten" (openai/math
fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb, build/source/main.tex), family 353.

Implementation 1.  Section 2 identities are checked by differentiating sympy
Function objects F(x), P(x), h(zeta) in standard coordinates on R^m x R
(m = 1, 2, 3), replacing derivatives by jet symbols afterwards, writing
u = sqrt(F^2 + t^2) as a symbol U and reducing modulo U^2 - F^2 - t^2.  The
radial and autonomous identities differentiate Function profiles of r for
symbolic m, gamma, k and substitute eq. (radial).  The box, the stationary
corner and the face forms use sympy polynomials over QQ; inequalities are
exact identities with nonnegative coefficients or exact Sturm root counts.

Run:  uv run --no-project --python 3.13 --with sympy==1.14.0 python check.py
No floating point is used for any verdict and no assert is used, so
python -O behaves the same.  --negative-control NAME mutates one hypothesis;
the affected item must then fail and the program exits 1.
"""

import argparse
import hashlib
import itertools
import sys

import sympy as sp

SOURCE_COMMIT = "fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb"
CONTROLS = ("k-m-plus-1", "gamma-inverse", "corner-perturbed", "d-bound-12",
            "m-eight")
ORDER = ("R01 R02 R03 R04 R05 R06 R07 R08 R09 R10 Q01 Q02 Q03 Q04 L01 L02 "
         "T01 T02 T03 T04 T05 T06 S01 B01 B02 B03 B04 B05 B06 "
         "G01 G02 G03 G04 G05 X01").split()
VALUE_ORDER = ("corner", "corner_C", "face_A", "face_B", "face_D",
               "lower_face_D", "local", "singular_exponents", "disc_m8",
               "disc_m9", "m_min_interior_stationary", "corner_multiplicity")
SECTION2_DIMS = (1, 2, 3)
# Hash of the canonical summary, agreed with independent/independent_check.py.
PINNED_SUMMARY_SHA256 = (
    "e6df546b822216d3c81aa803f30c888f2e3d39ffa9a24a06b3dde68a6ed248ee")

Q = sp.Rational
CONTROL = None
VERDICT = {}
VALUES = {}
NOTES = []
LOCAL = {}


class CheckFailure(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise CheckFailure(msg)


def fmt(x):
    x = sp.Rational(x)
    return str(x.p) if x.q == 1 else f"{x.p}/{x.q}"


# ---------------------------------------------------------------- parameters

def k_of(m):
    return m + 1 if CONTROL == "k-m-plus-1" else m + 2


def gamma_of(m):
    if CONTROL == "gamma-inverse":
        return (m + 2) / (m + 3) if isinstance(m, sp.Basic) else Q(m + 2, m + 3)
    return (m + 3) / (m + 2) if isinstance(m, sp.Basic) else Q(m + 3, m + 2)


def m_late():
    """The dimension parameter from main.tex:211 on."""
    return 8 if CONTROL == "m-eight" else 9


def box_upper():
    d = Q(33, 7)
    if CONTROL == "corner-perturbed":
        d = Q(34, 7)
    elif CONTROL == "d-bound-12":
        d = Q(12)
    return (Q(9, 2), Q(7, 2), d)


PRINTED_CORNER = (Q(9, 2), Q(7, 2), Q(33, 7))


# ------------------------------------------------------- section 2 machinery

t, U = sp.symbols("t U", positive=True)
zs = sp.Symbol("zeta", positive=True)
h0, h1, h2 = sp.symbols("h0 h1 h2")


class Jet:
    """Generic F, P on R^m with jet symbols up to order 2."""

    def __init__(self, m):
        self.m = m
        self.x = sp.symbols(f"x1:{m + 1}", real=True)
        self.Ff = sp.Function("F")(*self.x)
        self.Pf = sp.Function("P")(*self.x)
        self.F0 = sp.Symbol("F0", positive=True)
        self.P0 = sp.Symbol("P0", positive=True)
        self.F1 = [sp.Symbol(f"F_{i + 1}") for i in range(m)]
        self.P1 = [sp.Symbol(f"P_{i + 1}") for i in range(m)]
        self.F2 = [[sp.Symbol(f"F_{min(i, j) + 1}{max(i, j) + 1}")
                    for j in range(m)] for i in range(m)]
        self.P2 = [[sp.Symbol(f"P_{min(i, j) + 1}{max(i, j) + 1}")
                    for j in range(m)] for i in range(m)]
        self.H = sp.Matrix(self.F2)
        self.HP = sp.Matrix(self.P2)
        self.coords = list(self.x) + [t]

    def subs_jets(self, expr):
        """Replace h(.)-derivatives, then F, P derivatives, by jet symbols."""
        def subs_h(e):
            # every h-derivative must be evaluated at the one argument t/F
            if e.point != sp.Tuple(t / self.Ff) or e.expr.atoms(
                    sp.core.function.AppliedUndef) != {sp.Function("h")(*e.variables)}:
                raise CheckFailure(f"unexpected evaluated derivative {e}")
            n = sum(c for _, c in e.expr.variable_count)
            return {1: h1, 2: h2}[n]
        expr = expr.replace(lambda e: isinstance(e, sp.Subs), subs_h)
        expr = expr.replace(lambda e: isinstance(e, sp.Derivative)
                            and isinstance(e.expr, sp.core.function.AppliedUndef)
                            and e.expr.func.__name__ == "h",
                            lambda e: {1: h1, 2: h2}[e.derivative_count])
        expr = expr.replace(lambda e: isinstance(e, sp.core.function.AppliedUndef)
                            and e.func.__name__ == "h", lambda e: h0)
        rep = {}
        for f, s0, s1, s2 in ((self.Ff, self.F0, self.F1, self.F2),
                              (self.Pf, self.P0, self.P1, self.P2)):
            for i in range(self.m):
                for j in range(self.m):
                    rep[sp.Derivative(f, self.x[i], self.x[j]) if i != j
                        else sp.Derivative(f, (self.x[i], 2))] = s2[i][j]
            for i in range(self.m):
                rep[sp.Derivative(f, self.x[i])] = s1[i]
        # Mixed derivatives are canonicalized by sympy; map both orders.
        for f, s2 in ((self.Ff, self.F2), (self.Pf, self.P2)):
            for i in range(self.m):
                for j in range(self.m):
                    if i != j:
                        rep[sp.Derivative(f, self.x[j], self.x[i])] = s2[i][j]
        expr = expr.subs(rep)
        expr = expr.subs({self.Ff: self.F0, self.Pf: self.P0})
        base = self.F0 ** 2 + t ** 2
        expr = expr.replace(lambda e: e.is_Pow and sp.expand(e.base - base) == 0,
                            lambda e: U ** (2 * e.exp))
        return expr

    def hess(self, f):
        n = len(self.coords)
        return sp.Matrix(n, n, lambda i, j: self.subs_jets(
            sp.diff(f, self.coords[i], self.coords[j])))

    def zero(self, expr):
        """Exact zero test for a rational function of U, t and jets, using
        U^2 = F0^2 + t^2 (1 and U are linearly independent over the field of
        rational functions in t and the jets)."""
        num = sp.numer(sp.together(sp.expand(expr)))
        num = sp.expand(num)
        if num == 0:
            return True
        rem = sp.rem(sp.Poly(num, U), sp.Poly(U ** 2 - self.F0 ** 2 - t ** 2, U))
        return all(sp.expand(c) == 0 for c in rem.all_coeffs())


JETS = {}


def jet(m):
    if m not in JETS:
        JETS[m] = Jet(m)
    return JETS[m]


def u_of(J):
    return sp.sqrt(J.Ff ** 2 + t ** 2)


def basis_matrix(J):
    """Columns X_i = e_i + zeta F_i e_t and e_t, zeta = t/F."""
    m = J.m
    zeta = t / J.F0
    S = sp.zeros(m + 1, m + 1)
    for i in range(m):
        S[i, i] = 1
        S[m, i] = zeta * J.F1[i]
    S[m, m] = 1
    return S


ITEMS = []


def item(ident):
    def deco(fn):
        def run():
            try:
                fn()
                VERDICT[ident] = "holds"
            except CheckFailure as exc:
                VERDICT[ident] = "fails"
                NOTES.append(f"{ident}: {exc}")
            except Exception as exc:  # recorded as a failure, never a traceback
                VERDICT[ident] = "fails"
                NOTES.append(f"{ident}: error {type(exc).__name__}: {exc}")
        run.ident = ident
        ITEMS.append(run)
        return run
    return deco


# ------------------------------------------------------------ section 2 items

@item("R01")
def r01():
    for m in SECTION2_DIMS:
        J = jet(m)
        M = J.hess(u_of(J))
        F0 = J.F0
        ell = sp.Matrix([-(t / F0) * J.F1[i] for i in range(m)] + [1])
        rhs = sp.zeros(m + 1, m + 1)
        rhs[:m, :m] = (F0 / U) * J.H
        rhs += (F0 ** 2 / U ** 3) * ell * ell.T
        for a in range(m + 1):
            for b in range(m + 1):
                need(J.zero(M[a, b] - rhs[a, b]), f"m={m} entry {a},{b}")


@item("R02")
def r02():
    for m in SECTION2_DIMS:
        J = jet(m)
        M = J.hess(u_of(J))
        S = basis_matrix(J)
        need(sp.expand(S.det()) == 1, f"m={m}: det S != 1")
        T = S.T * M * S
        for a in range(m + 1):
            for b in range(m + 1):
                if a < m and b < m:
                    target = (J.F0 / U) * J.H[a, b]
                elif a == m and b == m:
                    target = J.F0 ** 2 / U ** 3
                else:
                    target = 0
                need(J.zero(T[a, b] - target), f"m={m}: block entry {a},{b}")


@item("R03")
def r03():
    for m in SECTION2_DIMS:
        J = jet(m)
        M = J.hess(u_of(J))
        need(J.zero(M.det() - J.F0 ** (m + 2) * U ** (-(m + 3)) * J.H.det()),
             f"m={m}")


def log_linear(expr, syms):
    """Coefficients of log(s) in log(expr) for a monomial with symbolic
    exponents in positive symbols syms."""
    lg = sp.expand_log(sp.log(expr), force=True)
    lg = sp.expand(lg)
    coeffs = [sp.simplify(lg.coeff(sp.log(s))) for s in syms]
    rest = sp.simplify(lg - sum(c * sp.log(s) for c, s in zip(coeffs, syms)))
    return coeffs, rest


@item("R04")
def r04():
    m = sp.Symbol("m", positive=True)
    F, P, dH = sp.symbols("F P detH", positive=True)
    g = gamma_of(m)
    # P = (F/detH)^((m+2)/(m+3))  <=>  P^gamma = F/detH  <=>  detH = F P^-gamma
    lhs, _ = log_linear(F * P ** (-g), (F, P, dH))
    Pform = (F / dH) ** ((m + 2) / (m + 3))
    sub, rest = log_linear(F * Pform ** (-g), (F, P, dH))
    need(rest == 0 and [sp.simplify(c) for c in sub] == [0, 0, 1],
         "F P^-gamma with P = (F/detH)^((m+2)/(m+3)) is not detH")
    # converse: exponent 1/gamma of x -> x^gamma is (m+2)/(m+3)
    need(sp.simplify(1 / g - (m + 2) / (m + 3)) == 0,
         "1/gamma != (m+2)/(m+3)")


@item("R05")
def r05():
    m = sp.Symbol("m", positive=True)
    F, P, u = sp.symbols("F P u", positive=True)
    g = gamma_of(m)
    n = m + 1
    need(sp.simplify(-(n + 1) / (n + 2) + (m + 2) / (m + 3)) == 0,
         "exponent -(n+1)/(n+2) at n = m+1")
    det_d2u = F ** (m + 2) * u ** (-(m + 3)) * (F * P ** (-g))
    w = det_d2u ** (-(m + 2) / (m + 3))
    k = k_of(m)
    # P h(zeta) with h = (1+zeta^2)^(k/2) and 1 + zeta^2 = (u/F)^2.
    target = P * (u / F) ** k
    a, ra = log_linear(w, (F, P, u))
    b, rb = log_linear(target, (F, P, u))
    need(ra == 0 and rb == 0 and all(sp.simplify(x - y) == 0
                                     for x, y in zip(a, b)),
         f"w exponents {a} vs P h exponents {b}")


@item("R06")
def r06():
    for m in SECTION2_DIMS:
        J = jet(m)
        zeta_f = t / J.Ff
        S = basis_matrix(J)
        grad = sp.Matrix([J.subs_jets(sp.diff(zeta_f, c)) for c in J.coords])
        Z2 = J.hess(zeta_f)
        for i in range(m):
            need(J.zero((grad.T * S[:, i])[0]), f"m={m}: dzeta(X_{i + 1}) != 0")
            for j in range(m):
                val = (S[:, i].T * Z2 * S[:, j])[0]
                need(J.zero(val + (t / J.F0) / J.F0 * J.F2[i][j]),
                     f"m={m}: D^2 zeta(X_{i + 1},X_{j + 1})")


def generic_w(J):
    return J.Pf * sp.Function("h")(t / J.Ff)


@item("R07")
def r07():
    for m in SECTION2_DIMS:
        J = jet(m)
        W = J.hess(generic_w(J))
        S = basis_matrix(J)
        zeta = t / J.F0
        for i in range(m):
            for j in range(m):
                val = (S[:, i].T * W * S[:, j])[0]
                target = h0 * J.P2[i][j] - (J.P0 / J.F0) * zeta * h1 * J.F2[i][j]
                need(J.zero(val - target), f"m={m}: D^2 w(X_{i + 1},X_{j + 1})")
        need(J.zero(W[m, m] - J.P0 / J.F0 ** 2 * h2), f"m={m}: w_tt")


def trace_inv(A, Bm):
    return (A.adjugate() * Bm).trace() / A.det()


@item("R08")
def r08():
    for m in SECTION2_DIMS:
        J = jet(m)
        M = J.hess(u_of(J))
        W = J.hess(generic_w(J))
        zeta = t / J.F0
        lhs = (J.F0 / U) * trace_inv(M, W)
        rhs = h0 * trace_inv(J.H, J.HP) + (J.P0 / J.F0) * (
            (1 + zeta ** 2) * h2 - m * zeta * h1)
        need(J.zero(lhs - rhs), f"m={m}")


@item("R09")
def r09():
    m, k = sp.symbols("m k", positive=True)
    z = zs
    h = (1 + z ** 2) ** (k / 2)
    lhs = (1 + z ** 2) * sp.diff(h, z, 2) - m * z * sp.diff(h, z)
    printed = k * (1 + z ** 2) ** (k / 2 - 1) * (1 + (k - 1 - m) * z ** 2)
    need(sp.simplify(sp.powsimp(sp.expand(
        (lhs - printed) / (1 + z ** 2) ** (k / 2 - 2)), force=True)) == 0,
         "derivative formula")
    # k h - printed = k (1+z^2)^(k/2-1) z^2 (m + 2 - k): zero iff k = m+2.
    diff_fac = sp.simplify(sp.powsimp(sp.expand(
        (k * h - printed) / (1 + z ** 2) ** (k / 2 - 1)), force=True))
    need(sp.expand(diff_fac - k * z ** 2 * (m + 2 - k)) == 0,
         f"k h - printed = {diff_fac}")
    # With the k used by the construction, (1+z^2)h'' - m z h' must be k h.
    kk = k_of(m)
    need(sp.expand(kk * z ** 2 * (m + 2 - kk)) == 0,
         f"(1+zeta^2)h'' - m zeta h' != k h for k = {kk}")


@item("R10")
def r10():
    need(Q(11, 12) == Q(10 + 1, 10 + 2), "exponent 11/12 at n = 10")
    for m in SECTION2_DIMS:
        J = jet(m)
        M = J.hess(u_of(J))
        k = k_of(m)
        w = J.Pf * (J.Ff ** 2 + t ** 2) ** sp.Rational(m + 2, 2) / J.Ff ** (m + 2)
        W = J.hess(w)
        lhs = (M.adjugate() * W).trace()
        hval = U ** k / J.F0 ** k
        rhs = M.det() * (U / J.F0) * hval * (trace_inv(J.H, J.HP)
                                             + k * J.P0 / J.F0)
        need(J.zero(lhs - rhs), f"m={m}: sum U^ij w_ij with k = {k}")


# ------------------------------------------------------------ radial items

def radial_jets(m):
    # positive coordinates: the identities are rational in x, so holding on
    # an open set gives them identically; for m = 1 this makes |x| = x1
    x = sp.symbols(f"x1:{m + 1}", positive=True)
    R = sp.Symbol("R", positive=True)
    y, yp, Pp, Ppp = sp.symbols("y yp Pp Ppp")
    Fr, Pr = sp.Function("Fr"), sp.Function("Pr")
    r2 = sum(xi ** 2 for xi in x)

    def red(expr, prof, d1, d2):
        def subs_d(e):
            # every profile derivative must be evaluated at |x|
            if e.point != sp.Tuple(sp.sqrt(r2)) or e.expr.atoms(
                    sp.core.function.AppliedUndef) != {prof(*e.variables)}:
                raise CheckFailure(f"unexpected evaluated derivative {e}")
            n = sum(c for _, c in e.expr.variable_count)
            return {1: d1, 2: d2}[n]
        expr = expr.replace(lambda e: isinstance(e, sp.Subs), subs_d)
        expr = expr.replace(lambda e: isinstance(e, sp.Derivative)
                            and e.expr.func == prof,
                            lambda e: {1: d1, 2: d2}[e.derivative_count])
        expr = expr.replace(lambda e: e.is_Pow and sp.expand(e.base - r2) == 0,
                            lambda e: R ** (2 * e.exp))
        return expr

    def zero(expr):
        num = sp.expand(sp.numer(sp.together(sp.expand(expr))))
        if num == 0:
            return True
        rem = sp.rem(sp.Poly(num, R), sp.Poly(R ** 2 - r2, R))
        return all(sp.expand(c) == 0 for c in rem.all_coeffs())

    Fx = Fr(sp.sqrt(r2))
    Px = Pr(sp.sqrt(r2))
    HF = sp.Matrix(m, m, lambda i, j: red(sp.diff(Fx, x[i], x[j]), Fr, y, yp))
    HP = sp.Matrix(m, m, lambda i, j: red(sp.diff(Px, x[i], x[j]), Pr, Pp, Ppp))
    return x, R, (y, yp, Pp, Ppp), HF, HP, zero


@item("Q01")
def q01():
    for m in (1, 2, 3, 9):
        x, R, (y, yp, Pp, Ppp), HF, HP, zero = radial_jets(m)
        X = sp.Matrix(x)
        Pi = X * X.T / R ** 2
        I = sp.eye(m)
        Fform = yp * Pi + (y / R) * (I - Pi)
        Pform = Ppp * Pi + (Pp / R) * (I - Pi)
        for i in range(m):
            for j in range(m):
                need(zero(HF[i, j] - Fform[i, j]), f"m={m}: D^2F entry {i},{j}")
                need(zero(HP[i, j] - Pform[i, j]), f"m={m}: D^2P entry {i},{j}")
        # eigenvectors: x with y', and x_1 e_j - x_j e_1 (j >= 2) with y/r
        need(all(zero(c) for c in (HF * X - yp * X)), f"m={m}: radial eigen")
        for j in range(1, m):
            v = sp.zeros(m, 1)
            v[0], v[j] = x[j], -x[0]
            need(all(zero(c) for c in (HF * v - (y / R) * v)),
                 f"m={m}: tangential eigen {j}")
        Hinv = Pi / yp + (R / y) * (I - Pi)
        need(all(zero(c) for c in (HF * Hinv - I)), f"m={m}: inverse")
        need(zero((Hinv * HP).trace() - (Ppp / yp + (m - 1) * Pp / y)),
             f"m={m}: trace")
        if m <= 3:
            need(zero(HF.det() - yp * (y / R) ** (m - 1)), f"m={m}: det")


def radial_system(m, g, k):
    """Function profiles F(r), y(r), P(r) and the substitution of
    eq. (radial): F' = y, y' = r^(m-1) F P^-g / y^(m-1),
    P'' = (-k r^(m-1) P^(1-g) - (m-1) y^(m-2) y' P') / y^(m-1)."""
    r = sp.Symbol("r", positive=True)
    F, y, P = (sp.Function(n)(r) for n in ("F", "y", "P"))
    Fs, ys, Ps = sp.symbols("F_ y_ P_", positive=True)
    Z = sp.Symbol("Z", real=True)
    yprime = r ** (m - 1) * Fs * Ps ** (-g) / ys ** (m - 1)
    Ppp = (-k * r ** (m - 1) * Ps ** (1 - g)
           - (m - 1) * ys ** (m - 2) * yprime * Z) / ys ** (m - 1)

    def ev(expr):
        """Differentiate-then-substitute: replace derivatives by the system."""
        expr = expr.subs(sp.Derivative(P, (r, 2)), Ppp)
        expr = expr.subs({sp.Derivative(F, r): ys,
                          sp.Derivative(y, r): yprime,
                          sp.Derivative(P, r): Z})
        return expr.subs({F: Fs, y: ys, P: Ps})

    return r, (F, y, P), (Fs, ys, Ps, Z), yprime, Ppp, ev


def to_symbols(expr):
    """Replace each distinct evaluated derivative (Subs), derivative and
    undefined-function value by its own symbol: real for derivatives,
    positive for the profiles F, y, P, ... (so that powers with symbolic
    exponents combine exactly).  Distinct objects, e.g. f(r) and f(2 r), get
    distinct symbols, so a zero after replacement is a formal identity in
    independent quantities and hence a true identity."""
    for kind, positive in ((sp.Subs, False), (sp.Derivative, False),
                           (sp.core.function.AppliedUndef, True)):
        objs = sorted(expr.atoms(kind), key=sp.srepr)
        rep = {}
        for i, o in enumerate(objs):
            name = f"_ts_{kind.__name__}_{i}"
            rep[o] = (sp.Symbol(name, positive=True) if positive
                      else sp.Symbol(name, real=True))
        expr = expr.xreplace(rep)
    return expr


def sym_zero(expr):
    expr = to_symbols(expr)
    e = sp.powsimp(sp.expand(sp.powsimp(sp.expand(expr), force=True)),
                   force=True)
    if e == 0:
        return True
    return sp.simplify(e) == 0


@item("Q02")
def q02():
    m, g, k = sp.symbols("m gamma k", positive=True)
    r = sp.Symbol("r", positive=True)
    F, y, P = (sp.Function(n)(r) for n in ("F", "y", "P"))
    yp, Pp, Ppp = sp.diff(y, r), sp.diff(P, r), sp.diff(P, r, 2)
    detH = yp * (y / r) ** (m - 1)
    first_reduced = detH - F * P ** (-g)
    first_radial = y ** (m - 1) * yp - r ** (m - 1) * F * P ** (-g)
    need(sym_zero(r ** (m - 1) * first_reduced - first_radial),
         "first equation: r^(m-1) (detH - F P^-g) != radial form")
    second_reduced = Ppp / yp + (m - 1) * Pp / y + k * P / F
    div = sp.diff(y ** (m - 1) * Pp, r)
    need(sym_zero(div + k * yp * y ** (m - 1) * P / F
                  - yp * y ** (m - 1) * second_reduced),
         "second equation times y' y^(m-1) is not the divergence form")
    # with the first equation, k y' y^(m-1) P/F = k r^(m-1) P^(1-gamma)
    sub = (k * yp * y ** (m - 1) * P / F).subs(
        yp, r ** (m - 1) * F * P ** (-g) / y ** (m - 1))
    need(sym_zero(sub - k * r ** (m - 1) * P ** (1 - g)), "source term")


@item("Q03")
def q03():
    m = m_late()
    need(m == 9, f"m = {m}")
    need(k_of(m) == 11, f"k = m+2 gives {k_of(m)}, printed 11")
    need(gamma_of(m) == Q(12, 11), f"gamma gives {gamma_of(m)}, printed 12/11")


@item("Q04")
def q04():
    m = m_late()
    r, (F, y, P), (Fs, ys, Ps, Z), yprime, Ppp, ev = radial_system(
        m, gamma_of(m), k_of(m))
    G = r ** 8 * Fs * Ps ** Q(-12, 11) / ys ** 8
    need(sym_zero(yprime - G), "y' != G")
    Zp = -8 * G / ys * Z - 11 * r ** 8 * Ps ** Q(-1, 11) / ys ** 8
    need(sym_zero(Ppp - Zp), "Z' formula")


# ------------------------------------------------------------- local items

@item("L01")
def l01():
    m, g, k = sp.symbols("m gamma k", positive=True)
    r, s, v, rho = sp.symbols("r s v rho", positive=True)
    qv, jv = sp.symbols("q_v j_v", positive=True)
    f, p = sp.Function("f"), sp.Function("p")
    F = f(r ** 2 / 2)
    P = p(r ** 2 / 2)
    y = sp.diff(F, r)
    fs = sp.Subs(sp.Derivative(f(s), s), s, r ** 2 / 2)
    # eq. (fixed-point): f_s = q, so y = F'(r) = r f_s(r^2/2) = r q (line 281)
    need(sp.simplify(y - r * fs) == 0, "F'(r) != r f_s(r^2/2)")
    # p_s = -k j q^(1-m) and P' = r p_s give y^(m-1) P' = -k r^m j, which is
    # the flux j = -y^(m-1) P'/(k r^m) of line 234
    Pprime = r * (-k * jv * qv ** (1 - m))
    need(sym_zero((r * qv) ** (m - 1) * Pprime + k * r ** m * jv),
         "y^(m-1) P' != -k r^m j")
    # the actual averaging kernels of eq. (q), eq. (j) at s = r^2/2, with
    # rho = r v, become the integrals of eq. (integral)
    s0 = r ** 2 / 2
    qm = sp.Integral(v ** (m - 1) * f(v ** 2 * s0) * p(v ** 2 * s0) ** (-g),
                     (v, 0, 1))
    first = m * sp.Integral(rho ** (m - 1) * f(rho ** 2 / 2)
                            * p(rho ** 2 / 2) ** (-g), (rho, 0, r))
    need(sp.simplify(m * r ** m * qm.transform(v, (rho / r, rho)) - first) == 0,
         "y^m = r^m q^m is not m int_0^r rho^(m-1) F P^-gamma")
    jav = sp.Integral(v ** (m - 1) * p(v ** 2 * s0) ** (1 - g), (v, 0, 1))
    second = k * sp.Integral(rho ** (m - 1) * p(rho ** 2 / 2) ** (1 - g),
                             (rho, 0, r))
    need(sp.simplify(k * r ** m * jav.transform(v, (rho / r, rho)) - second) == 0,
         "k r^m j is not k int_0^r rho^(m-1) P^(1-gamma)")
    # differentiate eq. (integral): it gives both equations of eq. (radial)
    rr = sp.Symbol("r", positive=True)
    Ff, Pf, yf = (sp.Function(n)(rr) for n in ("Fq", "Pq", "yq"))
    I1 = m * sp.Integral(rho ** (m - 1) * Ff.subs(rr, rho)
                         * Pf.subs(rr, rho) ** (-g), (rho, 0, rr))
    I2 = -k * sp.Integral(rho ** (m - 1) * Pf.subs(rr, rho) ** (1 - g),
                          (rho, 0, rr))
    radial1 = yf ** (m - 1) * sp.diff(yf, rr) - rr ** (m - 1) * Ff * Pf ** (-g)
    need(sym_zero(sp.diff(yf ** m - I1, rr) - m * radial1),
         "d/dr of the first integral equation is not m times eq. (radial) 1")
    radial2 = sp.diff(yf ** (m - 1) * sp.diff(Pf, rr), rr) \
        + k * rr ** (m - 1) * Pf ** (1 - g)
    need(sym_zero(sp.diff(yf ** (m - 1) * sp.diff(Pf, rr) - I2, rr) - radial2),
         "d/dr of the second integral equation is not eq. (radial) 2")


@item("L02")
def l02():
    m = m_late()
    k = k_of(m)
    v = sp.Symbol("v", positive=True)
    g = gamma_of(m)
    q0 = (m * sp.integrate(v ** (m - 1) * 1 * 1 ** (-g), (v, 0, 1))) ** Q(1, m)
    j0 = sp.integrate(v ** (m - 1) * 1 ** (1 - g), (v, 0, 1))
    fs0 = q0
    ps0 = -k * j0 * q0 ** (1 - m)
    VALUES["local"] = f"{fmt(q0)} {fmt(j0)} {fmt(fs0)} {fmt(ps0)}"
    LOCAL["fs0"] = fs0
    for mm in (1, 2, 3, 9):
        x = sp.symbols(f"x1:{mm + 1}", real=True)
        gfun = sp.Function("g")
        expr = gfun(sum(xi ** 2 for xi in x) / 2)
        g1 = sp.Symbol("g1")
        for i in range(mm):
            for jj in range(mm):
                val = sp.diff(expr, x[i], x[jj]).subs({xi: 0 for xi in x})
                val = val.replace(lambda e: isinstance(e, sp.Subs),
                                  lambda e: g1 if sum(
                                      c for _, c in e.expr.variable_count) == 1
                                  else sp.Symbol("g2"))
                val = val.replace(lambda e: isinstance(e, sp.Derivative),
                                  lambda e: g1 if e.derivative_count == 1
                                  else sp.Symbol("g2"))
                need(sp.expand(val - (g1 if i == jj else 0)) == 0,
                     f"m={mm}: Hessian of g(|x|^2/2) at 0, entry {i},{jj}")
    LOCAL["hessian_at_0"] = True
    need(q0 == 1 and j0 == Q(1, m) and fs0 == 1, "q(0), j(0), f_s(0)")
    need(ps0 == Q(-k, m) and ps0 == Q(-11, 9), f"p_s(0) = {ps0}, printed -11/9")


# --------------------------------------------------------- autonomous items

def ratios(m, g, k):
    r, (F, y, P), (Fs, ys, Ps, Z), yprime, Ppp, ev = radial_system(m, g, k)
    A = r * y / F
    B = r * sp.diff(y, r) / y
    C = -r * sp.diff(P, r) / P
    return r, (F, y, P), (Fs, ys, Ps, Z), yprime, Ppp, ev, A, B, C


@item("T01")
def t01():
    m, g, k = sp.symbols("m gamma k", positive=True)
    r, _, (Fs, ys, Ps, Z), yprime, _, ev, A, B, C = ratios(m, g, k)
    Bv = ev(B)
    need(sym_zero(Bv - r ** m * Fs * Ps ** (-g) / ys ** m), "B formula")
    need(ev(A).is_positive is True, "A > 0 from r, F, y > 0")
    need(Bv.is_positive is True, "B > 0 from r, y, y' > 0")


@item("T02")
def t02():
    m, g, k = sp.symbols("m gamma k", positive=True)
    r, _, (Fs, ys, Ps, Z), _, _, ev, A, B, C = ratios(m, g, k)
    Av, Bv, Cv = ev(A), ev(B), ev(C)
    Adot = ev(r * sp.diff(A, r))
    need(sym_zero(Adot - Av * (1 + Bv - Av)), "Adot")
    # B under the system is r^m F P^-gamma / y^m; differentiate that form
    Fn, yn, Pn = (sp.Function(n)(r) for n in ("F", "y", "P"))
    Bsys = r ** m * Fn * Pn ** (-g) / yn ** m
    Bdot = ev(r * sp.diff(Bsys, r))
    need(sym_zero(Bdot - Bv * (m + Av + g * Cv - m * Bv)), "Bdot")


@item("T03")
def t03():
    m, g, k = sp.symbols("m gamma k", positive=True)
    r, (F, y, P), (Fs, ys, Ps, Z), _, Ppp, ev, A, B, C = ratios(m, g, k)
    Av, Bv, Cv = ev(A), ev(B), ev(C)
    Cdot_raw = r * sp.diff(C, r)
    need(sp.simplify(Cdot_raw - (C + C ** 2 - r ** 2 * sp.diff(P, r, 2) / P))
         == 0, "Cdot = C + C^2 - r^2 P''/P")
    need(sym_zero(Av * Bv - r ** (m + 1) * Ps ** (-g) / ys ** (m - 1)), "AB")
    need(sym_zero(ev(Cdot_raw) - (Cv * (1 + Cv - (m - 1) * Bv) + k * Av * Bv)),
         "Cdot")


@item("T04")
def t04():
    m, g, k = sp.symbols("m gamma k", positive=True)
    r, (F, y, P), (Fs, ys, Ps, Z), _, _, ev, A, B, C = ratios(m, g, k)
    Av, Bv, Cv = ev(A), ev(B), ev(C)
    Fn, yn, Pn = F, y, P
    Bsys = r ** m * Fn * Pn ** (-g) / yn ** m
    D = C / Bsys
    Dv = ev(D)
    Ddot = ev(r * sp.diff(D, r))
    need(sym_zero(Ddot - ((k - Dv) * Av - (m - 1) * Dv
                          + Bv * Dv * (1 + (1 - g) * Dv))), "Ddot")


A_, B_, D_ = sp.symbols("A B D")


def general_V(m, g, k):
    return (A_ * (1 + B_ - A_),
            B_ * (m + A_ + g * B_ * D_ - m * B_),
            (k - D_) * A_ - (m - 1) * D_ + B_ * D_ * (1 + (1 - g) * D_))


PRINTED_V = (A_ * (1 + B_ - A_),
             B_ * (9 + A_ + Q(12, 11) * B_ * D_ - 9 * B_),
             (11 - D_) * A_ - 8 * D_ + B_ * D_ * (1 - D_ / 11))


def V_late():
    m = m_late()
    return general_V(m, gamma_of(m), k_of(m))


@item("T05")
def t05():
    for a, b in zip(V_late(), PRINTED_V):
        need(sp.expand(a - b) == 0, f"{sp.expand(a)} != {sp.expand(b)}")


@item("T06")
def t06():
    r = sp.Symbol("r", positive=True)
    s = sp.Symbol("s")
    f2, f3, p2, p3 = sp.symbols("f2 f3 p2 p3")
    ps0 = -Q(k_of(m_late()), m_late())
    f = 1 + s + f2 * s ** 2 + f3 * s ** 3
    p = 1 + ps0 * s + p2 * s ** 2 + p3 * s ** 3
    F = f.subs(s, r ** 2 / 2)
    P = p.subs(s, r ** 2 / 2)
    y = sp.diff(F, r)
    yp = sp.diff(y, r)
    Pp = sp.diff(P, r)
    N = 6  # f, p are exact to O(s^4) = O(r^8); keep terms below r^6

    def ser(e):
        return sp.series(e, r, 0, N).removeO()

    def order(e):
        """Lowest power of r in the truncated series e (N if e == 0)."""
        pe = sp.Poly(sp.expand(e), r)
        return N if pe.is_zero else min(mon[0] for mon in pe.monoms())

    need(order(ser(F) - 1) >= 2, "F")
    need(order(ser(y) - r) >= 3, "y")
    need(order(ser(yp) - 1) >= 2, "y'")
    need(order(ser(Pp) + Q(11, 9) * r) >= 3,
         "P' = -(11/9) r + O(r^3)")
    A = ser(r * y / F)
    B = ser(r * yp / y)
    C = ser(-r * Pp / P)
    D = ser(C / B)
    need(order(A - r ** 2) >= 4, "A = r^2 + ...")
    need(order(B - 1) >= 2, "B = 1 + O(r^2)")
    need(order(D - Q(11, 9) * r ** 2) >= 4,
         "D = (11/9) r^2 + O(r^4)")


# --------------------------------------------------------- profile constants

@item("S01")
def s01():
    m = m_late()
    g = gamma_of(m)
    k = k_of(m)
    r = sp.Symbol("r", positive=True)
    F = r ** Q(9, 2)
    y = sp.diff(F, r)
    yp = sp.diff(y, r)
    detH = yp * (y / r) ** (m - 1)
    P = (F / detH) ** (1 / g)
    Pexp = sp.simplify(r * sp.diff(P, r) / P)
    A = sp.simplify(r * y / F)
    B = sp.simplify(r * yp / y)
    C = -Pexp
    D = sp.simplify(C / B)
    VALUES["singular_exponents"] = f"{fmt(Q(9, 2))} {fmt(Pexp)}"
    need((A, B, C, D) == (Q(9, 2), Q(7, 2), Q(33, 2), Q(33, 7)),
         f"(A,B,C,D) = {(A, B, C, D)}")
    const = sp.simplify(P / r ** Pexp)
    need(const.is_positive is True and const.free_symbols == set(),
         "P / r^beta is not a positive constant")
    e1 = y ** (m - 1) * yp - r ** (m - 1) * F * P ** (-g)
    e2 = sp.diff(y ** (m - 1) * sp.diff(P, r), r) + k * r ** (m - 1) * P ** (1 - g)
    need(sp.simplify(e1) == 0 and sp.simplify(e2) == 0,
         "singular profile does not solve eq. (radial)")
    need(sp.expand((F ** 2) - r ** 9) == 0, "F^2 = |x|^9")


# ------------------------------------------------------------- box items

def poly(e):
    return sp.Poly(sp.expand(e), A_, B_, D_, domain="QQ")


def univariate_nonneg(expr, var, lo, hi):
    """Exact: expr (a polynomial in var alone) is >= 0 on [lo, hi]."""
    p = sp.Poly(sp.expand(expr), var, domain="QQ")
    if p.is_zero:
        return True
    if p.eval(lo) < 0 or p.eval(hi) < 0:
        return False
    # no sign change inside: every odd-multiplicity factor has no root in (lo, hi)
    _, factors = p.sqf_list()
    for fac, mult in factors:
        if mult % 2 == 1 and fac.degree() > 0:
            n_closed = fac.count_roots(lo, hi)
            n_end = (fac.eval(lo) == 0) + (fac.eval(hi) == 0)
            if n_closed - n_end > 0:
                return False
    # sign on the interior: p has at most deg p roots, so among deg p + 1
    # distinct interior rational points one is not a root
    n = p.degree() + 2
    for num in range(1, n):
        val = p.eval(lo + (hi - lo) * Q(num, n))
        if val != 0:
            return val > 0
    return False


@item("B01")
def b01():
    V = V_late()
    up = box_upper()
    corner = up
    vals = [sp.expand(c.subs({A_: corner[0], B_: corner[1], D_: corner[2]}))
            for c in V]
    VALUES["corner"] = " ".join(fmt(c) for c in corner)
    VALUES["corner_C"] = fmt(corner[1] * corner[2])
    need(all(v == 0 for v in vals), f"V(a*) = {vals}")


@item("B02")
def b02():
    V = V_late()
    up = box_upper()
    var = (A_, B_, D_)
    expected = {(0, 1): A_, (0, 2): sp.Integer(0), (1, 0): B_,
                (1, 2): Q(12, 11) * B_ ** 2, (2, 0): 11 - D_,
                (2, 1): D_ * (1 - D_ / 11)}
    for (i, j), e in expected.items():
        d = sp.expand(sp.diff(V[i], var[j]))
        need(sp.expand(d - e) == 0, f"dV{i + 1}/d{var[j]} = {d}")
        fs = d.free_symbols
        need(len(fs) <= 1, f"dV{i + 1}/d{var[j]} not univariate")
        if fs:
            (x,) = fs
            idx = var.index(x)
            need(univariate_nonneg(d, x, 0, up[idx]),
                 f"dV{i + 1}/d{var[j]} = {d} negative on [0, {up[idx]}]")
        else:
            need(d >= 0, f"dV{i + 1}/d{var[j]} = {d} < 0")
    need(up[2] < 11, f"D bound {up[2]} is not < 11")


def face_form(i):
    """V_i on the face z_i = upper_i as -sum_j c_j (upper_j - z_j)."""
    V = V_late()
    up = box_upper()
    var = (A_, B_, D_)
    restricted = sp.expand(V[i].subs(var[i], up[i]))
    pr = sp.Poly(restricted, *[v for jj, v in enumerate(var) if jj != i],
                 domain="QQ")
    need(pr.total_degree() <= 1, f"V{i + 1} face is not affine: {restricted}")
    coeffs = {}
    for jj, v in enumerate(var):
        if jj == i:
            continue
        coeffs[jj] = pr.coeff_monomial(v)
    const = pr.coeff_monomial(1)
    need(const == -sum(c * up[jj] for jj, c in coeffs.items()),
         f"V{i + 1}|face = {restricted} is not -sum c_j (u_j - z_j)")
    need(all(c >= 0 for c in coeffs.values()),
         f"V{i + 1}|face has a negative coefficient: {coeffs}")
    return [coeffs[jj] for jj in sorted(coeffs)]


@item("B03")
def b03():
    fa = face_form(0)
    # V1 does not depend on D: its D coefficient must be 0, B coefficient c
    need(fa[1] == 0, "V1|A=9/2 depends on D")
    VALUES["face_A"] = fmt(fa[0])
    fb = face_form(1)
    VALUES["face_B"] = f"{fmt(fb[0])} {fmt(fb[1])}"
    fd = face_form(2)
    VALUES["face_D"] = f"{fmt(fd[0])} {fmt(fd[1])}"


@item("B04")
def b04():
    V = V_late()
    need(sp.expand(V[0].subs(A_, 0)) == 0, "V1|A=0")
    need(sp.expand(V[1].subs(B_, 0)) == 0, "V2|B=0")
    low = sp.expand(V[2].subs(D_, 0))
    c = sp.Poly(low, A_, B_, domain="QQ")
    need(c.as_expr() == c.coeff_monomial(A_) * A_, f"V3|D=0 = {low}")
    VALUES["lower_face_D"] = fmt(c.coeff_monomial(A_))
    need(c.coeff_monomial(A_) == 11, f"V3|D=0 = {low}, printed 11 A")


def face_sign_ok(i, at, sign):
    """Exact: sign * V_i <= 0 on the closed face z_i = at of the box (sign +1
    for an upper face, -1 for a lower one).  The restriction must be affine
    in the other two coordinates; its extreme values over the face rectangle
    are then taken at the four vertices."""
    V = V_late()
    up = box_upper()
    var = (A_, B_, D_)
    others = [jj for jj in range(3) if jj != i]
    restricted = sp.Poly(sp.expand(V[i].subs(var[i], at)),
                         *[var[jj] for jj in others], domain="QQ")
    if restricted.total_degree() > 1:
        raise CheckFailure(f"V{i + 1} on face z_{i + 1} = {at} is not affine")
    for corner in itertools.product(*[(0, up[jj]) for jj in others]):
        if sign * restricted.eval(dict(zip([var[jj] for jj in others], corner))) > 0:
            return False
    return True


@item("B05")
def b05():
    up = box_upper()
    # (z_i - (Pi z)_i) V_i(Pi z) <= 0 for each coordinate i and each position
    # of z_i (below 0, inside, above u_i); Pi z then lies on the closed lower
    # face, anywhere, or on the closed upper face of coordinate i.
    upper_ok = [face_sign_ok(i, up[i], 1) for i in range(3)]
    lower_ok = [face_sign_ok(i, 0, -1) for i in range(3)]
    for pattern in itertools.product((-1, 0, 1), repeat=3):
        for i, pos in enumerate(pattern):
            if pos == 1:
                need(upper_ok[i], f"pattern {pattern}: (z_i - u_i) V_i > 0 "
                                  f"possible on face {i + 1}")
            elif pos == -1:
                need(lower_ok[i], f"pattern {pattern}: z_i V_i(Pi z) > 0 "
                                  f"possible on face {i + 1}")


@item("B06")
def b06():
    up = box_upper()
    start = (0, 1, 0)
    need(all(0 <= s < u for s, u in zip(start, up)), "(0,1,0) not below bounds")


# ------------------------------------------------------ global and theorem

@item("G01")
def g01():
    up = box_upper()
    C = B_ * D_
    cert = up[1] * (up[2] - D_) + D_ * (up[1] - B_)
    need(sp.expand(up[1] * up[2] - C - cert) == 0, "certificate identity")
    need(up[1] * up[2] == Q(33, 2), f"B D bound = {up[1] * up[2]}")
    need(sp.expand(C.subs({B_: PRINTED_CORNER[1], D_: PRINTED_CORNER[2]})) ==
         Q(33, 2), "equality at a*")


@item("G02")
def g02():
    r = sp.Symbol("r", positive=True)
    F, y, P = (sp.Function(n)(r) for n in ("F", "y", "P"))
    for fun, target in ((F, r * y / F), (y, r * sp.diff(y, r) / y),
                        (P, -(-r * sp.diff(P, r) / P))):
        dlog = sp.diff(sp.log(fun), r) * r
        dlog = dlog.subs(sp.Derivative(F, r), y)
        need(sp.simplify(dlog - target) == 0, f"d log {fun} / d log r")
    # ranges of the log-derivatives on the box: A in [0, u_A], B in [0, u_B],
    # -C in [-max BD, 0] with max BD = u_B u_D (G01); integrating over
    # [log r0, log r], 0 <= log(r/r0) <= log(R/r0), gives exponents u_A, u_B
    # and u_B u_D, which must be the printed 9/2, 7/2, 33/2
    up = box_upper()
    exps = (up[0], up[1], up[1] * up[2])
    need(exps == (Q(9, 2), Q(7, 2), Q(33, 2)),
         f"integrated exponents {exps}, printed (9/2, 7/2, 33/2)")
    r0, rr, R = sp.symbols("r0 rr R", positive=True)
    # widening from r to R: (R/r0)^e / (r/r0)^e = (R/r)^e >= 1 for e >= 0
    for e in exps:
        need(e >= 0 and sp.simplify((R / r0) ** e / (rr / r0) ** e
                                    - (R / rr) ** e) == 0, f"exponent {e}")


@item("G03")
def g03():
    C, P, P0, r, r0 = sp.symbols("C P P0 r r0", positive=True)
    cb = box_upper()[1] * box_upper()[2]
    lhs = cb * P0 / r0 - C * P / r
    cert = (cb - C) * P0 / r0 + C * (P0 - P) / r0 + C * P * (r - r0) / (r * r0)
    need(sp.simplify(lhs - cert) == 0, "certificate identity")
    need(cb == Q(33, 2), f"C bound {cb}")


@item("G04")
def g04():
    need(VERDICT.get("Q01") == "holds", "Q01 (radial eigenvalues)")
    need(LOCAL.get("hessian_at_0") is True and LOCAL.get("fs0") == 1,
         "D^2F(0) = f_s(0) I = I (L02)")


@item("G05")
def g05():
    tt = sp.Symbol("t", real=True)
    d3 = sp.diff(sp.sqrt(1 + tt ** 2), tt, 3)
    val = sp.radsimp(d3.subs(tt, 1))
    need(sp.simplify(val ** 2 - Q(9, 32)) == 0 and val != 0,
         f"third derivative at t = 1 is {val}")


# ------------------------------------------------------ observation X01

def stationary_quadratic(mm):
    """Monic Q_m(B) whose roots are the B-coordinates of the stationary
    points with A != 0, B != 0 (then A = 1 + B and V2/B = 0 fixes D), and the
    affine form a1 B + a0 = gamma B D (from V2/B = 0)."""
    g = gamma_of(mm)
    k = k_of(mm)
    V = general_V(mm, g, k)
    v2 = sp.expand(sp.cancel(V[1].subs({A_: 1 + B_}) / B_))
    pd = sp.Poly(v2, D_, domain="QQ[B]")
    need(pd.degree() == 1, f"m={mm}: V2/B is not linear in D")
    Dsol = sp.cancel(-pd.coeff_monomial(1) / pd.coeff_monomial(D_))
    num = sp.numer(sp.together(V[2].subs({A_: 1 + B_, D_: Dsol})))
    pq = sp.Poly(sp.expand(num), B_, domain="QQ")
    while not pq.is_zero and pq.eval(0) == 0:
        pq = sp.Poly(sp.cancel(pq.as_expr() / B_), B_, domain="QQ")
    lin = sp.Poly(sp.cancel(Dsol * B_), B_, domain="QQ")
    need(lin.degree() <= 1, f"m={mm}: B D is not affine in B")
    return pq.monic(), Dsol, lin


def root_gt(b, disc, sgn, tau):
    """Exact: (-b + sgn sqrt(disc))/2 > tau for rationals b, disc >= 0, tau."""
    w = 2 * tau + b
    if sgn > 0:
        return w < 0 or disc > w ** 2
    return w < 0 and disc < w ** 2


def root_lt(b, disc, sgn, tau):
    """Exact: (-b + sgn sqrt(disc))/2 < tau for rationals b, disc >= 0, tau."""
    w = 2 * tau + b
    if sgn > 0:
        return w > 0 and disc < w ** 2
    return w > 0 or disc > w ** 2


def interior_stationary(mm):
    """Exact list of real stationary points with A, B, D > 0 (as sign data)."""
    q, Dsol, lin = stationary_quadratic(mm)
    if q.degree() != 2:
        raise CheckFailure(f"m={mm}: Q_m has degree {q.degree()}")
    _, b, c = q.all_coeffs()
    disc = b ** 2 - 4 * c
    if disc < 0:
        return []
    a1 = lin.coeff_monomial(B_)
    a0 = lin.coeff_monomial(1)
    gam = gamma_of(mm)
    need(gam > 0, "gamma <= 0")
    found = []
    for sgn in ((1,) if disc == 0 else (1, -1)):
        if not root_gt(b, disc, sgn, 0):          # B > 0 (then A = 1 + B > 0)
            continue
        # D > 0 iff gamma B D = a1 B + a0 > 0 (gamma, B > 0)
        if a1 > 0:
            ok = root_gt(b, disc, sgn, -a0 / a1)
        elif a1 < 0:
            ok = root_lt(b, disc, sgn, -a0 / a1)
        else:
            ok = a0 > 0
        if ok:
            found.append(sgn)
    return found


@item("X01")
def x01():
    for mm in (8, 9):
        q, _, _ = stationary_quadratic(mm)
        need(q.degree() == 2, f"Q_{mm} is not quadratic")
        _, b, c = q.all_coeffs()
        VALUES[f"disc_m{mm}"] = fmt(b ** 2 - 4 * c)
    m_min = None
    for mm in range(1, 40):
        if interior_stationary(mm):
            m_min = mm
            break
    VALUES["m_min_interior_stationary"] = str(m_min)
    q9, D9, _ = stationary_quadratic(9)
    roots9 = sp.roots(q9.as_expr(), B_)
    need(roots9 == {Q(7, 2): 2}, f"roots of Q_9 = {roots9}")
    VALUES["corner_multiplicity"] = str(roots9[Q(7, 2)])
    point = (1 + Q(7, 2), Q(7, 2), sp.cancel(D9.subs(B_, Q(7, 2))))
    need(point == PRINTED_CORNER, f"m = 9 stationary point {point}")
    need(len(interior_stationary(9)) == 1, "a* is not the only interior point")
    late = interior_stationary(m_late())
    need(len(late) > 0, f"m={m_late()}: no real stationary point with "
                        "A, B, D > 0")
    need(m_late() == 9, "the late dimension is not 9")


# ------------------------------------------------------------------ driver

def canonical_lines():
    lines = ["family353 canonical summary v1", f"source_commit {SOURCE_COMMIT}"]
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
    args = ap.parse_args(argv)
    CONTROL = args.negative_control
    VERDICT.clear()
    VALUES.clear()
    NOTES.clear()
    LOCAL.clear()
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

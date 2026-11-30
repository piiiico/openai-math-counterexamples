#!/usr/bin/env python3
"""Independent exact checker for family 359 (metric, curvature and pinching
algebra of sections 07-09 of "A negatively pinched Kahler threefold without
bounded holomorphic coordinates", openai/math commit fd4aeeb).

Written from TASK.md and the three TeX files in tex/ only.

Methods (see NOTES.md):
  * tensor items differentiate K = lam*psi - log(1 - t0*exp(V+Vbar+phit))
    directly with sympy (Wirtinger symbols), evaluate at the origin and only
    then put t0 = x/(1+x);
  * Gram, Xi, S-contraction and model items use a hand-written complex
    number class over real sympy expressions (pairs re, im); Hermitian forms
    are P = S + iW with S real symmetric and W real antisymmetric;
  * inequalities are certified by exact identities whose right sides are
    products, quotients or sums of factors with evident signs.

No assert statements are used for verification, and no floating point.
Usage: independent_check.py [--negative-control NAME]
"""

import hashlib
import sys
from itertools import product

import sympy as sp

SOURCE_COMMIT = "fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb"
CONTROLS = (
    "fourth-derivative-5x",
    "gauge-pure-second",
    "D-coefficient-x",
    "E-equals-3h",
    "vertical-same-orientation",
    "S-contraction-2b",
)
ITEM_IDS = (
    [f"M{n:02d}" for n in range(1, 7)]
    + [f"C{n:02d}" for n in range(1, 21)]
    + [f"P{n:02d}" for n in range(1, 19)]
)

CONTROL = None
RESULTS = {}
VALUES = {}
FAIL_NOTES = {}


def note(msg):
    print(msg, file=sys.stderr)


class ItemFailure(Exception):
    pass


def need(cond, msg):
    """Explicit verification step (not assert, so python -O is identical)."""
    if not cond:
        raise ItemFailure(msg)


# ---------------------------------------------------------------------------
# exact zero tests
# ---------------------------------------------------------------------------

def is_zero(e):
    e = sp.sympify(e)
    if e == 0:
        return True
    n, _d = sp.fraction(sp.together(e))
    return sp.expand(n) == 0


def reduce_sqrt(e, r, square):
    """Reduce a polynomial expression in the symbol r modulo r**2 - square."""
    e = sp.expand(e)
    if not e.has(r):
        return e
    poly = sp.Poly(e, r)
    out = 0
    for (k,), coeff in poly.terms():
        out += coeff * square ** (k // 2) * r ** (k % 2)
    return sp.expand(out)


def is_zero_mod(e, r, square):
    """e is a rational expression in r; test e == 0 when r**2 = square."""
    e = sp.sympify(e)
    if e == 0:
        return True
    n, _d = sp.fraction(sp.together(e))
    red = reduce_sqrt(n, r, square)
    if red == 0:
        return True
    # red = a + b r with a, b free of r; both must vanish identically
    red = sp.expand(sp.together(red))
    a = red.subs(r, 0)
    b = sp.expand(red - a).coeff(r, 1)
    return is_zero(a) and is_zero(b)


def matrix_zero(M):
    return all(is_zero(M[i, j]) for i in range(M.rows) for j in range(M.cols))


def quotient_certificate(expr, num_factors, den_factors):
    """expr == prod(num_factors) / prod(den_factors) exactly."""
    rhs = sp.Mul(*num_factors) / sp.Mul(*den_factors)
    return is_zero(expr - rhs)


# ---------------------------------------------------------------------------
# hand-written complex arithmetic over real sympy expressions
# ---------------------------------------------------------------------------

class Cx:
    __slots__ = ("re", "im")

    def __init__(self, re, im=0):
        self.re = sp.sympify(re)
        self.im = sp.sympify(im)

    def __add__(self, o):
        o = _cx(o)
        return Cx(self.re + o.re, self.im + o.im)

    __radd__ = __add__

    def __sub__(self, o):
        o = _cx(o)
        return Cx(self.re - o.re, self.im - o.im)

    def __rsub__(self, o):
        return _cx(o) - self

    def __mul__(self, o):
        o = _cx(o)
        return Cx(self.re * o.re - self.im * o.im,
                  self.re * o.im + self.im * o.re)

    __rmul__ = __mul__

    def __neg__(self):
        return Cx(-self.re, -self.im)

    def conj(self):
        return Cx(self.re, -self.im)

    def abs2(self):
        return self.re ** 2 + self.im ** 2

    def expand(self):
        return Cx(sp.expand(self.re), sp.expand(self.im))

    def is_zero(self):
        return is_zero(self.re) and is_zero(self.im)


def _cx(o):
    return o if isinstance(o, Cx) else Cx(o, 0)


IU = Cx(0, 1)


def real_syms(prefix, n):
    return [sp.Symbol(f"{prefix}{k}", real=True) for k in range(n)]


def cvec(prefix, n):
    return [Cx(sp.Symbol(f"{prefix}r{a}", real=True),
               sp.Symbol(f"{prefix}i{a}", real=True)) for a in range(n)]


def herm_generic(prefix, n, support=None):
    """Generic Hermitian form P = S + iW (S symmetric, W antisymmetric),
    supported on the index set `support` (default: all)."""
    support = list(range(n)) if support is None else list(support)
    P = [[Cx(0) for _ in range(n)] for _ in range(n)]
    for ia, a in enumerate(support):
        for b in support[ia:]:
            s = sp.Symbol(f"{prefix}S{a}{b}", real=True)
            if a == b:
                P[a][a] = Cx(s, 0)
            else:
                w = sp.Symbol(f"{prefix}W{a}{b}", real=True)
                P[a][b] = Cx(s, w)
                P[b][a] = Cx(s, -w)
    return P


def herm_from_real(n, entries):
    """entries: dict (a, b) -> Cx for a <= b; fills the Hermitian rest."""
    P = [[Cx(0) for _ in range(n)] for _ in range(n)]
    for (a, b), v in entries.items():
        P[a][b] = v
        if a != b:
            P[b][a] = v.conj()
    return P


def herm_add(P, Q, alpha=1, beta=1):
    n = len(P)
    return [[P[a][b] * alpha + Q[a][b] * beta for b in range(n)] for a in range(n)]


def vert_form(n=3):
    V = [[Cx(0) for _ in range(n)] for _ in range(n)]
    V[n - 1][n - 1] = Cx(1)
    return V


def ident_horizontal(n=3):
    Id = [[Cx(0) for _ in range(n)] for _ in range(n)]
    for a in range(n - 1):
        Id[a][a] = Cx(1)
    return Id


def form(P, u, v):
    """P(u, v) = sum_{a,b} P_{a bbar} u^a conj(v^b)."""
    n = len(P)
    tot = Cx(0)
    for a in range(n):
        for b in range(n):
            tot = tot + P[a][b] * u[a] * v[b].conj()
    return tot.expand()


def gram_a(P, u1, u2):
    return sp.expand(form(P, u1, u1).re * form(P, u2, u2).re
                     - form(P, u1, u2).re ** 2)


def gram_b(P, u1, u2):
    return form(P, u1, u2).im


def gram_m(P, u1, u2, V=None):
    V = vert_form(len(P)) if V is None else V
    return sp.expand(gram_a(herm_add(P, V), u1, u2) - gram_a(P, u1, u2)
                     - gram_a(V, u1, u2))


def s_tensor(P):
    n = len(P)
    return {(a, b, c, d): P[a][b] * P[c][d] + P[a][d] * P[c][b]
            for a, b, c, d in product(range(n), repeat=4)}


def tensor_lin(terms, n):
    out = {}
    for idx in product(range(n), repeat=4):
        tot = Cx(0)
        for coeff, T in terms:
            tot = tot + T[idx] * coeff
        out[idx] = tot
    return out


def outer(u, v):
    n = len(u)
    return [[(u[a] * v[b].conj()).expand() for b in range(n)] for a in range(n)]


def contract(T, u, v, w, y):
    n = len(u)
    X = outer(u, v)
    Y = outer(w, y)
    tot = Cx(0)
    for (a, b, c, d), t in T.items():
        tot = tot + t * X[a][b] * Y[c][d]
    return tot.expand()


def H_of(T, u1, u2):
    A = contract(T, u1, u1, u2, u2)
    B = contract(T, u1, u2, u1, u2)
    return sp.expand(A.re - B.re), A.im


def xi_matrix(u1, u2):
    n = len(u1)
    return [[(u1[a] * u2[b].conj() - u2[a] * u1[b].conj()).expand()
             for b in range(n)] for a in range(n)]


def xi_contract(T, Xi):
    tot = Cx(0)
    for (a, b, c, d), t in T.items():
        tot = tot + t * Xi[a][b] * Xi[c][d]
    return tot.expand()


def generic_kahler_tensor(n, prefix):
    """Generic tensor with T_abcd = T_cbad = T_adcb and
    conj(T_abcd) = T_badc, as Cx entries over real symbols."""
    T = {}
    count = 0
    for idx in product(range(n), repeat=4):
        if idx in T:
            continue
        orbit = {idx: 0}
        stack = [idx]
        forced_real = False
        while stack:
            t = stack.pop()
            p = orbit[t]
            a, b, c, d = t
            for nt, dp in (((c, b, a, d), 0), ((a, d, c, b), 0),
                           ((b, a, d, c), 1)):
                np_ = p ^ dp
                if nt in orbit:
                    if orbit[nt] != np_:
                        forced_real = True
                else:
                    orbit[nt] = np_
                    stack.append(nt)
        name = "".join(map(str, idx))
        re = sp.Symbol(f"{prefix}r{name}", real=True)
        im = 0 if forced_real else sp.Symbol(f"{prefix}i{name}", real=True)
        count += 1
        for t, p in orbit.items():
            T[t] = Cx(re, im if p == 0 else -im)
    return T, count


# ---------------------------------------------------------------------------
# claimed tables and definitions (mutated by the controls)
# ---------------------------------------------------------------------------

X = sp.Symbol("x", positive=True)
LAM = sp.Symbol("lam", positive=True)
Q = X * (1 + X)
RQ = sp.Symbol("rq", positive=True)  # stands for sqrt(q); RQ**2 -> Q


def table_F():
    """F', F'', F''', F'''' as claimed at 08:109-112."""
    F4 = Q * (1 + 5 * X + 6 * X ** 2) if CONTROL == "fourth-derivative-5x" \
        else Q * (1 + 6 * X + 6 * X ** 2)
    return [X, Q, Q * (1 + 2 * X), F4]


def D_coefficient():
    return X if CONTROL == "D-coefficient-x" else Q


def D_matrix(h, Ginv):
    return (1 + 2 * X) * h - D_coefficient() * h * Ginv * h


def D_scalar(d):
    return (1 + 2 * X) * d - D_coefficient() * d * d / (LAM + X * d)


def s_coeff():
    """The coefficient 3 in H_{S_P} = a_P + 3 b_P^2 (08:275)."""
    return 2 if CONTROL == "S-contraction-2b" else 3


def E_factor():
    return 3 if CONTROL == "E-equals-3h" else 2


def vertical_sign():
    """The vertical orientation of the claimed equality configuration:
    u2 vertical = sign * (-i) * (...)."""
    return -1 if CONTROL == "vertical-same-orientation" else 1


# ---------------------------------------------------------------------------
# Section 07: metric
# ---------------------------------------------------------------------------

def _m_setup():
    z1, z2, w, zb1, zb2, wb = sp.symbols("z1 z2 w zb1 zb2 wb")
    lam = sp.Symbol("lam", positive=True)
    phi = sp.Function("phi")(z1, z2, zb1, zb2)
    psi = sp.Function("psi")(z1, z2, zb1, zb2)
    hol = [z1, z2, w]
    anti = [zb1, zb2, wb]
    t = sp.exp(phi) * w * wb
    K = lam * psi - sp.log(1 - t)
    Hs = sp.Matrix(3, 3, lambda a, b: sp.diff(K, hol[a], anti[b]))
    x = t / (1 - t)
    h = sp.Matrix(2, 2, lambda i, j: sp.diff(phi, hol[i], anti[j]))
    Ipsi = sp.Matrix(2, 2, lambda i, j: sp.diff(psi, hol[i], anti[j]))
    theta = [w * sp.diff(phi, z1), w * sp.diff(phi, z2), sp.Integer(1)]
    thetab = [wb * sp.diff(phi, zb1), wb * sp.diff(phi, zb2), sp.Integer(1)]
    return dict(z1=z1, z2=z2, w=w, zb1=zb1, zb2=zb2, wb=wb, lam=lam, phi=phi,
                psi=psi, hol=hol, anti=anti, t=t, K=K, Hs=Hs, x=x, h=h,
                Ipsi=Ipsi, theta=theta, thetab=thetab)


_MS = {}


def ms():
    if not _MS:
        _MS.update(_m_setup())
    return _MS


def item_M01():
    m = ms()
    G = m["lam"] * m["Ipsi"] + m["x"] * m["h"]
    coef = sp.exp(m["phi"]) / (1 - m["t"]) ** 2
    for a in range(3):
        for b in range(3):
            claim = coef * m["theta"][a] * m["thetab"][b]
            if a < 2 and b < 2:
                claim += G[a, b]
            need(is_zero(m["Hs"][a, b] - claim), f"Hessian entry {a}{b}")


def item_M02():
    m = ms()
    t, x = m["t"], m["x"]
    q = x * (1 + x)
    need(is_zero(q - t / (1 - t) ** 2), "q = t/(1-t)^2")
    s = m["phi"] + sp.log(m["w"]) + sp.log(m["wb"])
    ds = [sp.diff(s, v) for v in m["hol"]]
    dsb = [sp.diff(s, v) for v in m["anti"]]
    for a in range(3):
        need(is_zero(ds[a] - m["theta"][a] / m["w"]), "ds = theta/w")
        need(is_zero(dsb[a] - m["thetab"][a] / m["wb"]), "dsbar")
    for a in range(3):
        for b in range(3):
            claim = q * ds[a] * dsb[b]
            if a < 2 and b < 2:
                claim += m["lam"] * m["Ipsi"][a, b] + x * m["h"][a, b]
            need(is_zero(m["Hs"][a, b] - claim), "log form")


def item_M03():
    m = ms()
    H0 = m["Hs"].subs({m["w"]: 0, m["wb"]: 0})
    for a in range(3):
        for b in range(3):
            if a < 2 and b < 2:
                claim = m["lam"] * m["Ipsi"][a, b]
            elif a == 2 and b == 2:
                claim = sp.exp(m["phi"])
            else:
                claim = 0
            need(is_zero(H0[a, b] - claim), f"axis entry {a}{b}")


def item_M04():
    m = ms()
    t, phi, w, wb = m["t"], m["phi"], m["w"], m["wb"]
    f = -sp.log(1 - t)
    alpha = [sp.diff(f, v) for v in m["hol"]]
    alphab = [sp.diff(f, v) for v in m["anti"]]
    kappa = sp.exp(phi) * wb / (1 - t)
    kappab = sp.exp(phi) * w / (1 - t)
    for a in range(3):
        need(is_zero(alpha[a] - kappa * m["theta"][a]), "d[-log(1-t)]")
        need(is_zero(alphab[a] - kappab * m["thetab"][a]), "dbar")
    c = sp.exp(phi) / (1 - t) ** 2
    y = [0, 0, kappab / c]
    Hs = m["Hs"]
    # y solves H^T y = alphabar, so |alpha|^2 = alpha^T (H^T)^{-1} alphabar
    for b in range(3):
        need(is_zero(sum(Hs[a, b] * y[a] for a in range(3)) - alphab[b]),
             "H^T y = alphabar")
    need(is_zero(sum(alpha[a] * y[a] for a in range(3)) - t), "norm = t")
    # H generically invertible: exact rational sample
    sub = {}
    for d in Hs.atoms(sp.Derivative):
        sub[d] = sp.Rational(len(sub) + 2, 7)
    det = Hs.det().xreplace(sub).xreplace({phi: 0, m["psi"]: 0})
    det = det.xreplace({w: sp.Rational(1, 2), wb: sp.Rational(1, 3),
                        m["lam"]: 3})
    need(sp.nsimplify(det) != 0 and sp.simplify(det) != 0, "invertible")


def item_M05():
    z1, z2, zb1, zb2 = sp.symbols("z1 z2 zb1 zb2")
    hol, anti = [z1, z2], [zb1, zb2]
    psi = -sp.log(1 - z1 * zb1 - z2 * zb2)
    I2 = sp.Matrix(2, 2, lambda i, j: sp.diff(psi, hol[i], anti[j]))
    Iinv = I2.inv()
    al = [sp.diff(psi, v) for v in hol]
    alb = [sp.diff(psi, v) for v in anti]
    norm = sum(al[a] * Iinv[b, a] * alb[b] for a in range(2) for b in range(2))
    need(is_zero(norm - (z1 * zb1 + z2 * zb2)), "|dpsi|^2 = |z|^2")


def item_M06():
    for n in (1, 2):
        H = herm_generic("g", n)
        Xx = real_syms("Xx", n)
        Xy = real_syms("Xy", n)
        u = [Cx(Xx[a], Xy[a]) for a in range(n)]
        Qf = 2 * form(H, u, u).re
        Xall = Xx + Xy
        Greal = sp.Matrix(2 * n, 2 * n,
                          lambda i, j: sp.diff(Qf, Xall[i], Xall[j]) / 2)
        fx = real_syms("fx", n)
        fy = real_syms("fy", n)
        df = sp.Matrix(fx + fy)
        lhs = (df.T * Greal.inv() * df)[0, 0]
        # complex inverse of H = S + iW via the real block matrix
        S = sp.Matrix(n, n, lambda a, b: H[a][b].re)
        W = sp.Matrix(n, n, lambda a, b: H[a][b].im)
        blk = sp.BlockMatrix([[S, -W], [W, S]]).as_explicit().inv()
        Hinv = [[Cx(blk[a, b], blk[n + a, b]) for b in range(n)]
                for a in range(n)]
        # check it is the inverse
        for a in range(n):
            for b in range(n):
                tot = Cx(0)
                for c in range(n):
                    tot = tot + H[a][c] * Hinv[c][b]
                need(Cx(tot.re - (1 if a == b else 0), tot.im).is_zero(),
                     "complex inverse")
        al = [Cx(fx[a] / 2, -fy[a] / 2) for a in range(n)]
        tot = Cx(0)
        for a in range(n):
            for b in range(n):
                tot = tot + al[a] * Hinv[b][a] * al[b].conj()
        need(is_zero(tot.im), "dual norm real")
        need(is_zero(lhs - 2 * tot.re), f"gradient convention n={n}")


# ---------------------------------------------------------------------------
# Section 08: curvature (direct differentiation engine)
# ---------------------------------------------------------------------------

def _gauge_phit(z, zb, extra_pure_second):
    """phit with the gauge of 08:24-37: no constant, linear or pure second
    terms; mixed Hessian h; jets A, Abar, B; generic pure cubic terms.
    Each coefficient equals the corresponding partial derivative at 0."""
    syms = {}

    def mono(hi, ai):
        e = sp.Integer(1)
        for k in set(hi):
            e *= z[k] ** hi.count(k) / sp.factorial(hi.count(k))
        for k in set(ai):
            e *= zb[k] ** ai.count(k) / sp.factorial(ai.count(k))
        return e

    phit = 0
    h = sp.Matrix(2, 2, lambda i, j: sp.Symbol(f"h{i+1}{j+1}"))
    for i in range(2):
        for j in range(2):
            phit += h[i, j] * mono((i,), (j,))
    A, Ab, B = {}, {}, {}
    for i in range(2):
        for k in range(i, 2):
            for j in range(2):
                s = sp.Symbol(f"A{i+1}{k+1}_{j+1}")
                A[(i, k, j)] = A[(k, i, j)] = s
                phit += s * mono((i, k), (j,))
    for i in range(2):
        for j in range(2):
            for l in range(j, 2):
                s = sp.Symbol(f"Ab{i+1}_{j+1}{l+1}")
                Ab[(i, j, l)] = Ab[(i, l, j)] = s
                phit += s * mono((i,), (j, l))
    for i in range(2):
        for k in range(i, 2):
            for j in range(2):
                for l in range(j, 2):
                    s = sp.Symbol(f"B{i+1}{k+1}_{j+1}{l+1}")
                    for ii, kk in ((i, k), (k, i)):
                        for jj, ll in ((j, l), (l, j)):
                            B[(ii, kk, jj, ll)] = s
                    phit += s * mono((i, k), (j, l))
    for i in range(2):
        for k in range(i, 2):
            for m in range(k, 2):
                phit += sp.Symbol(f"c{i+1}{k+1}{m+1}") * mono((i, k, m), ())
                phit += sp.Symbol(f"cb{i+1}{k+1}{m+1}") * mono((), (i, k, m))
    if extra_pure_second:
        for i in range(2):
            for k in range(i, 2):
                phit += sp.Symbol(f"p{i+1}{k+1}") * mono((i, k), ())
                phit += sp.Symbol(f"pb{i+1}{k+1}") * mono((), (i, k))
    syms.update(h=h, A=A, Ab=Ab, B=B)
    return phit, syms


class DerivEngine:
    """Derivatives of a potential at the origin, by direct sympy
    differentiation with a cache keyed by sorted variable-index tuples."""

    def __init__(self, funcs, variables, zero):
        self.funcs = funcs          # list of (coefficient, expression)
        self.vars = variables
        self.zero = zero
        self.cache = [dict() for _ in funcs]
        self.vals = {}

    def _d(self, fi, key):
        c = self.cache[fi]
        if key in c:
            return c[key]
        if not key:
            r = self.funcs[fi][1]
        else:
            r = sp.diff(self._d(fi, key[:-1]), self.vars[key[-1]])
        c[key] = r
        return r

    def at0(self, key, post):
        key = tuple(sorted(key))
        if key not in self.vals:
            tot = 0
            for fi, (coef, _e) in enumerate(self.funcs):
                tot += coef * self._d(fi, key).xreplace(self.zero)
            self.vals[key] = sp.cancel(post(tot))
        return self.vals[key]


def curvature_coord(engine, post, n=3):
    """R_{a bbar c dbar} = -K_{ac bbar dbar} + g^{p ebar} K_{ac ebar} K_{p bbar dbar}
    with sum_p g^{p ebar} g_{p jbar} = delta_{ej}, i.e. g^{p ebar} = (g^{-1})_{e p}."""
    H = lambda a: a
    A = lambda b: n + b
    g = sp.Matrix(n, n, lambda a, b: engine.at0((H(a), A(b)), post))
    ginv = g.inv()
    K21 = {(a, c, e): engine.at0((H(a), H(c), A(e)), post)
           for a, c, e in product(range(n), repeat=3)}
    K12 = {(p, b, d): engine.at0((H(p), A(b), A(d)), post)
           for p, b, d in product(range(n), repeat=3)}
    R = {}
    for a, b, c, d in product(range(n), repeat=4):
        tot = -engine.at0((H(a), H(c), A(b), A(d)), post)
        for p in range(n):
            for e in range(n):
                tot += ginv[e, p] * K21[(a, c, e)] * K12[(p, b, d)]
        R[(a, b, c, d)] = tot
    return g, K21, K12, R


_TE = {}


def tensor_engine():
    if _TE:
        return _TE
    z1, z2, Vv, zb1, zb2, Vb = sp.symbols("z1 z2 V zb1 zb2 Vb")
    t0 = sp.Symbol("t0", positive=True)
    z, zb = [z1, z2, Vv], [zb1, zb2, Vb]
    phit, syms = _gauge_phit(z, zb, CONTROL == "gauge-pure-second")
    psi = -sp.log(1 - z1 * zb1 - z2 * zb2)
    KF = -sp.log(1 - t0 * sp.exp(Vv + Vb + phit))
    zero = {v: 0 for v in z + zb}
    post = lambda e: e.subs(t0, X / (1 + X))
    eng = DerivEngine([(LAM, psi), (1, KF)], z + zb, zero)
    g, K21, K12, R = curvature_coord(eng, post)
    psi_eng = DerivEngine([(1, psi)], z + zb, zero)
    _TE.update(eng=eng, psi_eng=psi_eng, g=g, K21=K21, K12=K12, R=R, post=post,
               **syms)
    return _TE


def S_of_matrix(P, a, b, c, d):
    return P[a][b] * P[c][d] + P[a][d] * P[c][b]


def SI(a, b, c, d):
    I3 = [[1 if (i == j and i < 2) else 0 for j in range(3)] for i in range(3)]
    return S_of_matrix(I3, a, b, c, d)


def item_C01():
    s = sp.Symbol("s")
    F = -sp.log(1 - sp.exp(s))
    ders = []
    cur = F
    for _k in range(4):
        cur = sp.diff(cur, s)
        ders.append(cur)
    vals = [sp.cancel(d.subs(s, sp.log(X / (1 + X)))) for d in ders]
    VALUES["F3_over_q"] = sp.Poly(sp.cancel(vals[2] / Q), X).all_coeffs()[::-1]
    VALUES["F4_over_q"] = sp.Poly(sp.cancel(vals[3] / Q), X).all_coeffs()[::-1]
    tab = table_F()
    for k in range(4):
        need(is_zero(vals[k] - tab[k]), f"F^({k+1})")


def item_C02():
    te = tensor_engine()
    pe = te["psi_eng"]
    post = lambda e: e
    for a, b in product(range(2), repeat=2):
        need(is_zero(pe.at0((a, 3 + b), post) - (1 if a == b else 0)), "Hess")
    for a, c, e in product(range(2), repeat=3):
        need(is_zero(pe.at0((a, c, 3 + e), post)), "(2,1)")
        need(is_zero(pe.at0((a, 3 + c, 3 + e), post)), "(1,2)")
    for a, c, b, d in product(range(2), repeat=4):
        need(is_zero(pe.at0((a, c, 3 + b, 3 + d), post) - SI(a, b, c, d)),
             "(2,2) = S_I")


def item_C03():
    te = tensor_engine()
    T1, T2, T3, _T4 = table_F()
    h, A, Ab = te["h"], te["A"], te["Ab"]
    K21, K12 = te["K21"], te["K12"]
    v = 2
    for a, c, e in product(range(3), repeat=3):
        nv = (a == v) + (c == v)
        if nv == 0 and e < 2:
            claim = T1 * A[(a, c, e)]
        elif nv == 1 and e < 2:
            i = a if a < 2 else c
            claim = T2 * h[i, e]
        elif nv == 2 and e == v:
            claim = T3
        else:
            claim = 0
        need(is_zero(K21[(a, c, e)] - claim), f"K_{a}{c}bar{e}")
    for p, b, d in product(range(3), repeat=3):
        nv = (b == v) + (d == v)
        if nv == 0 and p < 2:
            claim = T1 * Ab[(p, b, d)]
        elif nv == 1 and p < 2:
            j = b if b < 2 else d
            claim = T2 * h[p, j]
        elif nv == 2 and p == v:
            claim = T3
        else:
            claim = 0
        need(is_zero(K12[(p, b, d)] - claim), f"K_{p}bar{b}{d}")


def item_C04():
    te = tensor_engine()
    T1, T2, T3, T4 = table_F()
    h, A, Ab, B = te["h"], te["A"], te["Ab"], te["B"]
    eng, post = te["eng"], te["post"]
    v = 2
    hm = [[h[i, j] for j in range(2)] for i in range(2)]
    for a, c, b, d in product(range(3), repeat=4):
        nh = (a == v) + (c == v)
        na = (b == v) + (d == v)
        if nh == 0 and na == 0:
            claim = (LAM * SI(a, b, c, d) + T1 * B[(a, c, b, d)]
                     + T2 * S_of_matrix(hm, a, b, c, d))
        elif nh == 0 and na == 1:
            j = b if b < 2 else d
            claim = T2 * A[(a, c, j)]
        elif nh == 1 and na == 0:
            i = a if a < 2 else c
            claim = T2 * Ab[(i, b, d)]
        elif nh == 1 and na == 1:
            i = a if a < 2 else c
            j = b if b < 2 else d
            claim = T3 * h[i, j]
        elif nh == 2 and na == 2:
            claim = T4
        else:
            claim = 0
        val = eng.at0((a, c, 3 + b, 3 + d), post)
        need(is_zero(val - claim), f"K_{a}{c}bar{b}{d}")


def item_C05():
    _T1, T2, T3, T4 = table_F()
    need(is_zero(-T4 + T3 ** 2 / T2 + 2 * Q ** 2), "-F4 + F3^2/q = -2q^2")
    te = tensor_engine()
    need(is_zero(te["R"][(2, 2, 2, 2)] + 2 * Q ** 2), "computed unnormalized")


def _frame_data():
    te = tensor_engine()
    h = te["h"]
    G = LAM * sp.eye(2) + X * h
    Ginv = G.inv()
    return te, h, G, Ginv


def norm_R(R, idx):
    k = sum(1 for i in idx if i == 2)
    return R[idx], k


def item_C06():
    te, h, G, Ginv = _frame_data()
    R = te["R"]
    g = te["g"]
    for a, b in product(range(3), repeat=2):
        if a < 2 and b < 2:
            claim = G[a, b]
        elif a == 2 and b == 2:
            claim = Q
        else:
            claim = 0
        need(is_zero(g[a, b] - claim), "metric blocks")
    D = D_matrix(h, Ginv)
    stated = -(1 + 2 * X) * h + Q * h * Ginv * h
    for i, j in product(range(2), repeat=2):
        val = R[(i, j, 2, 2)] / Q
        need(is_zero(val - stated[i, j]), "R_{i jbar 0 0bar} formula")
        need(is_zero(val + D[i, j]), "R_{i jbar 0 0bar} = -D")
    for i, k in product(range(2), repeat=2):
        need(is_zero(R[(i, 2, k, 2)]), "R_{i 0bar k 0bar}")
    for i in range(2):
        need(is_zero(R[(i, 2, 2, 2)]), "R_{i 0bar 0 0bar}")
    r0 = sp.cancel(R[(2, 2, 2, 2)] / Q ** 2)
    VALUES["R0000"] = [r0]
    _T1, T2, T3, T4 = table_F()
    claimed = sp.cancel((-T4 + T3 ** 2 / T2) / Q ** 2)
    need(is_zero(r0 + 2), "R0000 = -2")
    need(is_zero(r0 - claimed), "R0000 matches the table derivation")


def _T4_T3(te, h, Ginv):
    A, Ab, B = te["A"], te["Ab"], te["B"]
    M = Ginv.T  # M[p, e] = g^{p ebar}

    def T4(i, j, k, l):
        tot = -X * B[(i, k, j, l)]
        for p in range(2):
            for e in range(2):
                tot += X ** 2 * M[p, e] * A[(i, k, e)] * Ab[(p, j, l)]
        return tot

    def T3hol(i, k, j):  # (T3)_{i jbar k 0bar}
        tot = -A[(i, k, j)]
        for p in range(2):
            for e in range(2):
                tot += X * M[p, e] * A[(i, k, e)] * h[p, j]
        return RQ * tot

    def T3anti(a, b, d):  # (T3)_{a bbar 0 dbar}
        tot = -Ab[(a, b, d)]
        for p in range(2):
            for e in range(2):
                tot += X * M[p, e] * h[a, e] * Ab[(p, b, d)]
        return RQ * tot

    return T4, T3hol, T3anti


def item_C07():
    te, h, G, Ginv = _frame_data()
    R = te["R"]
    T4, _, _ = _T4_T3(te, h, Ginv)
    hm = [[h[i, j] for j in range(2)] for i in range(2)]
    for i, j, k, l in product(range(2), repeat=4):
        claim = -LAM * SI(i, j, k, l) - Q * S_of_matrix(hm, i, j, k, l) \
            + T4(i, j, k, l)
        need(is_zero(R[(i, j, k, l)] - claim), "four-horizontal")


def item_C08():
    te, h, G, Ginv = _frame_data()
    R = te["R"]
    _, T3hol, T3anti = _T4_T3(te, h, Ginv)
    for i, j, k in product(range(2), repeat=3):
        # normalized R_{i jbar k 0bar} = R_coord / sqrt(q)
        need(is_zero_mod(R[(i, j, k, 2)] - RQ * T3hol(i, k, j), RQ, Q),
             "T3 i jbar k 0bar")
    for a, b, d in product(range(2), repeat=3):
        need(is_zero_mod(R[(a, b, 2, d)] - RQ * T3anti(a, b, d), RQ, Q),
             "T3 a bbar 0 dbar")


def rhs_tensor(te, h, Ginv, x_val=None):
    """Normalized components of
    -lam S_I - q S_h - kV S_V - (S_{D+V} - S_D - S_V) + T4 + T3."""
    T4, T3hol, T3anti = _T4_T3(te, h, Ginv)
    D = D_matrix(h, Ginv)
    _T1, T2, T3, T4c = table_F()
    # vertical coefficient as derived in the TeX from the table (08:170-174)
    kV = sp.cancel(-(-T4c + T3 ** 2 / T2) / (2 * Q ** 2))
    Hm = [[h[i, j] if (i < 2 and j < 2) else 0 for j in range(3)]
          for i in range(3)]
    Dm = [[D[i, j] if (i < 2 and j < 2) else 0 for j in range(3)]
          for i in range(3)]
    Vm = [[1 if (i == 2 and j == 2) else 0 for j in range(3)] for i in range(3)]
    DVm = [[Dm[i][j] + Vm[i][j] for j in range(3)] for i in range(3)]
    out = {}
    for idx in product(range(3), repeat=4):
        a, b, c, d = idx
        val = (-LAM * SI(a, b, c, d) - Q * S_of_matrix(Hm, a, b, c, d)
               - kV * S_of_matrix(Vm, a, b, c, d)
               - (S_of_matrix(DVm, a, b, c, d) - S_of_matrix(Dm, a, b, c, d)
                  - S_of_matrix(Vm, a, b, c, d)))
        verts = [p for p in range(4) if idx[p] == 2]
        if not verts:
            val += T4(a, b, c, d)
        elif len(verts) == 1:
            p = verts[0]
            if p == 3:
                val += T3hol(a, c, b)
            elif p == 1:
                val += T3hol(a, c, d)
            elif p == 2:
                val += T3anti(a, b, d)
            else:
                val += T3anti(c, b, d)
        out[idx] = val
    return out


def item_C09():
    te, h, G, Ginv = _frame_data()
    R = te["R"]
    rhs = rhs_tensor(te, h, Ginv)
    count = 0
    bad = []
    for idx in product(range(3), repeat=4):
        k = sum(1 for i in idx if i == 2)
        scale = Q ** (k // 2) * RQ ** (k % 2)
        if not is_zero_mod(R[idx] - scale * rhs[idx], RQ, Q):
            bad.append(idx)
        count += 1
    VALUES["tensor_components"] = [count]
    need(not bad, f"components differ: {bad[:6]}")
    need(count == 81, "81 components")


def item_C10():
    d = sp.Symbol("d", nonnegative=True)
    ratio = sp.cancel(D_scalar(d) / d)
    frac = X * (1 + X) * d / (LAM + X * d)
    need(is_zero(ratio - (1 + 2 * X - frac)), "D/h on eigendirection")
    # frac >= 0: product of x, 1+x, d over lam + x d
    need(quotient_certificate(frac, [X, 1 + X, d], [LAM + X * d]), "frac sign")
    need(quotient_certificate(X - frac, [X, LAM - d], [LAM + X * d]),
         "x - frac = x(lam-d)/(lam+xd)")
    # hence ratio - (1+x) = x - frac >= 0 and (1+2x) - ratio = frac >= 0
    need(is_zero((ratio - (1 + X)) - (X - frac)), "lower bound")
    need(is_zero((1 + 2 * X - ratio) - frac), "upper bound")
    h = sp.Matrix(2, 2, sp.symbols("k11 k12 k21 k22"))
    G = LAM * sp.eye(2) + X * h
    Ginv = G.inv()
    D = D_matrix(h, Ginv)
    need(matrix_zero(D - (1 + X) * h - X * h * Ginv * (LAM * sp.eye(2) - h)),
         "D - (1+x)h")
    need(matrix_zero((1 + 2 * X) * h - D - Q * h * Ginv * h), "(1+2x)h - D")


def item_C11():
    c, d = sp.symbols("c d", positive=True)
    need(quotient_certificate(X / c - X ** 2 / (LAM + c * X), [LAM, X],
                              [c, LAM + c * X]), "x/c - x^2/(lam+cx)")
    # eigenvalue 1/(lam + x d) of G^{-1} on an h-eigendirection with d >= c
    need(quotient_certificate(1 / (LAM + c * X) - 1 / (LAM + d * X),
                              [X, d - c], [LAM + c * X, LAM + d * X]),
         "1/(lam+cx) is the largest eigenvalue")


def item_C12():
    T, _n = generic_kahler_tensor(3, "T")
    u1, u2 = cvec("u", 3), cvec("v", 3)
    H, im1 = H_of(T, u1, u2)
    need(is_zero(im1), "T_{u1 u1bar u2 u2bar} real")
    rhs = xi_contract(T, xi_matrix(u1, u2))
    need(is_zero(rhs.im), "Xi contraction real")
    need(is_zero(H + rhs.re / 2), "H_T = -1/2 T Xi Xi")


def item_C13():
    P = herm_generic("P", 3)
    u1, u2 = cvec("u", 3), cvec("v", 3)
    H, im1 = H_of(s_tensor(P), u1, u2)
    need(is_zero(im1), "real")
    cP = form(P, u1, u2)
    mid = (form(P, u1, u1).re * form(P, u2, u2).re + cP.abs2()
           - 2 * (cP * cP).re)
    need(is_zero(H - mid), "H_{S_P} = P11 P22 + |c|^2 - 2 Re c^2")
    need(is_zero(mid - gram_a(P, u1, u2) - s_coeff() * gram_b(P, u1, u2) ** 2),
         "= a_P + 3 b_P^2")


def item_C14():
    V = vert_form(3)
    u1, u2 = cvec("u", 3), cvec("v", 3)
    need(is_zero(gram_a(V, u1, u2) - gram_b(V, u1, u2) ** 2), "a_V = b_V^2")
    P = herm_generic("P", 3)
    for u in (u1, u2):
        need(is_zero(form(P, u, u).im), "P(u,u) real")
    c = form(P, u1, u2)
    need(is_zero(gram_a(P, u1, u2) - gram_b(P, u1, u2) ** 2
                 - (form(P, u1, u1).re * form(P, u2, u2).re - c.abs2())),
         "a_P - b_P^2")
    # Cauchy-Schwarz for PSD P = sum_k l_k l_k^*: Lagrange identity
    al, be = cvec("al", 3), cvec("be", 3)
    na = sum(z.abs2() for z in al)
    nb = sum(z.abs2() for z in be)
    ip = Cx(0)
    for k in range(3):
        ip = ip + al[k] * be[k].conj()
    sos = 0
    for k in range(3):
        for l in range(k + 1, 3):
            sos += (al[k] * be[l] - al[l] * be[k]).abs2()
    need(is_zero(na * nb - ip.abs2() - sos), "Lagrange identity")


def item_C15():
    P = herm_generic("P", 3, support=(0, 1))
    V = vert_form(3)
    u = [cvec("u", 3), cvec("v", 3)]
    A = sp.Matrix(2, 2, lambda i, j: form(P, u[i], u[j]).re)
    B = sp.Matrix(2, 2, lambda i, j: form(V, u[i], u[j]).re)
    need(is_zero(A[0, 1] - A[1, 0]) and is_zero(B[0, 1] - B[1, 0]), "symmetric")
    need(is_zero(gram_a(P, u[0], u[1]) - A.det()), "a_P = det A")
    need(is_zero(gram_a(V, u[0], u[1]) - B.det()), "a_V = det B")
    need(is_zero(gram_m(P, u[0], u[1], V) - (A.adjugate() * B).trace()),
         "m_P = tr(adj A B)")
    c11, c12, c22 = sp.symbols("c11 c12 c22", real=True)
    C = sp.Matrix([[c11, c12], [c12, c22]])
    need(is_zero(C.trace() ** 2 - 4 * C.det() - ((c11 - c22) ** 2 + 4 * c12 ** 2)),
         "(tr C)^2 - 4 det C")
    a = sp.Matrix(2, 2, sp.symbols("a11 a12 a21 a22"))
    b = sp.Matrix(2, 2, sp.symbols("b11 b12 b21 b22"))
    need(is_zero(a.det() * (a.inv() * b).trace() - (a.adjugate() * b).trace()),
         "det(A) tr(A^-1 B)")


def item_C16():
    u1, u2 = cvec("u", 3), cvec("v", 3)
    Xi = xi_matrix(u1, u2)
    Id, V = ident_horizontal(3), vert_form(3)
    aI, bI = gram_a(Id, u1, u2), gram_b(Id, u1, u2)
    bV = gram_b(V, u1, u2)
    mI = gram_m(Id, u1, u2, V)
    nHH = sum(Xi[i][j].abs2() for i in range(2) for j in range(2))
    nH0 = sum(Xi[i][2].abs2() for i in range(2))
    nmix = nH0 + sum(Xi[2][i].abs2() for i in range(2))
    need(is_zero(nHH - 2 * (aI + bI ** 2)), "||Xi_HH||^2")
    need(is_zero(nH0 - (mI + 2 * bI * bV)), "||Xi_H0||^2")
    need(is_zero(nmix - 2 * (mI + 2 * bI * bV)), "||Xi_mix||^2")
    lag = (u1[0] * u2[1] - u1[1] * u2[0]).abs2()
    need(is_zero(aI - bI ** 2 - lag), "a_I - b_I^2 Lagrange")
    # the inequalities of 08:362-364: a_I - b_I^2 >= 0 (above) and
    # m_I - 2 b_I b_V = sum_i |u1_i u2_0 - u2_i u1_0|^2 >= 0
    sos = sum((u1[i] * u2[2] - u2[i] * u1[2]).abs2() for i in range(2))
    need(is_zero(mI - 2 * bI * bV - sos), "m_I - 2 b_I b_V SOS")


def item_C17():
    V = vert_form(3)
    Dh = herm_generic("D", 3, support=(0, 1))
    u1, u2 = cvec("u", 3), cvec("v", 3)
    H, im = H_of(s_tensor(V), u1, u2)
    k3 = s_coeff()
    need(is_zero(im) and is_zero(H - (1 + k3) * gram_a(V, u1, u2)),
         "H_{S_V} = 4a_V")
    SDV = s_tensor(herm_add(Dh, V))
    T = tensor_lin([(1, SDV), (-1, s_tensor(Dh)), (-1, s_tensor(V))], 3)
    H, im = H_of(T, u1, u2)
    need(is_zero(im), "real")
    need(is_zero(H - gram_m(Dh, u1, u2, V)
                 - 2 * k3 * gram_b(Dh, u1, u2) * gram_b(V, u1, u2)),
         "H = m_D + 6 b_D b_V")


def item_C18():
    V = vert_form(3)
    Id = ident_horizontal(3)
    h = herm_generic("h", 3, support=(0, 1))
    Dh = herm_generic("D", 3, support=(0, 1))
    lam, q = sp.symbols("Lam qq", positive=True)
    u1, u2 = cvec("u", 3), cvec("v", 3)
    SV = s_tensor(V)
    T = tensor_lin([(-lam, s_tensor(Id)), (-q, s_tensor(h)), (-1, SV),
                    (-1, s_tensor(herm_add(Dh, V))), (1, s_tensor(Dh)), (1, SV)],
                   3)
    H, im = H_of(T, u1, u2)
    need(is_zero(im), "real")
    a = lambda P: gram_a(P, u1, u2)
    b = lambda P: gram_b(P, u1, u2)
    k3 = s_coeff()
    claim = -(lam * (a(Id) + k3 * b(Id) ** 2) + q * (a(h) + k3 * b(h) ** 2)
              + (1 + k3) * a(V) + gram_m(Dh, u1, u2, V) + 2 * k3 * b(Dh) * b(V))
    need(is_zero(H - claim), "negative numerator")


def item_C19():
    z1, z2, W, zb1, zb2, Wb = sp.symbols("z1 z2 W zb1 zb2 Wb")
    z, zb = [z1, z2, W], [zb1, zb2, Wb]
    phit, syms = _gauge_phit(z, zb, CONTROL == "gauge-pure-second")
    psi = -sp.log(1 - z1 * zb1 - z2 * zb2)
    KF = -sp.log(1 - sp.exp(phit) * W * Wb)
    eng = DerivEngine([(LAM, psi), (1, KF)], z + zb, {v: 0 for v in z + zb})
    post = lambda e: e
    g, K21, K12, R = curvature_coord(eng, post)
    need(matrix_zero(g - sp.diag(LAM, LAM, 1)), "metric diag(lam I, 1)")
    need(all(is_zero(v) for v in K21.values()), "third derivatives (2,1)")
    need(all(is_zero(v) for v in K12.values()), "third derivatives (1,2)")
    h = syms["h"]
    Hm = [[h[i, j] if (i < 2 and j < 2) else 0 for j in range(3)]
          for i in range(3)]
    Vm = [[1 if (i == 2 and j == 2) else 0 for j in range(3)] for i in range(3)]
    HVm = [[Hm[i][j] + Vm[i][j] for j in range(3)] for i in range(3)]
    for idx in product(range(3), repeat=4):
        a, b, c, d = idx
        nver = sum(1 for i in idx if i == 2)
        if nver == 0:
            claim = -LAM * SI(a, b, c, d)
        elif nver == 4:
            claim = -2
        elif nver == 2 and (a == 2) + (c == 2) == 1:
            # R_{i jbar 0 0bar} = -h and its Kahler-symmetry images
            i = a if a < 2 else c
            j = b if b < 2 else d
            claim = -h[i, j]
        else:
            claim = 0
        need(is_zero(R[idx] - claim), f"zero-section R{idx}")
        # cross-check with the x = 0 specialization of the tensor identity
        spec = (-LAM * SI(a, b, c, d) - S_of_matrix(Vm, a, b, c, d)
                - (S_of_matrix(HVm, a, b, c, d) - S_of_matrix(Hm, a, b, c, d)
                   - S_of_matrix(Vm, a, b, c, d)))
        need(is_zero(R[idx] - spec), "x=0 specialization")
    VALUES["zero_section_R0000"] = [sp.cancel(R[(2, 2, 2, 2)] / g[2, 2] ** 2)]


def item_C20():
    a, b = sp.symbols("a b", real=True)
    E = 2 / (1 - a ** 2 - b ** 2) ** 2
    f = sp.log(E) / 2
    K = sp.cancel(-(sp.diff(f, a, 2) + sp.diff(f, b, 2)) / E)
    need(is_zero(K + 2), "Gaussian curvature -2")
    VALUES["disk_curvature"] = [K]
    w, wb = sp.symbols("w wb")
    Kp = -sp.log(1 - w * wb)
    g = sp.diff(Kp, w, wb)
    Rc = -sp.diff(Kp, w, w, wb, wb) + sp.diff(Kp, w, w, wb) * sp.diff(Kp, w, wb, wb) / g
    Rn = sp.cancel(Rc / g ** 2)
    need(is_zero(Rn + 2), "normalized complex component -2")
    T = {(0, 0, 0, 0): Cx(Rn)}
    u1, u2 = [Cx(1)], [IU]
    H, im = H_of(T, u1, u2)
    ghat = [[Cx(1)]]
    aa = gram_a(ghat, u1, u2)
    need(is_zero(im) and aa != 0, "area")
    need(is_zero(H / (2 * aa) + 2), "H_R/(2a) = -2 on u2 = i u1")


# ---------------------------------------------------------------------------
# Section 09: pinching
# ---------------------------------------------------------------------------

def _model_terms(h, E, u1, u2):
    V = vert_form(3)
    a = lambda P: gram_a(P, u1, u2)
    b = lambda P: gram_b(P, u1, u2)
    return [sp.expand(a(h) + 3 * b(h) ** 2), 4 * a(V), gram_m(E, u1, u2, V),
            sp.expand(6 * b(E) * b(V))]


def item_P01():
    Id = ident_horizontal(3)
    ef = E_factor()
    E = [[Id[i][j] * ef for j in range(3)] for i in range(3)]
    u1 = [Cx(1), Cx(0), Cx(1)]
    u2 = [IU, Cx(0), IU * (-vertical_sign())]
    terms = _model_terms(Id, E, u1, u2)
    VALUES["model_terms"] = terms
    need(all(is_zero(t - c) for t, c in zip(terms, [4, 4, 4, -12])), "terms")
    need(is_zero(sum(terms)), "sum 0")
    Xi = xi_matrix(u1, u2)
    need(all(Xi[i][2].is_zero() and Xi[2][i].is_zero() for i in range(2)),
         "Xi_mix = 0")


def item_P02():
    tau, beta = sp.symbols("tau beta", real=True)
    need(is_zero(((2 - beta) * (1 + tau) - (1 - tau)) / 2
                 - ((1 + 3 * tau) / 2 - beta * (1 + tau) / 2)), "P02")


def item_P03():
    tau = sp.Symbol("tau", real=True)
    diff = 1 + 3 * tau ** 2 - ((1 + 3 * tau) / 2) ** 2
    need(is_zero(diff - sp.Rational(3, 4) * (1 - tau) ** 2), "identity")
    roots = sp.Poly(sp.expand(diff), tau).all_roots()
    need(set(roots) == {sp.Integer(1)}, "zero only at tau = 1")


def item_P04():
    h = herm_generic("h", 2)
    E = herm_generic("E", 2)
    u, v = cvec("u", 2), cvec("v", 2)
    upv = [u[k] + IU * v[k] for k in range(2)]
    umv = [u[k] - IU * v[k] for k in range(2)]
    huu, hvv = form(h, u, u).re, form(h, v, v).re
    bh = form(h, u, v).im
    # ideal membership modulo Re h(u,u) - 1, Re h(v,v) - 1, Re h(u,v)
    need(is_zero(form(h, upv, upv).re - (2 + 2 * bh) - ((huu - 1) + (hvv - 1))),
         "|u+iv|^2 = 2 + 2b_h")
    need(is_zero(form(h, umv, umv).re - (2 - 2 * bh) - ((huu - 1) + (hvv - 1))),
         "|u-iv|^2 = 2 - 2b_h")
    need(is_zero(form(h, upv, upv).im) and is_zero(form(h, umv, umv).im), "real")
    need(is_zero(form(E, upv, upv).re - form(E, umv, umv).re
                 - 4 * form(E, u, v).im), "E difference = 4 b_E")


def item_P05():
    P = herm_generic("P", 3)
    u1, u2 = cvec("u", 3), cvec("v", 3)
    p, r, s, w = sp.symbols("p r s w", real=True)
    n1 = [u1[k] * p + u2[k] * r for k in range(3)]
    n2 = [u1[k] * s + u2[k] * w for k in range(3)]
    det = p * w - r * s
    need(is_zero(gram_a(P, n1, n2) - det ** 2 * gram_a(P, u1, u2)), "a_P")
    need(is_zero(gram_b(P, n1, n2) - det * gram_b(P, u1, u2)), "b_P")
    X0, X1 = xi_matrix(u1, u2), xi_matrix(n1, n2)
    need(all((X1[a][b] - X0[a][b] * det).is_zero()
             for a in range(3) for b in range(3)), "Xi")


def item_P06():
    sA, sU, r, tau, beta, B, bE = sp.symbols("sA sU r tau beta B bE", real=True)
    A, U = sA ** 2, sU ** 2
    s = sA * r
    bound = sA * (r - beta * (1 + tau) / 2)
    lhs = A + 3 * tau ** 2 * A + 4 * U - 4 * sU * bound
    rhs = (s - 2 * sU) ** 2 + 2 * beta * (1 + tau) * sA * sU
    need(is_zero_mod(lhs - rhs, r, 1 + 3 * tau ** 2), "square completion")
    # monotone step in B: difference = 4 sqrt(U) (bound - B), both factors >= 0
    need(is_zero((A + 3 * tau ** 2 * A + 4 * U - 4 * sU * B) - lhs
                 - 4 * sU * (bound - B)), "B step")
    # m_E + 6 b_E b_V >= 2|b_E| sqrt U - 6 |b_E| sqrt U = -4 |b_E| sqrt U
    need(is_zero(2 * bE * sU - 6 * bE * sU + 4 * bE * sU), "-4|b_E|sqrt U")


def item_P07():
    A, bh, sU, B, s = sp.symbols("A bh sU B s", real=True)
    U = sU ** 2
    e = A + 3 * bh ** 2 + 4 * U - 4 * B * sU - ((s - 2 * sU) ** 2
                                                 + 4 * sU * (s - B))
    need(is_zero_mod(e, s, A + 3 * bh ** 2), "P07")


def item_P08():
    l1, l2 = sp.symbols("l1 l2", positive=True)
    mr, mi = sp.symbols("mr mi", real=True)
    L = [[Cx(l1), Cx(0)], [Cx(mr, mi), Cx(l2)]]
    # h = L L^*  (Cholesky: generic positive definite Hermitian)
    h = [[Cx(0) for _ in range(3)] for _ in range(3)]
    for a in range(2):
        for b in range(2):
            tot = Cx(0)
            for k in range(2):
                tot = tot + L[a][k] * L[b][k].conj()
            h[a][b] = tot.expand()
    ef = E_factor()
    E = [[h[a][b] * ef for b in range(3)] for a in range(3)]
    uH = cvec("uh", 2)
    yr, yi = sp.symbols("yr yi", real=True)
    y = Cx(yr, yi)
    N = form(h, uH + [Cx(0)], uH + [Cx(0)]).re
    # N = |L^T uH|^2, a sum of squares, positive for uH != 0
    sos = sum((sum((uH[a] * L[a][k] for a in range(2)), Cx(0))).abs2()
              for k in range(2))
    need(is_zero(N - sos), "N SOS")
    uh2 = sum(z.abs2() for z in uH)
    red = lambda e: reduce_sqrt(e, yr, N - yi ** 2)  # |y|^2 = N
    V = vert_form(3)

    def config(sigma, vsign):
        u1 = uH + [y]
        u2 = [IU * sigma * uH[0], IU * sigma * uH[1], IU * (-vsign * sigma) * y]
        return u1, u2

    for sigma in (1, -1):
        u1, u2 = config(sigma, vertical_sign())
        a = lambda P: gram_a(P, u1, u2)
        b = lambda P: gram_b(P, u1, u2)
        Ph = a(h) + 3 * b(h) ** 2 + 4 * a(V) + gram_m(E, u1, u2, V) \
            + 6 * b(E) * b(V)
        need(is_zero(red(Ph)), f"P_h(E) = 0 sigma={sigma}")
        need(is_zero(red(a(h) - a(V))), "a_h = a_V")
        need(is_zero(red(a(h) - N ** 2)), "a_h = N^2 > 0")
        need(is_zero(red(b(h) ** 2 - a(h))), "|b_h| = sqrt(a_h)")
        ratio = sp.cancel(red(b(E) * b(V)) / N ** 2)
        need(ratio.is_Rational and ratio < 0, "b_E b_V < 0")
        Xi = xi_matrix(u1, u2)
        need(all(is_zero(red(Xi[i][2].re)) and is_zero(red(Xi[i][2].im))
                 and is_zero(red(Xi[2][i].re)) and is_zero(red(Xi[2][i].im))
                 for i in range(2)), "Xi_mix = 0")
        # same orientation: P_h(E) > 0 and Xi_mix != 0 (fixed, E = 2h)
        E2 = [[h[a_][b_] * 2 for b_ in range(3)] for a_ in range(3)]
        w1, w2 = config(sigma, -1)
        aw = lambda P: gram_a(P, w1, w2)
        bw = lambda P: gram_b(P, w1, w2)
        Pw = aw(h) + 3 * bw(h) ** 2 + 4 * aw(V) + gram_m(E2, w1, w2, V) \
            + 6 * bw(E2) * bw(V)
        rw = sp.cancel(red(Pw) / N ** 2)
        need(rw.is_Rational and rw > 0, "same orientation P > 0")
        Xw = xi_matrix(w1, w2)
        nmix = sum(Xw[i][2].abs2() + Xw[2][i].abs2() for i in range(2))
        rx = sp.cancel(red(nmix) / (uh2 * N))
        need(rx.is_Rational and rx > 0, "same orientation Xi_mix != 0")


def item_P09():
    K, sV, sI, sm, c = sp.symbols("K sV sI sm c", positive=True)
    need(is_zero(2 * sV ** 2 + K ** 2 / 8 * sI ** 2 - K * sI * sV
                 - 2 * (sV - K * sI / 4) ** 2), "first certificate")
    e = (c / 2 * (1 + X) * sm ** 2 + K ** 2 * X * sI ** 2 / (2 * c)
         - K * RQ * sI * sm)
    sq = (c * (1 + X) * sm - K * RQ * sI) ** 2 / (2 * c * (1 + X))
    need(is_zero_mod(e - sq, RQ, Q), "second certificate")


def item_P10():
    d = sp.Symbol("d", positive=True)
    Eh = D_scalar(d) / RQ / d
    need(is_zero_mod(Eh - ((1 + 2 * X) / RQ - RQ * d / (LAM + X * d)), RQ, Q),
         "E/h")


def item_P11():
    need(is_zero((1 + 2 * X) ** 2 - (4 * Q + 1)), "(1+2x)^2 = 4q+1")
    # hence ((1+2x)/sqrt q)^2 = 4 + 1/q with both sides positive
    need(is_zero_mod(((1 + 2 * X) / RQ) ** 2 - (4 + 1 / Q), RQ, Q), "squared")


def item_P12():
    C1 = sp.Rational(1, 4)
    diff = (2 + C1 / X ** 2) ** 2 - (4 + 1 / Q)
    cert = 1 / (X ** 2 * (1 + X)) + 1 / (16 * X ** 4)
    need(is_zero(diff - cert), "certificate: sum of positive terms for x > 0")
    VALUES["C1"] = [C1]


def item_P13():
    c, d = sp.symbols("c d", positive=True)
    # sqrt(q) >= x: q - x^2 = x >= 0
    need(is_zero(Q - X ** 2 - X), "q - x^2 = x")
    # monotonicity in d (d >= c)
    need(quotient_certificate(d / (LAM + X * d) - c / (LAM + X * c),
                              [LAM, d - c], [LAM + X * d, LAM + X * c]), "mono")
    # case c <= 1, c1 = c
    need(quotient_certificate(c / (LAM + X * c) - c / (LAM + X),
                              [c, X, 1 - c], [LAM + X * c, LAM + X]), "c<=1")
    # case c >= 1, c1 = 1
    need(quotient_certificate(c / (LAM + X * c) - 1 / (LAM + X),
                              [LAM, c - 1], [LAM + X * c, LAM + X]), "c>=1")
    # combine: sqrt(q) d/(lam+xd) - x c/(lam+xc)
    #   = (sqrt q - x) d/(lam+xd) + x (d/(lam+xd) - c/(lam+xc)) >= 0
    need(is_zero_mod(RQ * d / (LAM + X * d) - X * c / (LAM + X * c)
                     - ((RQ - X) * d / (LAM + X * d)
                        + X * (d / (LAM + X * d) - c / (LAM + X * c))), RQ, Q),
         "combination")


def item_P14():
    y = sp.Symbol("y", positive=True)
    lam = sp.Symbol("Lam", positive=True)
    q = y ** 2 * (1 + y ** 2)
    # lam >= y^3: lam/q - 1/(2y) = (lam - y^3)/q + y^2 (y^2 - 1)/(2 y q)
    need(is_zero(lam / q - 1 / (2 * y) - ((lam - y ** 3) / q
                                          + y ** 2 * (y - 1) * (y + 1) / (2 * y * q))),
         "case lam >= y^3")
    need(is_zero(y ** 3 / (2 * y ** 4) - 1 / (2 * y)), "y^3/(2y^4) = 1/(2y)")
    need(quotient_certificate(2 * y ** 4 - q, [y ** 2, y - 1, y + 1], [1]),
         "q <= 2 y^4")
    # lam <= y^3
    need(quotient_certificate(y ** 2 / (lam + y ** 2) - 1 / (y + 1),
                              [y ** 3 - lam], [lam + y ** 2, y + 1]),
         "x/(lam+x) >= 1/(y+1)")
    need(quotient_certificate(1 / (y + 1) - 1 / (2 * y), [y - 1],
                              [2 * y, y + 1]), "1/(y+1) >= 1/(2y)")


def item_P15():
    h = sp.Matrix(2, 2, sp.symbols("k11 k12 k21 k22"))
    G = LAM * sp.eye(2) + X * h
    M = G / RQ - h - (LAM / RQ * sp.eye(2) + (X / RQ - 1) * h)
    need(all(is_zero(M[i, j]) for i in range(2) for j in range(2)), "identity")
    # 1 - x/sqrt q = x/(sqrt q (sqrt q + x)) >= 0
    need(is_zero_mod(1 - X / RQ - X / (RQ * (RQ + X)), RQ, Q), "1 - x/rq")
    # 1/(2x) - x/(rq(rq+x)) = (x + x (rq - x)) / (2x rq (rq + x)),
    # rq - x = x/(rq + x) >= 0
    need(is_zero_mod(1 / (2 * X) - X / (RQ * (RQ + X))
                     - (X + X * (RQ - X)) / (2 * X * RQ * (RQ + X)), RQ, Q),
         "bound 1/(2x)")
    need(is_zero_mod(RQ - X - X / (RQ + X), RQ, Q), "rq - x >= 0")
    need(is_zero(X / Q - 1 / (1 + X)), "x/q = 1/(1+x)")


def item_P16():
    h = sp.Matrix(2, 2, sp.symbols("k11 k12 k21 k22"))
    G = LAM * sp.eye(2) + X * h
    Ginv = G.inv()
    D = D_matrix(h, Ginv)
    need(matrix_zero(D - (X * h + LAM * (1 + X) * h * Ginv)), "D formula")
    M = D / RQ - h - ((X / RQ - 1) * h + LAM * (1 + X) / RQ * h * Ginv)
    need(all(is_zero_mod(M[i, j], RQ, Q) for i in range(2) for j in range(2)),
         "D-limit identity")


def item_P17():
    V = vert_form(3)
    # attaining pairs for h = I
    P1 = herm_add(ident_horizontal(3), V)
    T1 = tensor_lin([(-1, s_tensor(P1))], 3)
    got = []
    for v1, v2 in (([Cx(1), Cx(0), Cx(0)], [IU, Cx(0), Cx(0)]),
                   ([Cx(1), Cx(0), Cx(0)], [Cx(0), Cx(1), Cx(0)])):
        Hh, _ = H_of(T1, v1, v2)
        got.append(sp.nsimplify(Hh / (2 * gram_a(P1, v1, v2))))
    VALUES["limit_K_range"] = [min(got), max(got)]
    h = herm_generic("h", 3, support=(0, 1))
    P = herm_add(h, V)
    u1, u2 = cvec("u", 3), cvec("v", 3)
    T = tensor_lin([(-1, s_tensor(P))], 3)
    H, im = H_of(T, u1, u2)
    aP, bP = gram_a(P, u1, u2), gram_b(P, u1, u2)
    k3 = s_coeff()
    need(is_zero(im) and is_zero(H + aP + k3 * bP ** 2), "H_{-S_P}")
    need(is_zero(H / (2 * aP) + sp.Rational(1, 2) * (1 + k3 * bP ** 2 / aP)),
         "K formula")
    rho = sp.Symbol("rho", nonnegative=True)  # rho = b^2/a in [0, 1]
    Kr = -sp.Rational(1, 2) * (1 + k3 * rho)
    lo_claim = -sp.Rational(1 + k3, 2)
    need(is_zero((Kr - lo_claim) - sp.Rational(k3, 2) * (1 - rho)), "K >= low")
    need(is_zero((-sp.Rational(1, 2) - Kr) - sp.Rational(k3, 2) * rho), "K <= -1/2")
    need(got == [lo_claim, sp.Rational(-1, 2)], "endpoints attained")


def item_P18():
    m1 = sp.Integer(-2) - sp.Integer(-3)
    m2 = sp.Rational(-1, 4) - sp.Rational(-1, 2)
    need(m1 == 1 and m2 == sp.Rational(1, 4) and m1 > 0 and m2 > 0, "margins")
    lo, hi = sp.Integer(-2), sp.Rational(-1, 2)
    need(lo >= -3 and hi <= sp.Rational(-1, 4), "containment")
    VALUES["pinch_margins"] = [m1, m2]


# ---------------------------------------------------------------------------

def fmt(v):
    v = sp.cancel(sp.sympify(v))  # was nsimplify; changed after the AI review
    if not v.is_Rational:
        raise ValueError("non-rational value")
    return str(v)


VALUE_KEYS = [("F3_over_q", None), ("F4_over_q", None), ("R0000", None),
              ("zero_section_R0000", None), ("disk_curvature", None),
              ("model_terms", None), ("tensor_components", None), ("C1", None),
              ("limit_K_range", None), ("pinch_margins", None)]


def main(argv):
    global CONTROL
    args = argv[1:]
    if args:
        if len(args) != 2 or args[0] != "--negative-control" \
                or args[1] not in CONTROLS:
            print(f"usage: {argv[0]} [--negative-control {{{','.join(CONTROLS)}}}]",
                  file=sys.stderr)
            print("RESULT: fails")
            return 1
        CONTROL = args[1]
    g = globals()
    for iid in ITEM_IDS:
        fn = g.get(f"item_{iid}")
        try:
            if fn is None:
                raise ItemFailure("not implemented")
            fn()
            RESULTS[iid] = True
        except ItemFailure as exc:
            RESULTS[iid] = False
            FAIL_NOTES[iid] = str(exc)
            note(f"# {iid} not holding: {exc}")
        except Exception as exc:  # report without traceback
            RESULTS[iid] = False
            FAIL_NOTES[iid] = f"{type(exc).__name__}: {exc}"
            note(f"# {iid} error: {type(exc).__name__}: {exc}")
            IMPL_ERRORS.append(f"{iid}: {type(exc).__name__}: {exc}")
    lines = ["family359 canonical summary v1", f"source_commit {SOURCE_COMMIT}"]
    for iid in ITEM_IDS:
        lines.append(f"{iid} {'holds' if RESULTS[iid] else 'fails'}")
    for key, _ in VALUE_KEYS:
        try:
            vals = " ".join(fmt(v) for v in VALUES[key])
        except Exception:
            vals = "missing"
        lines.append(f"value {key} {vals}")
    lines.append("end")
    text = "".join(line + "\n" for line in lines)
    sys.stdout.write(text)
    digest = hashlib.sha256(text.encode("utf-8")).hexdigest()
    print(f"summary_sha256 = {digest}")
    print(f"# negative control: {CONTROL}")
    failing = [iid for iid in ITEM_IDS if not RESULTS[iid]]
    if IMPL_ERRORS:
        # added by the packet author after the AI review (see NOTES.md):
        # an unexpected exception is an implementation error, not a verdict
        for err in IMPL_ERRORS:
            print(f"# implementation error: {err}")
        print("RESULT: error")
        return 2
    if CONTROL is not None:
        print(f"# not holding: {' '.join(failing) if failing else '(none)'}")
    ok = not failing
    print("RESULT: holds" if ok else "RESULT: fails")
    return 0 if ok else 1


IMPL_ERRORS = []


if __name__ == "__main__":
    sys.exit(main(sys.argv))

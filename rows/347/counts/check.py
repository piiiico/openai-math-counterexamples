#!/usr/bin/env python3
"""Exact ledger of the integral counts in "Hamiltonian Fixed Points Below the
Stable Morse Number in Dimension Twenty-Two" (openai/math
fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb, preprints/Hamiltonian-Fixed-Points-
Below-the-Stable-Morse-Number-in-Dimension-Twenty-Two-October-5-2026/build/),
destination row 347.

Implementation 1 (sympy).  Graded abelian groups are dictionaries from a
degree to a free rank and a table {cyclic order: multiplicity}, with ranks
and multiplicities exact affine functions of a sympy symbol m.  The blow-up
formula (geometry.tex:238-243) and the full integral Kunneth formula (with
its Tor terms) build H_*(X_m), H_*(C_m) and H_*(M_m) symbolically in m from
the building blocks H_*(S_p), H_*(CP^n) and H_*(Y).  Generator counts are
taken degree by degree: symbolically as the dominating p-rank, and, at
m = 1..5, as the number of nonunit invariant factors of the diagonal
relation matrix (gcd/lcm reduction, cross-checked against sympy's Smith
normal form).  The surface homology is recomputed from a minimal cellular
model of S_p = (mapping torus of zeta_p) x S^1 by Smith normal form.
identities.json is the ledger; its "not_checked" list names what this
script does not compute.

Run:  uv run --no-project --python 3.13 --with sympy==1.14.0 python check.py
No floating point is used for any verdict and no assert is used, so
python -O behaves the same.  --negative-control NAME mutates one hypothesis
or stated comparison value; the intended item must then fail, and the
program exits 1.
"""

import argparse
import hashlib
import json
import math
import pathlib
import sys
from fractions import Fraction as Fr

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form
from sympy.polys.domains import ZZ

SOURCE_COMMIT = "fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb"
HERE = pathlib.Path(__file__).resolve().parent
# Each control mutates one hypothesis or one stated comparison value; the
# named item is the intended mathematical rejection and must fail.
CONTROL_TARGETS = {
    "zeta6-action": "S02",     # zeta_6 - 1 is a unit: no 3-torsion
    "blowup-c-shifts": "X01",  # shifts 1..c, not 1..c-1: b(X_m) changes
    "drop-P1xP1": "X02",       # Z_3 = S_3: the 3-torsion profile changes
    "sum-primes": "K08",       # no CRT merging: the gap 16m vanishes
    "mod2-grading": "K05",     # parity-aggregated generators: 64m, 256m
    "delta-127": "T04",        # comparison value 1/127: fails at m = 1
}
CONTROLS = tuple(CONTROL_TARGETS)
ORDER = ("S01 S02 S03 S04 S05 S06 S07 P01 B01 B02 X01 X02 X03 X04 "
         "Y01 Y02 Y03 K01 K02 K03 K04 K05 K06 K07 K08 "
         "T01 T02 T03 T04 T05 T06 T07 T08 R01 R02 "
         "M01 M02 M03 H01 H02 D01").split()
# value name -> owning item (the value is printed only if the item holds)
VALUE_OWNER = {
    "zeta_minus_one_p2": "S02", "zeta_minus_one_p3": "S02",
    "snf_p2": "S02", "snf_p3": "S02",
    "H_S2": "S05", "H_S3": "S05",
    "b_centers": "S06", "b_X": "X01",
    "tors_a": "X03", "tors_q": "X03", "chi": "X04",
    "H_Y": "Y02", "rel_weights": "Y01",
    "C_2primary": "K03", "C_3primary": "K03", "C_generators": "K03",
    "C_sums": "K03",
    "M_2primary": "K04", "M_3primary": "K04", "M_generators": "K04",
    "M_sums": "K04",
    "t_sums": "K05", "lambda_C": "K06", "lambda_M": "K06", "gap": "K08",
    "index_counts_C": "T02", "fix": "T03", "deficit_ratio": "T04",
    "delta": "T07", "lefschetz": "T08", "field_betti": "R01",
    "floer": "R02",
}
VALUE_ORDER = tuple(VALUE_OWNER)
# Hash of the canonical summary, agreed with independent/independent_check.py.
PINNED_SUMMARY_SHA256 = (
    "21c26c03eca07911f2a248cb84b0032e39a3193daa990c4fd96e69d6355fe10b")

M_SAMPLES = (1, 2, 3, 4, 5)
CONTROL = None
VERDICT = {}
VALUES = {}
NOTES = []

m = sp.Symbol("m", integer=True, nonnegative=True)
Q = sp.Rational


class CheckFailure(Exception):
    pass


def need(cond, msg):
    if not cond:
        raise CheckFailure(msg)


def zero(expr):
    return sp.expand(sp.sympify(expr)) == 0


def fmt(v):
    v = sp.Rational(v)
    return str(v.p) if v.q == 1 else f"{v.p}/{v.q}"


def affine(expr):
    """(c0, c1) with expr == c0 + c1*m exactly, c0, c1 integers."""
    e = sp.expand(sp.sympify(expr))
    poly = sp.Poly(e, m)
    need(poly.degree() <= 1, f"{e} is not affine in m")
    c1 = poly.coeff_monomial(m)
    c0 = poly.coeff_monomial(1)
    need(sp.sympify(c0).is_Integer and sp.sympify(c1).is_Integer,
         f"{e} has non-integer coefficients")
    return int(c0), int(c1)


def per_m(expr):
    """The integer c with expr == c*m."""
    c0, c1 = affine(expr)
    need(c0 == 0, f"{expr} has a constant term")
    return c1


# ------------------------------------------------------- integer algebra

def invariant_factors(rows):
    """Nonzero invariant factors (positive, divisibility order) of an
    integer matrix given as a list of rows, by sympy's Smith normal form."""
    if not rows or not rows[0]:
        return []
    snf = smith_normal_form(sp.Matrix(rows), domain=ZZ)
    k = min(snf.shape)
    return [abs(int(snf[i, i])) for i in range(k) if snf[i, i] != 0]


def diag_invariant_factors(entries):
    """Invariant factors of diag(entries) by the gcd/lcm reduction
    diag(x, y) ~ diag(gcd, lcm); returns those > 1 in divisibility order."""
    d = [abs(int(e)) for e in entries]
    need(all(x > 0 for x in d), "diagonal entries must be nonzero orders")
    n = len(d)
    for i in range(n):
        if d[i] == 1:
            continue
        for j in range(i + 1, n):
            g = math.gcd(d[i], d[j])
            if g != d[i]:
                d[i], d[j] = g, d[i] * d[j] // g
            if d[i] == 1:
                break
    out = sorted(x for x in d if x != 1)
    for i in range(len(out) - 1):
        need(out[i + 1] % out[i] == 0, "invariant factors do not divide")
    return out


def prime_factors(n):
    out, p = [], 2
    while p * p <= n:
        if n % p == 0:
            out.append(p)
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        out.append(n)
    return out


def mat_mul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B)))
             for j in range(len(B[0]))] for i in range(len(A))]


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def det2(A):
    return A[0][0] * A[1][1] - A[0][1] * A[1][0]


# ------------------------------------------------------- the lattices

def zeta_matrix(p):
    """Multiplication by zeta_p on Lambda_p, basis (1, i) or (1, zeta_3);
    columns are the images of the basis vectors."""
    if p == 2:
        return [[-1, 0], [0, -1]]
    if CONTROL == "zeta6-action":
        # zeta_6 = 1 + zeta_3: 1 -> 1 + zeta_3, zeta_3 -> zeta_3 + zeta_3^2 = -1
        return [[1, -1], [1, 0]]
    # zeta_3 * 1 = zeta_3, zeta_3 * zeta_3 = -1 - zeta_3
    return [[0, -1], [1, -1]]


def surface_torsion(p):
    """Tor of Lambda_p/(zeta_p - 1)Lambda_p as {order: multiplicity}."""
    Z = zeta_matrix(p)
    D = [[Z[i][j] - int(i == j) for j in range(2)] for i in range(2)]
    tors = {}
    for f in invariant_factors(D):
        if f > 1:
            tors[f] = tors.get(f, 0) + 1
    return tors


# ------------------------------------------------------- graded groups
# A graded group is {degree: (rank, {order: multiplicity})}, with rank and
# multiplicities sympy expressions (affine in m) or integers.

def clean(g):
    out = {}
    for deg, (r, t) in g.items():
        r = sp.expand(sp.sympify(r))
        t = {o: sp.expand(sp.sympify(c)) for o, c in t.items()}
        t = {o: c for o, c in t.items() if c != 0}
        if r != 0 or t:
            out[deg] = (r, t)
    return out


def gg_sum(*gs):
    out = {}
    for g in gs:
        for deg, (r, t) in g.items():
            r0, t0 = out.get(deg, (0, {}))
            t1 = dict(t0)
            for o, c in t.items():
                t1[o] = t1.get(o, 0) + c
            out[deg] = (r0 + r, t1)
    return clean(out)


def gg_shift(g, s):
    return {deg + s: v for deg, v in g.items()}


def gg_scale(g, k):
    return clean({deg: (r * k, {o: c * k for o, c in t.items()})
                  for deg, (r, t) in g.items()})


def kunneth(g1, g2):
    """Full integral Kunneth formula on cyclic summands; returns the product
    and, separately, the Tor contributions {degree: {order: mult}}."""
    out, torpart = {}, {}

    def add(deg, rank, tors):
        r0, t0 = out.get(deg, (0, {}))
        t1 = dict(t0)
        for o, c in tors.items():
            t1[o] = t1.get(o, 0) + c
        out[deg] = (r0 + rank, t1)

    for i, (r1, t1) in g1.items():
        for j, (r2, t2) in g2.items():
            tens = {}
            for o, c in t2.items():
                tens[o] = tens.get(o, 0) + r1 * c
            for o, c in t1.items():
                tens[o] = tens.get(o, 0) + r2 * c
            for o1, c1 in t1.items():
                for o2, c2 in t2.items():
                    g = math.gcd(o1, o2)
                    if g > 1:
                        tens[g] = tens.get(g, 0) + c1 * c2
            add(i + j, r1 * r2, tens)
            tor = {}
            for o1, c1 in t1.items():
                for o2, c2 in t2.items():
                    g = math.gcd(o1, o2)
                    if g > 1:
                        tor[g] = tor.get(g, 0) + c1 * c2
            if tor:
                add(i + j + 1, 0, tor)
                tp = torpart.setdefault(i + j + 1, {})
                for o, c in tor.items():
                    tp[o] = tp.get(o, 0) + c
    torpart = {d: {o: c for o, c in t.items() if sp.expand(c) != 0}
               for d, t in torpart.items()}
    return clean(out), {d: t for d, t in torpart.items() if t}


def cp(n):
    return {2 * k: (1, {}) for k in range(n + 1)}


def point():
    return {0: (1, {})}


def shift_range(c):
    """Blow-up shifts j of geometry.tex:241 for codimension c."""
    return range(1, c + 1) if CONTROL == "blowup-c-shifts" else range(1, c)


def blowup(A, n, centers):
    """A of complex dimension n blown up along disjoint centers, given as
    (Z, dim_C Z, number of copies)."""
    parts = [A]
    for Z, dz, copies in centers:
        c = n - dz
        need(c >= 2, f"codimension {c} < 2")
        for j in shift_range(c):
            parts.append(gg_scale(gg_shift(Z, 2 * j), copies))
    return gg_sum(*parts)


def surface(p):
    """H_*(S_p): ranks 1, 2, 2, 2, 1 (geometry.tex:50-57) with the torsion
    T_p = Lambda_p/(zeta_p - 1) computed from the lattice in degrees 1, 2."""
    T = surface_torsion(p)
    return clean({0: (1, {}), 1: (2, dict(T)), 2: (2, dict(T)),
                  3: (2, {}), 4: (1, {})})


def top_degree(g):
    return max(g)


def betti(g):
    return sp.expand(sum(r for r, _ in g.values()))


def euler(g):
    return sp.expand(sum((-1) ** d * r for d, (r, _) in g.items()))


def centers():
    S2, S3 = surface(2), surface(3)
    if CONTROL == "drop-P1xP1":
        Z3, dz3 = S3, 2
    else:
        Z3, _ = kunneth(S3, kunneth(cp(1), cp(1))[0])
        dz3 = top_degree(Z3) // 2
    return (S2, top_degree(S2) // 2), (Z3, dz3)


def build_X(copies):
    (Z2, d2), (Z3, d3) = centers()
    return blowup(cp(9), 9, [(Z2, d2, copies), (Z3, d3, copies)])


def build_Y():
    P = kunneth(cp(1), cp(1))[0]
    return blowup(P, 2, [(point(), 0, 4)])


# ------------------------------------------------------- generator counts

def p_rank(tors, p):
    return sp.expand(sum(c for o, c in tors.items() if o % p == 0))


def dominating(exprs):
    """The expression that is >= every other one for all integers m >= 1
    (affine in m: compare at m = 1 and compare slopes)."""
    for e in exprs:
        ok = True
        for f in exprs:
            c0, c1 = affine(f - e)
            if c0 + c1 > 0 or c1 > 0:
                ok = False
        if ok:
            return e
    raise CheckFailure(f"no dominating expression among {exprs}")


def gen_sym(tors):
    """d(T) for symbolic multiplicities: the largest p-rank (structure
    theorem), or under sum-primes the number of prime-power summands."""
    if not tors:
        return sp.Integer(0)
    if CONTROL == "sum-primes":
        return sp.expand(sum(c * len(prime_factors(o))
                             for o, c in tors.items()))
    primes = sorted({p for o in tors for p in prime_factors(o)})
    return dominating([p_rank(tors, p) for p in primes])


def gen_explicit(tors):
    """d(T) for integer multiplicities: nonunit invariant factors of the
    diagonal relation matrix (or prime-power summands under sum-primes)."""
    entries = []
    for o, c in sorted(tors.items()):
        need(int(c) >= 0, "negative multiplicity")
        entries += [o] * int(c)
    if CONTROL == "sum-primes":
        return sum(len(prime_factors(o)) for o in entries)
    return len(diag_invariant_factors(entries))


def parity_torsion(g, parity):
    tot = {}
    for deg, (_, t) in g.items():
        if deg % 2 == parity:
            for o, c in t.items():
                tot[o] = tot.get(o, 0) + c
    return {o: sp.expand(c) for o, c in tot.items() if sp.expand(c) != 0}


def t_total(g, gen):
    """sum_i t_i (morse.tex:12-15), degree by degree; under mod2-grading the
    generator counts of the two parity aggregates instead."""
    if CONTROL == "mod2-grading":
        return sp.expand(gen(parity_torsion(g, 1)) + gen(parity_torsion(g, 0)))
    return sp.expand(sum(gen(t) for _, t in g.values()))


def lam(g, gen=gen_sym):
    return sp.expand(betti(g) + 2 * t_total(g, gen))


def t_deg(g, deg, gen=gen_sym):
    return gen(g[deg][1]) if deg in g else sp.Integer(0)


# ------------------------------------------------------- shared world

WORLD = {}


def world():
    """X_m, C_m, M_m symbolically in m and explicitly for m = 1..5."""
    if not WORLD:
        X = build_X(m)
        Y = build_Y()
        C, torC = kunneth(X, cp(1))
        M, torM = kunneth(X, Y)
        ex = {}
        for mv in M_SAMPLES:
            Xe = build_X(mv)
            Ce, tCe = kunneth(Xe, cp(1))
            Me, tMe = kunneth(Xe, Y)
            ex[mv] = dict(X=Xe, C=Ce, M=Me, torC=tCe, torM=tMe)
        WORLD.update(X=X, Y=Y, C=C, M=M, torC=torC, torM=torM, ex=ex)
    return WORLD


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


# ================================================== geometry.tex: surfaces

@item("S01")
def s01():
    # geometry.tex:16-29 sigma_p well defined, of order p, free
    for p in (2, 3):
        Z = zeta_matrix(p)
        need(det2(Z) == 1, f"det Z_{p} = {det2(Z)}")
        P = identity(2)
        for k in range(1, p + 1):
            P = mat_mul(P, Z)
            if k < p:
                need(P != identity(2), f"Z_{p}^{k} = I")
        need(P == identity(2), f"Z_{p}^{p} != I")
        for k in range(1, p):
            need(Fr(k, p).denominator != 1, f"{k}/{p} is an integer")


@item("S02")
def s02():
    # geometry.tex:121-127 zeta_p - 1: -2I and [[-1,-1],[1,-2]], SNF (1,3)
    D = {}
    for p in (2, 3):
        Z = zeta_matrix(p)
        D[p] = [[Z[i][j] - int(i == j) for j in range(2)] for i in range(2)]
    snf3, snf2 = invariant_factors(D[3]), invariant_factors(D[2])
    need(snf3 == [1, 3], f"SNF of zeta_3 - 1 is diag{tuple(snf3)}, printed (1,3)")
    need(snf2 == [2, 2], f"SNF of zeta_2 - 1 is diag{tuple(snf2)}")
    need(det2(D[3]) == 3, f"det = {det2(D[3])}")
    need(math.gcd(*[abs(x) for row in D[3] for x in row]) == 1,
         "entries not coprime")
    need(D[2] == [[-2, 0], [0, -2]], f"zeta_2 - 1 = {D[2]}")
    need(D[3] == [[-1, -1], [1, -2]], f"zeta_3 - 1 = {D[3]}")
    VALUES["zeta_minus_one_p2"] = " ".join(str(x) for r in D[2] for x in r)
    VALUES["zeta_minus_one_p3"] = " ".join(str(x) for r in D[3] for x in r)
    VALUES["snf_p2"] = " ".join(map(str, snf2))
    VALUES["snf_p3"] = " ".join(map(str, snf3))


def affine_map(A, b):
    return (sp.Matrix(A), sp.Matrix(b))


def compose(f, g):
    return (f[0] * g[0], f[0] * g[1] + f[1])


def inverse(f):
    Ai = f[0].inv()
    return (Ai, -Ai * f[1])


@item("S03")
def s03():
    # geometry.tex:104-120 deck group Lambda_p x| Z^2; H_1 = Z^2 + T_p
    for p in (2, 3):
        Z = zeta_matrix(p)
        lin = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, Z[0][0], Z[0][1]],
               [0, 0, Z[1][0], Z[1][1]]]
        a_ = affine_map(lin, [Q(1, p), 0, 0, 0])
        d_ = affine_map(identity(4), [0, 1, 0, 0])
        ap = a_
        for _ in range(p - 1):
            ap = compose(ap, a_)
        need(ap[0] == sp.eye(4) and list(ap[1]) == [1, 0, 0, 0],
             f"a^{p} is not translation by 1")
        need(compose(a_, d_) == compose(d_, a_), "a, d do not commute")
        for k in range(2):
            lam_ = [0, 0, 0, 0]
            lam_[2 + k] = 1
            t = affine_map(identity(4), lam_)
            img = [0, 0, Z[0][k], Z[1][k]]
            conj = compose(compose(a_, t), inverse(a_))
            need(conj == affine_map(identity(4), img), "a t a^-1 != t_{zeta l}")
            conj = compose(compose(d_, t), inverse(d_))
            need(conj == t, "d t d^-1 != t")
        # abelianized relators over generators (a, d, t1, t2)
        rel = [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0]]
        for k in range(2):
            rel.append([0, 0] + [int(i == k) - Z[i][k] for i in range(2)])
        facs = invariant_factors(rel)
        free = 4 - len(facs)
        tors = sorted(f for f in facs if f > 1)
        want = {2: [2, 2], 3: [3]}[p]
        need(free == 2, f"H_1(S_{p}) rank {free}")
        need(tors == want, f"T_{p} = {tors}, printed {want}")


@item("S04")
def s04():
    # geometry.tex:130-141, 58 chi = 0 gives rank H_2 = 2; b(S_p) = 8
    chi_t4 = sum((-1) ** k * math.comb(4, k) for k in range(5))
    need(chi_t4 == 0, f"chi(T^4) = {chi_t4}")
    for p in (2, 3):
        chi_s = Fr(chi_t4, p)
        need(chi_s == 0, "p chi(S_p) = chi(E x E_p) gives chi(S_p) = 0")
        known = {0: 1, 1: 2, 3: 2, 4: 1}
        b2 = chi_s - sum((-1) ** d * r for d, r in known.items())
        need(b2 == 2, f"rank H_2 = {b2}")
        S = surface(p)
        need([S[d][0] for d in range(5)] == [1, 2, 2, 2, 1], "ranks")
        need(S[2][1] == S[1][1] and not S[3][1], "Tor H_2 = Tor H_1, H_3 free")
        need(betti(S) == 8, f"b(S_{p}) = {betti(S)}")


def chain_homology(dims, bds):
    """dims[n] = rank of C_n; bds[n] = matrix of d_n: C_n -> C_{n-1} (rows
    indexed by C_{n-1}).  Returns [(rank, invariant factors > 1)], and
    rank B_n = rank d_{n+1} for the chain bound."""
    rk = {}
    facs = {}
    for n, mat in bds.items():
        f = invariant_factors(mat) if mat and mat[0] else []
        rk[n] = len(f)
        facs[n] = f
    out, brank = [], []
    for n in range(len(dims)):
        rho = dims[n] - rk.get(n, 0) - rk.get(n + 1, 0)
        tors = [x for x in facs.get(n + 1, []) if x > 1]
        out.append((rho, tors))
        brank.append(rk.get(n + 1, 0))
    return out, brank


def kron(A, B):
    return [[A[i][j] * B[k][l] for j in range(len(A[0])) for l in range(len(B[0]))]
            for i in range(len(A)) for k in range(len(B))]


def surface_chain_complex(p):
    """Cellular chains of S_p = T(f) x S^1, T(f) the mapping torus of the
    monodromy f = zeta_p on the minimal CW torus (chain map 1, Z_p, det Z_p),
    as the cone of (1 - f): T_n = C_n + C_{n-1}, d(x, y) = (dx + (1-f)y, -dy).
    The minimal torus has zero boundaries."""
    Z = zeta_matrix(p)
    fmap = {0: [[1]], 1: Z, 2: [[det2(Z)]]}
    cdim = {0: 1, 1: 2, 2: 1}
    tdim = [cdim.get(n, 0) + cdim.get(n - 1, 0) for n in range(4)]
    tbd = {}
    for n in range(1, 4):
        rows, cols = tdim[n - 1], tdim[n]
        mat = [[0] * cols for _ in range(rows)]
        # block (C_{n-1} of T_{n-1}) <- (C_{n-1} of T_n): 1 - f
        k = cdim.get(n - 1, 0)
        if k:
            f = fmap[n - 1]
            for i in range(k):
                for j in range(k):
                    mat[i][cdim.get(n, 0) + j] = int(i == j) - f[i][j]
        tbd[n] = mat
    # times S^1: chains Z (deg 0), Z (deg 1), zero boundary
    sdim = [1, 1]
    pdim = [sum(tdim[a] * sdim[n - a] for a in range(4) if 0 <= n - a <= 1)
            for n in range(5)]
    pbd = {}
    for n in range(1, 5):
        rows, cols = pdim[n - 1], pdim[n]
        mat = [[0] * cols for _ in range(rows)]
        # basis of P_n: blocks T_a (x) S_b with a + b = n, b = 0 then b = 1
        def offsets(k):
            off, o = {}, 0
            for b in (0, 1):
                a = k - b
                if 0 <= a < 4:
                    off[(a, b)] = o
                    o += tdim[a] * sdim[b]
            return off
        src, dst = offsets(n), offsets(n - 1)
        for (a, b), o in src.items():
            if a >= 1 and (a - 1, b) in dst:
                blk = kron(tbd[a], identity(sdim[b]))
                oo = dst[(a - 1, b)]
                for i, row in enumerate(blk):
                    for j, v in enumerate(row):
                        mat[oo + i][o + j] += v
            # (-1)^a x (x) ds is zero: the circle has zero boundary
        pbd[n] = mat
    return pdim, pbd


def token(rank, facs):
    if rank == 0 and not facs:
        return "0"
    return str(rank) + ("+" + ".".join(map(str, facs)) if facs else "")


@item("S05")
def s05():
    # added: H_*(S_p) from the cellular mapping-torus model, by SNF
    for p in (2, 3):
        dims, bds = surface_chain_complex(p)
        for n in range(2, 5):
            prod = mat_mul(bds[n - 1], bds[n]) if bds[n - 1] and bds[n] else []
            need(all(v == 0 for row in prod for v in row), "d^2 != 0")
        hom, _ = chain_homology(dims, bds)
        T = sorted(surface_torsion(p).items())
        facs = [o for o, c in T for _ in range(c)]
        printed = [(1, []), (2, facs), (2, facs), (2, []), (1, [])]
        need(hom == printed, f"H_*(S_{p}) = {hom}")
        need(facs == {2: [2, 2], 3: [3]}[p], f"T_{p} = {facs}")
        VALUES[f"H_S{p}"] = " ".join(token(r, f) for r, f in hom)


@item("S06")
def s06():
    # geometry.tex:144-155, counts.tex:16-19 centers Z_2, Z_3; b(Z_3) = 32
    (Z2, d2), (Z3, d3) = centers()
    need((d2, d3) == (2, 4), f"dimensions {d2}, {d3}")
    P = kunneth(cp(1), cp(1))[0]
    need([P.get(k, (0, {}))[0] for k in range(5)] == [1, 0, 2, 0, 1],
         "CP1 x CP1 ranks")
    S3 = surface(3)
    _, tor = kunneth(S3, P)
    need(not tor, "Kunneth Tor terms for S_3 x CP1 x CP1")
    for k, mult in zip((0, 1, 2), (1, 2, 1)):
        for base in (1, 2):
            got = p_rank(Z3.get(base + 2 * k, (0, {}))[1], 3)
            need(got == mult, f"3-torsion of Z_3 in degree {base + 2 * k}: {got}")
    need(betti(surface(2)) == 8 and betti(S3) == 8, "b(S_p) = 8")
    need(betti(Z3) == 32, f"b(Z_3) = {betti(Z3)}")
    VALUES["b_centers"] = f"{betti(Z2)} {betti(Z3)}"


@item("S07")
def s07():
    # geometry.tex:62-71 Riemann-Roch on an elliptic curve, Segre into CP^8
    g = 1
    h0 = {deg: deg - g + 1 for deg in (1, 2, 3) if deg > 2 * g - 2}
    need(h0 == {1: 1, 2: 2, 3: 3}, f"h0 = {h0}")
    need(h0[3] - h0[2] == 1 and h0[2] - h0[1] == 1,
         "each point must lower h^0 by exactly one")
    need(h0[3] * h0[3] - 1 == 8, "Segre target CP^8")


# ================================================= projection and blow-up

@item("P01")
def p01():
    # geometry.tex:165-204 secant 2d+1 < D, tangent 2d < D; d = 4 -> CP^9
    for dd in range(13):
        for D in range(2 * dd + 2, 2 * dd + 42):
            for ea in range(dd + 1):
                need(2 * ea <= 2 * dd < D, "tangent dimension")
                for eb in range(dd + 1):
                    need(ea + eb + 1 <= 2 * dd + 1 < D, "secant dimension")
    dd_, ea_, eb_, D_ = sp.symbols("d e_a e_b D", integer=True)
    slack = (2 * dd_ + 1) - (ea_ + eb_ + 1)
    need(zero(slack - ((dd_ - ea_) + (dd_ - eb_))), "secant slack identity")
    (_, d2), (_, d3) = centers()
    need(max(d2, d3) == 4 and 2 * 4 + 1 == 9, "d = 4 gives CP^9")


@item("B01")
def b01():
    # geometry.tex:346-348 duality reindexing gives H_{i-2j}(Z)
    for n in range(2, 13):
        for c in range(2, n + 1):
            js = list(range(1, c))
            need(sorted(c - j for j in js) == js, "j -> c - j")
            for i in range(0, 2 * n + 1):
                k = 2 * n - i
                for j in js:
                    dual = 2 * (n - c) - (k - 2 * j)
                    need(dual == i - 2 * c + 2 * j, "dual index")
                    need(i - 2 * c + 2 * (c - j) == i - 2 * j, "reindex")
    n_, c_, i_, j_ = sp.symbols("n c i j", integer=True)
    need(zero(2 * (n_ - c_) - ((2 * n_ - i_) - 2 * j_) - (i_ - 2 * c_ + 2 * j_)),
         "symbolic dual index")


@item("B02")
def b02():
    # geometry.tex:357-383, 274-275 codimensions 7 and 5, shifts 6 and 4
    (_, d2), (_, d3) = centers()
    n = 2 * 4 + 1
    c2, c3 = n - d2, n - d3
    need((c2, c3) == (7, 5), f"codimensions {c2}, {c3}")
    need((len(shift_range(c2)), len(shift_range(c3))) == (6, 4),
         "printed shift ranges r = 1..6 and r = 1..4")
    need(2 * c2 >= 4 and 2 * c3 >= 4, "real codimension 2c >= 4")
    for dz, c in ((d2, c2), (d3, c3)):
        need(2 * dz + 2 * max(shift_range(c)) == 2 * n - 2 <= 2 * n,
             "top shifted degree")


# ================================================= counts.tex: X_m

@item("X01")
def x01():
    # counts.tex:21-22 b(X_m) = 10 + m(6*8 + 4*32) = 10 + 176m
    W = world()
    (Z2, d2), (Z3, d3) = centers()
    bX = betti(W["X"])
    need(zero(bX - (10 + 176 * m)), f"b(X_m) = {bX}, printed 10 + 176m")
    need(6 * 8 + 4 * 32 == 176, "printed 6*8 + 4*32")
    need(len(shift_range(9 - d2)) * betti(Z2)
         + len(shift_range(9 - d3)) * betti(Z3) == 176,
         "(c-1) b(Z) summed over the two centers")
    for mv in M_SAMPLES:
        need(betti(W["ex"][mv]["X"]) == 10 + 176 * mv, f"b(X_{mv})")
    VALUES["b_X"] = "%d %d" % affine(bX)


@item("X02")
def x02():
    # counts.tex:36-42 (u+u^2+u^3+u^4)(1+2u+u^2) = u+3u^2+4u^3+4u^4+3u^5+u^6
    u = sp.Symbol("u")
    (_, _), (Z3, d3) = centers()
    shifts = sum(u ** j for j in shift_range(9 - d3))
    tors = sum(p_rank(Z3.get(1 + 2 * k, (0, {}))[1], 3) * u ** k
               for k in range(0, 10))
    printed_lhs = (u + u**2 + u**3 + u**4) * (1 + 2*u + u**2)
    printed_rhs = u + 3*u**2 + 4*u**3 + 4*u**4 + 3*u**5 + u**6
    need(zero(printed_lhs - printed_rhs), "printed product")
    need(zero(shifts * tors - printed_rhs), f"computed {sp.expand(shifts * tors)}")


def profile(g, parity_base, p=None, gen=None):
    """Multiplicities / m in degrees parity_base + 2j, j = 1, 2, ...
    (p-rank, or generator count if gen is given), up to the last nonzero."""
    vals = []
    for j in range(1, 16):
        t = g.get(parity_base + 2 * j, (0, {}))[1]
        e = gen(t) if gen is not None else p_rank(t, p)
        vals.append(per_m(e))
    while vals and vals[-1] == 0:
        vals.pop()
    return vals


@item("X03")
def x03():
    # counts.tex:25-35, 43-44 torsion profiles a = (2^6), q = (1,3,4,4,3,1)
    W = world()
    X = W["X"]
    a_ = [2, 2, 2, 2, 2, 2]
    q_ = [1, 3, 4, 4, 3, 1]
    for base in (1, 2):
        need(profile(X, base, 2) == a_, f"2-profile {profile(X, base, 2)}")
        need(profile(X, base, 3) == q_, f"3-profile {profile(X, base, 3)}")
    for deg, (_, t) in X.items():
        need(set(t) <= {2, 3}, f"torsion orders {set(t)}")
        j = (deg - 1) // 2 if deg % 2 else (deg - 2) // 2
        if not 1 <= j <= 6:
            need(not t, f"torsion in degree {deg}")
    for mv in M_SAMPLES:
        Xe = W["ex"][mv]["X"]
        for base in (1, 2):
            for j in range(1, 7):
                t = Xe.get(base + 2 * j, (0, {}))[1]
                need(t.get(2, 0) == a_[j - 1] * mv and
                     t.get(3, 0) == q_[j - 1] * mv, f"m = {mv}, j = {j}")
    VALUES["tors_a"] = " ".join(map(str, a_))
    VALUES["tors_q"] = " ".join(map(str, q_))


def pd_consistent(g, D):
    need(g.get(0) == (1, {}), "H_0 != Z")
    need(1 not in g, "H_1 != 0")
    for i in range(D + 1):
        ri = g.get(i, (0, {}))[0]
        rj = g.get(D - i, (0, {}))[0]
        need(zero(ri - rj), f"rank H_{i} != rank H_{D - i}")
        ti = g.get(i, (0, {}))[1]
        tj = g.get(D - 1 - i, (0, {}))[1] if D - 1 - i >= 0 else {}
        need(set(ti) == set(tj) and all(zero(ti[o] - tj[o]) for o in ti),
             f"Tor H_{i} != Tor H_{D - 1 - i}")


@item("X04")
def x04():
    # added: H_0 = Z, H_1 = 0, Poincare-duality symmetry, chi = 10, 20, 80
    W = world()
    chis = []
    for key, D in (("X", 18), ("C", 20), ("M", 22)):
        pd_consistent(W[key], D)
        c0, c1 = affine(euler(W[key]))
        need(c1 == 0, f"chi({key}) depends on m")
        chis.append(c0)
    need(chis == [10, 20, 80], f"chi = {chis}")
    VALUES["chi"] = " ".join(map(str, chis))


# ================================================= dynamics.tex: Y

def half_turn_fixed_points():
    z = sp.Symbol("z")
    fixed = []
    # chart at 0: z -> -z ; chart at infinity w = 1/z: w -> 1/(-1/w) = -w
    for name, expr in (("0", -z), ("inf", 1 / (-(1 / z)))):
        sols = sp.solve(sp.Eq(sp.simplify(expr), z), z)
        need(sols == [0], f"fixed points in the chart at {name}: {sols}")
        fixed.append(name)
    return fixed


def chart_weight(chart):
    """Exponent of q = e^{2 pi i t} by which the chart coordinate is
    multiplied: z -> q z at 0, and w = 1/z -> 1/(q z) = q^-1 w at infinity."""
    q, w = sp.symbols("q w", positive=True)
    z = w if chart == "0" else 1 / w
    image = q * z if chart == "0" else 1 / (q * z)
    base, ex = sp.powsimp(sp.simplify(image / w)).as_base_exp()
    need(base == q, f"chart {chart}: ratio {image / w}")
    return int(ex)


@item("Y01")
def y01():
    # dynamics.tex:198-274 four fixed centers, weights, half-turn lifts
    pts = half_turn_fixed_points()
    cen = [(x, y) for x in pts for y in pts]
    need(cen == [("0", "0"), ("0", "inf"), ("inf", "0"), ("inf", "inf")],
         "the four centers")
    weights = [(chart_weight(x), chart_weight(y)) for x, y in cen]
    need(weights == [(1, 1), (1, -1), (-1, 1), (-1, -1)], f"weights {weights}")
    rel = [b - a for a, b in weights]
    need(all((abs(r) == 2) == (a * b < 0) for r, (a, b) in zip(rel, weights)),
         "relative weight +-2 exactly when the signs differ")
    def half_turn(w):                       # e^{2 pi i w / 2} = (-1)^w
        return 1 if w % 2 == 0 else -1
    for a, b in weights:
        need(half_turn(a) == half_turn(b),
             "not the identity on the exceptional line")
        need(half_turn(a) == -1 and half_turn(b) == -1, "lift is not v -> -v")
    tt = sp.Symbol("t")
    need(sp.Rational(1, 2) * 1 == (tt / 2).subs(tt, 1),
         "time one of V/2 is time 1/2 of V")
    VALUES["rel_weights"] = " ".join(map(str, rel))


@item("Y02")
def y02():
    # dynamics.tex:215-223, 276-280 H_*(Y) = Z, 0, Z^6, 0, Z; e = (1, 6, 1)
    Y = world()["Y"]
    ranks = [Y.get(k, (0, {}))[0] for k in range(5)]
    need(all(not t for _, t in Y.values()), "Y has torsion")
    need(ranks == [1, 0, 6, 0, 1], f"ranks {ranks}")
    need([Y[2 * k][0] for k in range(3)] == [1, 6, 1], "e = (1,6,1)")
    VALUES["H_Y"] = " ".join(str(r) for r in ranks)


@item("Y03")
def y03():
    # added: chi(Y) = 8 = chi of the four fixed exceptional curves
    Y = world()["Y"]
    fixed = len(half_turn_fixed_points()) ** 2
    need(euler(Y) == fixed * euler(cp(1)), f"chi(Y) = {euler(Y)}")
    need(euler(Y) == 8, "chi(Y) = 8")


# ================================================= counts.tex: the table

@item("K01")
def k01():
    # morse.tex:186-193, counts.tex:46-50 d((Z/p)^a + (Z/q)^b) = max(a, b)
    for p, q in ((2, 3), (2, 5), (3, 5)):
        for a_ in range(9):
            for b_ in range(9):
                tors = {p: a_, q: b_}
                tors = {o: c for o, c in tors.items() if c}
                got = gen_explicit(tors)
                need(got == max(a_, b_), f"d = {got} for {p}^{a_} {q}^{b_}")
                if a_ + b_ and a_ <= 4 and b_ <= 4:
                    ent = [p] * a_ + [q] * b_
                    diag = [[ent[i] if i == j else 0 for j in range(len(ent))]
                            for i in range(len(ent))]
                    full = [x for x in invariant_factors(diag) if x > 1]
                    red = diag_invariant_factors([p] * a_ + [q] * b_)
                    need(full == red, "gcd/lcm reduction != sympy SNF")
    for a_ in range(1, 6):          # a single prime: no merging, a + b
        need(len(diag_invariant_factors([2] * (2 * a_))) == 2 * a_, "p = q")


@item("K02")
def k02():
    # counts.tex:54-62 Kunneth: no Tor terms; convolution with e
    W = world()
    need(not W["torC"] and not W["torM"], "Tor terms in C_m or M_m")
    for mv in M_SAMPLES:
        need(not W["ex"][mv]["torC"] and not W["ex"][mv]["torM"],
             f"Tor terms at m = {mv}")
    X = W["X"]
    for key, e in (("C", [1, 1]), ("M", [1, 6, 1])):
        for base in (1, 2):
            for p in (2, 3):
                xs = profile(X, base, p)
                conv = [sum(e[k] * (xs[j - k - 1] if 0 <= j - k - 1 < len(xs)
                                    else 0) for k in range(len(e)))
                        for j in range(1, len(xs) + len(e))]
                need(profile(W[key], base, p) == conv,
                     f"{key} {p}-profile is not e * profile")


def table_rows(key):
    W = world()
    g = W[key]
    rows = {}
    for base in (1, 2):
        rows[base] = (profile(g, base, 2), profile(g, base, 3),
                      profile(g, base, gen=gen_sym))
    need(rows[1] == rows[2], f"{key}: odd and even lists differ")
    for mv in M_SAMPLES:
        ge = W["ex"][mv][key]
        for base in (1, 2):
            gens = rows[base][2]
            for j in range(1, 16):
                t = ge.get(base + 2 * j, (0, {}))[1]
                want = gens[j - 1] * mv if j <= len(gens) else 0
                need(gen_explicit(t) == want,
                     f"{key} m = {mv} degree {base + 2 * j}: SNF count")
    return rows[1]


@item("K03")
def k03():
    # counts.tex:73-75 C_m rows 24, 32, 34
    two, three, gens = table_rows("C")
    need(two == [2, 4, 4, 4, 4, 4, 2], f"2-primary {two}")
    need(three == [1, 4, 7, 8, 7, 4, 1], f"3-primary {three}")
    need(gens == [2, 4, 7, 8, 7, 4, 2], f"generators {gens}")
    need([sum(two), sum(three), sum(gens)] == [24, 32, 34], "sums")
    VALUES["C_2primary"] = " ".join(map(str, two))
    VALUES["C_3primary"] = " ".join(map(str, three))
    VALUES["C_generators"] = " ".join(map(str, gens))
    VALUES["C_sums"] = f"{sum(two)} {sum(three)} {sum(gens)}"


@item("K04")
def k04():
    # counts.tex:77-79 M_m rows 96, 128, 140
    two, three, gens = table_rows("M")
    need(two == [2, 14, 16, 16, 16, 16, 14, 2], f"2-primary {two}")
    need(three == [1, 9, 23, 31, 31, 23, 9, 1], f"3-primary {three}")
    need(gens == [2, 14, 23, 31, 31, 23, 14, 2], f"generators {gens}")
    need([sum(two), sum(three), sum(gens)] == [96, 128, 140], "sums")
    VALUES["M_2primary"] = " ".join(map(str, two))
    VALUES["M_3primary"] = " ".join(map(str, three))
    VALUES["M_generators"] = " ".join(map(str, gens))
    VALUES["M_sums"] = f"{sum(two)} {sum(three)} {sum(gens)}"


@item("K05")
def k05():
    # counts.tex:90-94 sum t_i(C_m) = 2*34m = 68m, sum t_i(M_m) = 280m
    W = world()
    tc, tm = t_total(W["C"], gen_sym), t_total(W["M"], gen_sym)
    need(2 * 34 == 68 and 2 * 140 == 280, "printed products")
    need(zero(tc - 68 * m), f"sum t_i(C_m) = {tc}")
    need(zero(tm - 280 * m), f"sum t_i(M_m) = {tm}")
    for mv in M_SAMPLES:
        ex = W["ex"][mv]
        need(t_total(ex["C"], gen_explicit) == 68 * mv, f"C, m = {mv}")
        need(t_total(ex["M"], gen_explicit) == 280 * mv, f"M, m = {mv}")
    VALUES["t_sums"] = f"{per_m(tc)} {per_m(tm)}"


@item("K06")
def k06():
    # counts.tex:95-99 b(C) = 2b(X), b(M) = 8b(X); lambda 20+488m, 80+1968m
    W = world()
    bX, bC, bM = betti(W["X"]), betti(W["C"]), betti(W["M"])
    need(zero(bC - 2 * bX) and zero(bM - 8 * bX), "free ranks")
    lc, lm = lam(W["C"]), lam(W["M"])
    need(zero(lc - (20 + 488 * m)), f"lambda(C_m) = {lc}")
    need(zero(lm - (80 + 1968 * m)), f"lambda(M_m) = {lm}")
    for mv in M_SAMPLES:
        ex = W["ex"][mv]
        need(lam(ex["C"], gen_explicit) == 20 + 488 * mv, f"C, m = {mv}")
        need(lam(ex["M"], gen_explicit) == 80 + 1968 * mv, f"M, m = {mv}")
    VALUES["lambda_C"] = "%d %d" % affine(lc)
    VALUES["lambda_M"] = "%d %d" % affine(lm)


@item("K07")
def k07():
    # counts.tex:100-105 four times per prime; max adds 2m, 12m; 4m
    c2, c3, cg = table_rows("C")
    m2, m3, mg = table_rows("M")
    need(sum(m2) == 4 * sum(c2) and sum(m3) == 4 * sum(c3), "four times")
    add_c, add_m = sum(cg) - sum(c3), sum(mg) - sum(m3)
    need((add_c, add_m) == (2, 12), f"max adds {add_c}, {add_m}")
    need(12 - 4 * 2 == 4 == sum(mg) - 4 * sum(cg), "(12 - 4*2) = 4")


@item("K08")
def k08():
    # counts.tex:107-110, introduction.tex:152-154 lambda(M) - 4 lambda(C) = 16m
    W = world()
    gap = sp.expand(lam(W["M"]) - 4 * lam(W["C"]))
    need(2 * (280 - 4 * 68) == 16, "printed 2(280 - 4*68)")
    need(zero(gap - 16 * m), f"gap = {gap}")
    for mv in M_SAMPLES:
        ex = W["ex"][mv]
        g_ = lam(ex["M"], gen_explicit) - 4 * lam(ex["C"], gen_explicit)
        need(g_ == 16 * mv, f"gap at m = {mv}: {g_}")
    VALUES["gap"] = "%d %d" % affine(gap)


# ================================================= the theorem

@item("T01")
def t01():
    # counts.tex:4-11, 117-118 real dimensions 18, 20, 22 >= 9
    W = world()
    dims = []
    for key in ("X", "C", "M"):
        D = top_degree(W[key])
        need(W[key][D] == (1, {}), f"H_top({key}) != Z")
        dims.append(D)
    need(dims == [18, 20, 22], f"dimensions {dims}")
    need(2 * 9 == 18 and 18 + 2 == 20 and 18 + 4 == 22, "printed dimensions")
    need(min(dims[1:]) >= 9, "D >= 9")


@item("T02")
def t02():
    # counts.tex:114-120, morse.tex:164, 178 index counts of h_m
    C = world()["C"]
    cs = []
    for i in range(21):
        r = C.get(i, (0, {}))[0]
        ci = sp.expand(r + t_deg(C, i) + (t_deg(C, i - 1) if i else 0))
        cs.append(ci)
    need(zero(sum(cs) - lam(C)), f"sum c_i = {sp.expand(sum(cs))}")
    need(zero(sum(cs) - (20 + 488 * m)), "sum c_i != 20 + 488m")
    need(cs[0] == 1 and cs[20] == 1 and cs[1] == 0 and cs[19] == 0,
         "c_0, c_1, c_19, c_20")
    alt = sp.expand(sum((-1) ** i * c for i, c in enumerate(cs)))
    need(alt == 20, f"alternating sum {alt}")
    VALUES["index_counts_C"] = " ".join("%d,%d" % affine(c) for c in cs)


@item("T03")
def t03():
    # counts.tex:122-126, dynamics.tex:292-306 4 #Crit(h_m) = 80 + 1952m
    comps = len(half_turn_fixed_points()) ** 2
    fix = sp.expand(comps * lam(world()["C"]))
    need(comps == 4, "four fixed components")
    need(zero(fix - (80 + 1952 * m)), f"#Fix = {fix}")
    VALUES["fix"] = "%d %d" % affine(fix)


def printed_delta():
    return Q(1, 127) if CONTROL == "delta-127" else Q(1, 128)


@item("T04")
def t04():
    # counts.tex:131-137 16m/(80+1968m) = m/(5+123m) >= 1/128 iff m >= 1
    W = world()
    sm, fix = lam(W["M"]), 4 * lam(W["C"])
    ratio = sp.cancel((sm - fix) / sm)
    need(zero(sp.cancel(ratio - 16 * m / (80 + 1968 * m))), "16m/(80+1968m)")
    need(zero(sp.cancel(ratio - m / (5 + 123 * m))), f"ratio {ratio}")
    num, den = sp.fraction(sp.together(ratio))
    n0, n1 = affine(num)
    d0, d1 = affine(den)
    g = math.gcd(n0, n1, d0, d1)
    delta = printed_delta()
    diff_num, diff_den = sp.fraction(sp.together(ratio - delta))
    c0, c1 = affine(diff_num)
    need(c1 > 0 and c0 == -c1, f"numerator of ratio - delta: {diff_num}")
    need(affine(diff_den)[0] > 0 and affine(diff_den)[1] >= 0,
         "denominator positive for m >= 0")
    for mv in range(0, 6):
        r = Fr(16 * mv, 80 + 1968 * mv)
        need((r >= Fr(delta.p, delta.q)) == (mv >= 1), f"m = {mv}")
    VALUES["deficit_ratio"] = f"{n0 // g} {n1 // g} {d0 // g} {d1 // g}"


@item("T05")
def t05():
    # counts.tex:138-140 m = max{1, ceil((R-80)/1968)} gives SM >= R
    Rs = [Fr(k, 8) for k in range(1, 80001)]
    Rs += [80 + 1968 * k + e for k in range(1, 201)
           for e in (Fr(-1), Fr(-1, 1000), Fr(0), Fr(1, 1000))]
    for R in Rs:
        mm = max(1, math.ceil((R - 80) / 1968))
        need(80 + 1968 * mm >= R, f"R = {R}")


@item("T06")
def t06():
    # introduction.tex:37-52, main.tex:44-48 Fix <= (127/128) SM for m >= 1
    W = world()
    sm, fix = lam(W["M"]), 4 * lam(W["C"])
    delta = Q(1, 128)
    need(1 - delta == Q(127, 128), "1 - delta")
    need(zero(127 * sm - 128 * fix - 80 * (m - 1)), "80(m - 1)")
    need(zero((127 * sm - 128 * fix).subs(m, 1)), "equality at m = 1")
    need(zero(sm - (80 + 1968 * m)) and zero(fix - (80 + 1952 * m)),
         "the theorem's two counts")


@item("T07")
def t07():
    # added: r(m) = m/(5+123m) increases from 1/128 to the limit 1/123
    r = m / (5 + 123 * m)
    step = sp.cancel(r.subs(m, m + 1) - r)
    need(zero(sp.cancel(step - 5 / ((5 + 123 * m) * (128 + 123 * m)))), "step")
    need(r.subs(m, 1) == Q(1, 128), "r(1)")
    lim = sp.limit(r, m, sp.oo)
    need(lim == Q(1, 123), f"limit {lim}")
    need(zero(sp.cancel(Q(1, 123) - r - 5 / (123 * (5 + 123 * m)))), "gap")
    # r(m) >= delta iff m >= 5 delta/(1 - 123 delta), for 0 < delta < 1/123
    for dl in (Q(1, 124), Q(1, 125), Q(1, 127), Q(1, 128), Q(1, 200)):
        m0 = max(1, sp.ceiling(5 * dl / (1 - 123 * dl)))
        need(r.subs(m, m0) >= dl, f"r({m0}) < {dl}")
        need(m0 == 1 or r.subs(m, m0 - 1) < dl, f"r({m0 - 1}) >= {dl}")
    VALUES["delta"] = f"{fmt(r.subs(m, 1))} {fmt(lim)}"


@item("T08")
def t08():
    # added: Lefschetz, 4 chi(C_m) = chi(M_m) = 80
    W = world()
    C = W["C"]
    signed = sp.expand(sum(
        (-1) ** i * (C.get(i, (0, {}))[0] + t_deg(C, i)
                     + (t_deg(C, i - 1) if i else 0)) for i in range(21)))
    need(signed == euler(C), f"signed index count {signed} != chi(C_m)")
    need(4 * signed == euler(W["M"]) == 80,
         f"4 * signed count {4 * signed}, chi(M_m) = {euler(W['M'])}")
    VALUES["lefschetz"] = f"{4 * signed} {euler(W['M'])}"


# ================================================= remarks

def field_betti(g, p):
    tot = 0
    degs = sorted(g)
    for i in range(min(degs), max(degs) + 2):
        r = g.get(i, (0, {}))[0]
        ti = p_rank(g.get(i, (0, {}))[1], p)
        tprev = p_rank(g.get(i - 1, (0, {}))[1], p)
        tot += r + ti + tprev
    return sp.expand(tot)


@item("R01")
def r01():
    # counts.tex:143-153 field Betti numbers 80+1792m, 80+1920m, 80+1408m
    M = world()["M"]
    vals = [field_betti(M, p) for p in (2, 3, 5)]
    want = [80 + 1792 * m, 80 + 1920 * m, 80 + 1408 * m]
    need(all(zero(v - w) for v, w in zip(vals, want)), f"{vals}")
    need(zero(vals[2] - betti(M)), "characteristic 0 equals b(M_m)")
    for v in vals[:2]:
        c0, c1 = affine(80 + 1952 * m - v)
        need(c0 == 0 and c1 > 0, "not below 80 + 1952m")
    VALUES["field_betti"] = " ".join("%d %d" % affine(v) for v in vals)


@item("R02")
def r02():
    # counts.tex:156-174 minimal Chern number 1; cyclic bound 80 + 1920m
    W = world()
    M = W["M"]
    deg_TE, deg_normal = 2, -1
    N = deg_TE + deg_normal
    need(N == 1 and 2 * N == 2, "minimal Chern number 1, grading mod 2")
    tot = 0
    for parity in (1, 0):
        T = parity_torsion(M, parity)
        need(per_m(p_rank(T, 2)) == 96 and per_m(p_rank(T, 3)) == 128,
             "per-parity multiplicities 96m, 128m")
        d = gen_sym(T)
        need(per_m(d) == 128, f"generators per parity {d}")
        tot += d
        for mv in M_SAMPLES:
            Te = parity_torsion(W["ex"][mv]["M"], parity)
            need(gen_explicit(Te) == 128 * mv, f"SNF per parity, m = {mv}")
    bound = sp.expand(betti(M) + 2 * tot)
    need(zero(bound - (80 + 1920 * m)), f"bound {bound}")
    gap = sp.expand(80 + 1952 * m - bound)
    need(zero(gap - 32 * m), f"gap {gap}")
    VALUES["floer"] = "%d %d " % affine(bound) + str(per_m(gap))


# ================================================= morse.tex, handles

@item("M01")
def m01():
    # morse.tex:20-42 sum rank C_i = sum rho_i + 2 sum rank B_i; instances
    for N in range(1, 9):
        rho = sp.symbols(f"rho0:{N}")
        B = list(sp.symbols(f"B0:{N}"))
        B[N - 1] = 0
        C = [rho[i] + B[i] + (B[i - 1] if i else 0) for i in range(N)]
        need(zero(sum(C) - sum(rho) - 2 * sum(B)), f"N = {N}")
    for p in (2, 3):
        dims, bds = surface_chain_complex(p)
        hom, brank = chain_homology(dims, bds)
        for i in range(len(dims)):
            rho, tors = hom[i]
            need(dims[i] == rho + brank[i] + (brank[i - 1] if i else 0),
                 f"rank C_{i}")
            need(brank[i] >= len(tors), f"rank B_{i} < tau_{i}")


@item("M02")
def m02():
    # morse.tex:59-70, 85-90, 116-119 side boundary values +-T^2; homotopy
    T, s = sp.symbols("T s", positive=True)
    for du, dv in ((1, 1), (1, 2), (2, 1), (2, 2)):
        u = sp.symbols(f"u0:{du}", real=True)
        v = sp.symbols(f"v0:{dv}", real=True)
        lam_ = sp.Symbol("lam", real=True)
        Qf = -sum(x ** 2 for x in u) + sum(y ** 2 for y in v)
        G = sum(x ** 2 for x in u) + sum(y ** 2 for y in v) - T ** 2
        need(zero(Qf - (T ** 2 - 2 * sum(x ** 2 for x in u)) - G),
             "Q = T^2 - 2|u|^2 on the sphere")
        # Lagrange system grad Q = lam grad G: it factors as
        # -2 u_k (1 + lam) = 0 and 2 v_k (1 - lam) = 0
        for x in u:
            need(zero(sp.diff(Qf, x) - lam_ * sp.diff(G, x)
                      + 2 * x * (1 + lam_)), "u-equation")
        for y in v:
            need(zero(sp.diff(Qf, y) - lam_ * sp.diff(G, y)
                      - 2 * y * (1 - lam_)), "v-equation")
        allzero = {x: 0 for x in u + v}
        need(zero(G.subs(allzero) + T ** 2),
             "lam != +-1 forces u = v = 0, which is off the sphere")
        # lam = -1: v = 0, so |u| = T and Q = -T^2; lam = 1: u = 0, Q = T^2
        need(zero(Qf.subs({y: 0 for y in v}) + sum(x ** 2 for x in u))
             and zero((G + T ** 2).subs({y: 0 for y in v})
                      - sum(x ** 2 for x in u)), "branch lam = -1")
        need(zero(Qf.subs({x: 0 for x in u}) - sum(y ** 2 for y in v))
             and zero((G + T ** 2).subs({x: 0 for x in u})
                      - sum(y ** 2 for y in v)), "branch lam = 1")
    # with T^2 > A > 0 both values +-T^2 lie outside [-A, A]
    for Av, Tv2 in ((Q(1), Q(2)), (Q(5, 3), Q(7, 4)), (Q(100), Q(101))):
        need(Tv2 > Av and -Tv2 < -Av, "T^2 > A puts +-T^2 outside [-A, A]")
    vv_ = sp.Symbol("vv", nonnegative=True)
    uu_ = sp.Symbol("uu", nonnegative=True)
    drop = (-uu_ + vv_) - (-uu_ + (1 - s) ** 2 * vv_)
    need(zero(drop - s * (2 - s) * vv_), "Q decreases by s(2-s)|v|^2")
    for sv in (Q(0), Q(1, 3), Q(1, 2), Q(1)):
        need(sv * (2 - sv) >= 0 and (1 - sv) ** 2 <= 1, "s in [0,1]")


@item("M03")
def m03():
    # morse.tex:137-157 cutoff constants L + C(K0/R + 2L) < cR for large R
    L, C, K0, R, c, zz = sp.symbols("L C K0 R c z", positive=True)
    need(zero(L + (K0 + 2 * L * R) * (C / R) - (L + C * (K0 / R + 2 * L))),
         "transition-annulus bound")
    need(zero((c * zz - L).subs(zz, L / c)), "critical points in |z| <= L/c")
    bound1 = L + C * K0 + 2 * C * L
    need(zero(sp.expand(bound1 - (L + C * (K0 / R + 2 * L))
                        - C * K0 * (1 - 1 / R))), "R >= 1 comparison")
    for vals in ((1, 1, 1, 1), (2, 3, 5, Q(1, 7)), (Q(1, 2), 4, 9, 3)):
        sub = dict(zip((L, C, K0, c), vals))
        Rstar = bound1.subs(sub) / sub[c]
        Rv = max(Q(1), Rstar) + 1
        need((L + C * (K0 / R + 2 * L)).subs(sub).subs(R, Rv)
             < (c * R).subs(sub).subs(R, Rv), f"{vals}")


@item("H01")
def h01():
    # handles.tex:69-82 sum rank C_i - lambda = 2 sum (rank B_i - t_i)
    for N in range(1, 9):
        r = sp.symbols(f"r0:{N}")
        t = sp.symbols(f"t0:{N}")
        B = list(sp.symbols(f"B0:{N}"))
        B[N - 1] = 0
        C = [r[i] + B[i] + (B[i - 1] if i else 0) for i in range(N)]
        lam_ = sum(r) + 2 * sum(t)
        need(zero(sum(C) - lam_ - 2 * sum(B[i] - t[i] for i in range(N))),
             f"N = {N}")


@item("H02")
def h02():
    # handles.tex:27-65, 92-121, 174-184 dimension bookkeeping, D >= 9
    for D in range(9, 65):
        need(3 - (D - 1) < 0, "3 - (D-1) < 0")
        need(min(D, D - 1, D - 3, D - 2) >= 2, "reversed indices >= 2")
        for i in range(2, D - 2):
            need(D - i >= 3, "D - i >= 3")
            cases = [(i >= 3 and D - 1 - i >= 3), i == 2, i == D - 3]
            need(sum(cases) == 1, f"case split at D = {D}, i = {i}")
            if i == D - 3:
                need(D - (i + 1) == 2, "reversal gives index 2")
        need(2 + 2 + 1 - (D - 1) < 0, "2+2+1-(D-1) < 0")
        need(D - 1 >= 8, "D - 1 >= 8")


@item("D01")
def d01():
    # dynamics.tex:45-66 m <= LTm with 0 < T < 1/L forces m = 0
    L, T, mm, th = sp.symbols("L T mm theta", positive=True)
    need(zero((L / T) * T * (T * mm) - L * T * mm), "(L/T) T (Tm) = LTm")
    need(zero(mm - L * T * mm - (1 - L * T) * mm), "(1 - LT) m")
    one_minus = (1 - L * T).subs(T, th / L)
    need(zero(one_minus - (1 - th)), "T = theta/L")
    for tv in (Q(1, 1000), Q(1, 2), Q(999, 1000)):
        need(one_minus.subs(th, tv) > 0, "1 - LT > 0 for T < 1/L")
    # observation: for a T-periodic orbit |y(t) - y(t0)| <= m min(s, T - s)
    # with s = |t - t0|, whose integral over a period is T^2/4, so the step
    # gives m <= LTm/4 and tau = min(eta, 4/L) would do
    u = sp.Symbol("u", positive=True)
    avg = sp.integrate(u, (u, 0, T / 2)) + sp.integrate(T - u, (u, T / 2, T))
    need(zero(avg - T ** 2 / 4), f"periodic average {avg}")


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
    lines = ["family347 canonical summary v1", f"source_commit {SOURCE_COMMIT}"]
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
    WORLD.clear()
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

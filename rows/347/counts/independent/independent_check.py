#!/usr/bin/env python3
"""Independent exact checker for row 347 (family347).

Paper: "Hamiltonian Fixed Points Below the Stable Morse Number in Dimension
Twenty-Two", openai/math commit fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb.

This program was written from TASK.md and the six TeX files in this
directory only.  All verdicts use exact arithmetic: Python integers,
fractions.Fraction, an own sparse integer Smith normal form, an own type
for quantities c0 + c1*m, and own polynomial types.  sympy is used only as
an independent cross-check of the Lagrange systems in item M02.  No assert
statement is used, so "python -O" gives the same output.

Usage:
    python independent_check.py [--negative-control NAME]
"""

import hashlib
import math
import sys
from fractions import Fraction

PINNED_SUMMARY_SHA256 = "21c26c03eca07911f2a248cb84b0032e39a3193daa990c4fd96e69d6355fe10b"
SOURCE_COMMIT = "fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb"

CHECK_M = (1, 2, 3, 4, 5)       # explicit confirmation of every m-affine count
PROJ_D = 4                      # geometry.tex:374 (Lemma geo:projection with d = 4)
AMBIENT_N = 2 * PROJ_D + 1      # CP^(2d+1) = CP^9
GRID_SIZES = (3, 4)             # triangulations of the torus used for S05

CONTROLS = {
    "zeta6-action": "S02",
    "blowup-c-shifts": "X01",
    "drop-P1xP1": "X02",
    "sum-primes": "K08",
    "mod2-grading": "K05",
    "delta-127": "T04",
}

ITEM_IDS = (
    "S01", "S02", "S03", "S04", "S05", "S06", "S07", "P01", "B01", "B02",
    "X01", "X02", "X03", "X04", "Y01", "Y02", "Y03", "K01", "K02", "K03",
    "K04", "K05", "K06", "K07", "K08", "T01", "T02", "T03", "T04", "T05",
    "T06", "T07", "T08", "R01", "R02", "M01", "M02", "M03", "H01", "H02",
    "D01",
)

VALUE_SPEC = (
    ("zeta_minus_one_p2", "S02"), ("zeta_minus_one_p3", "S02"),
    ("snf_p2", "S02"), ("snf_p3", "S02"),
    ("H_S2", "S05"), ("H_S3", "S05"),
    ("b_centers", "S06"), ("b_X", "X01"),
    ("tors_a", "X03"), ("tors_q", "X03"),
    ("chi", "X04"), ("H_Y", "Y02"), ("rel_weights", "Y01"),
    ("C_2primary", "K03"), ("C_3primary", "K03"),
    ("C_generators", "K03"), ("C_sums", "K03"),
    ("M_2primary", "K04"), ("M_3primary", "K04"),
    ("M_generators", "K04"), ("M_sums", "K04"),
    ("t_sums", "K05"), ("lambda_C", "K06"), ("lambda_M", "K06"),
    ("gap", "K08"), ("index_counts_C", "T02"), ("fix", "T03"),
    ("deficit_ratio", "T04"), ("delta", "T07"), ("lefschetz", "T08"),
    ("field_betti", "R01"), ("floer", "R02"),
)

# Values stated in the TeX (comparison targets only; nothing below is
# computed from them).
TEX_SURFACE_TORSION = {2: [2, 2], 3: [3]}          # geometry.tex:45
TEX_A = [2, 2, 2, 2, 2, 2]                         # counts.tex:34
TEX_Q = [1, 3, 4, 4, 3, 1]                         # counts.tex:34
TEX_E = {"C": [1, 1], "M": [1, 6, 1]}              # counts.tex:61-62
TEX_TABLE = {                                      # counts.tex:73-79
    "C": ([2, 4, 4, 4, 4, 4, 2], [1, 4, 7, 8, 7, 4, 1],
          [2, 4, 7, 8, 7, 4, 2], (24, 32, 34)),
    "M": ([2, 14, 16, 16, 16, 16, 14, 2], [1, 9, 23, 31, 31, 23, 9, 1],
          [2, 14, 23, 31, 31, 23, 14, 2], (96, 128, 140)),
}


class Missing(Exception):
    """A prerequisite object could not be computed."""


class NonAffine(Missing):
    """A quantity that should be affine in m is not."""


class UsageError(Exception):
    pass


# ---------------------------------------------------------------------------
# Affine functions c0 + c1*m of the family parameter m.
# ---------------------------------------------------------------------------

class Aff:
    __slots__ = ("c0", "c1")

    def __init__(self, c0=0, c1=0):
        self.c0 = c0
        self.c1 = c1

    @staticmethod
    def lift(x):
        if isinstance(x, Aff):
            return x
        if isinstance(x, int):
            return Aff(x, 0)
        raise TypeError("cannot lift %r to an affine function" % (x,))

    def __add__(self, other):
        o = Aff.lift(other)
        return Aff(self.c0 + o.c0, self.c1 + o.c1)

    __radd__ = __add__

    def __neg__(self):
        return Aff(-self.c0, -self.c1)

    def __sub__(self, other):
        return self + (-Aff.lift(other))

    def __rsub__(self, other):
        return Aff.lift(other) - self

    def __mul__(self, other):
        if isinstance(other, int):
            return Aff(self.c0 * other, self.c1 * other)
        o = Aff.lift(other)
        if o.c1 == 0:
            return Aff(self.c0 * o.c0, self.c1 * o.c0)
        if self.c1 == 0:
            return Aff(self.c0 * o.c0, self.c0 * o.c1)
        raise NonAffine("product of two m-dependent multiplicities")

    __rmul__ = __mul__

    def __eq__(self, other):
        if isinstance(other, (int, Aff)):
            o = Aff.lift(other)
            return self.c0 == o.c0 and self.c1 == o.c1
        return NotImplemented

    def __ne__(self, other):
        r = self.__eq__(other)
        return r if r is NotImplemented else not r

    def __hash__(self):
        return hash((self.c0, self.c1))

    def at(self, m):
        return self.c0 + self.c1 * m

    def token(self):
        return "%d,%d" % (self.c0, self.c1)

    def __repr__(self):
        return "(%d%+dm)" % (self.c0, self.c1)


def aff_max(values):
    """Maximum of affine functions, required to be one of them for all m >= 1."""
    vals = [Aff.lift(v) for v in values]
    if not vals:
        return Aff(0, 0)
    for cand in vals:
        if all(cand.c1 >= o.c1 and cand.at(1) >= o.at(1) for o in vals):
            return cand
    raise NonAffine("degreewise maximum is not one affine function for m >= 1")


def aff_sum(values):
    total = Aff(0, 0)
    for v in values:
        total = total + v
    return total


# ---------------------------------------------------------------------------
# Small integer helpers.
# ---------------------------------------------------------------------------

def prime_factors(n):
    n = abs(n)
    out = []
    p = 2
    while p * p <= n:
        if n % p == 0:
            out.append(p)
            while n % p == 0:
                n //= p
        p += 1
    if n > 1:
        out.append(n)
    return out


def ceil_div(a, b):
    return -((-a) // b)


def ceil_frac(x):
    return -((-x.numerator) // x.denominator)


def fmt_q(x):
    x = Fraction(x)
    if x.denominator == 1:
        return str(x.numerator)
    return "%d/%d" % (x.numerator, x.denominator)


def matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B)))
             for j in range(len(B[0]))] for i in range(len(A))]


def identity(n):
    return [[1 if i == j else 0 for j in range(n)] for i in range(n)]


def matsub(A, B):
    return [[A[i][j] - B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def det2(M):
    return M[0][0] * M[1][1] - M[0][1] * M[1][0]


def perm_sign(perm):
    sign = 1
    p = list(perm)
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                sign = -sign
    return sign


def pmul(a, b):
    """Product of integer coefficient lists (index = exponent)."""
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return ptrim(out)


def ptrim(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return a


def trim_list(a):
    return ptrim(a)


# ---------------------------------------------------------------------------
# Integer Smith normal form by row and column operations (sparse).
# ---------------------------------------------------------------------------

def _row_add(rows, cols, dst, src, k):
    """row dst += k * row src."""
    if k == 0:
        return
    rd = rows.get(dst)
    if rd is None:
        rd = {}
        rows[dst] = rd
    for c, v in list(rows[src].items()):
        nv = rd.get(c, 0) + k * v
        if nv:
            rd[c] = nv
            cols[c][dst] = nv
        else:
            rd.pop(c, None)
            cols[c].pop(dst, None)
    if not rd:
        del rows[dst]


def _col_add(rows, cols, dst, src, k):
    """column dst += k * column src."""
    if k == 0:
        return
    cd = cols.get(dst)
    if cd is None:
        cd = {}
        cols[dst] = cd
    for r, v in list(cols[src].items()):
        nv = cd.get(r, 0) + k * v
        if nv:
            cd[r] = nv
            rows[r][dst] = nv
        else:
            cd.pop(r, None)
            rows[r].pop(dst, None)
    if not cd:
        del cols[dst]


def smith_invariants(entries):
    """Nonzero Smith diagonal d1 | d2 | ... (positive) of a sparse integer
    matrix given as {(row, col): value}.  Elementary integer row and column
    operations only; the pivot is a least nonzero entry, and a pivot that
    does not divide the rest of the matrix is replaced by adding a row."""
    rows = {}
    cols = {}
    for (r, c), v in entries.items():
        if v:
            rows.setdefault(r, {})[c] = v
            cols.setdefault(c, {})[r] = v
    diag = []
    while rows:
        best = None
        for r, rd in rows.items():
            for c, v in rd.items():
                a = abs(v)
                if best is None or a < best[0]:
                    best = (a, r, c)
                    if a == 1:
                        break
            if best[0] == 1:
                break
        _, r, c = best
        while True:
            pv = rows[r][c]
            moved = False
            for r2 in [x for x in cols[c] if x != r]:
                q = cols[c][r2] // pv
                _row_add(rows, cols, r2, r, -q)
                if r2 in cols[c]:
                    r = r2
                    moved = True
                    break
            if moved:
                continue
            for c2 in [x for x in rows[r] if x != c]:
                q = rows[r][c2] // pv
                _col_add(rows, cols, c2, c, -q)
                if c2 in rows[r]:
                    c = c2
                    moved = True
                    break
            if moved:
                continue
            bad = None
            if abs(pv) != 1:
                for r2, rd in rows.items():
                    if r2 == r:
                        continue
                    for v in rd.values():
                        if v % pv:
                            bad = r2
                            break
                    if bad is not None:
                        break
            if bad is not None:
                _row_add(rows, cols, r, bad, 1)
                continue
            diag.append(abs(pv))
            del rows[r]
            del cols[c]
            break
    for i in range(len(diag) - 1):
        if diag[i + 1] % diag[i]:
            raise RuntimeError("Smith diagonal is not a divisibility chain")
    return diag


def snf_dense(M):
    return smith_invariants({(i, j): v for i, row in enumerate(M)
                             for j, v in enumerate(row) if v})


def abelian_from_relations(ngens, rows):
    """Z^ngens modulo the row space of the relation rows: (free rank, torsion)."""
    diag = smith_invariants({(i, j): v for i, row in enumerate(rows)
                             for j, v in enumerate(row) if v})
    return ngens - len(diag), [d for d in diag if d > 1]


def diagonal_group(orders):
    """Explicit group (+) Z/o over the list (o = 0 means Z), via the SNF of the
    diagonal relation matrix.  Returns (free rank, invariant factors > 1)."""
    diag = smith_invariants({(i, i): o for i, o in enumerate(orders) if o})
    return len(orders) - len(diag), [d for d in diag if d > 1]


def group_token(free, inv):
    if free == 0 and not inv:
        return "0"
    if not inv:
        return str(free)
    return "%d+%s" % (free, ".".join(str(f) for f in inv))


# ---------------------------------------------------------------------------
# Graded groups: {degree: {order: multiplicity}}, order 0 meaning Z.
# Multiplicities are ints (explicit groups) or Aff (symbolic in m).
# ---------------------------------------------------------------------------

def gg_add_into(acc, deg, order, mult):
    if mult == 0:
        return
    row = acc.setdefault(deg, {})
    new = row.get(order, 0) + mult
    if new == 0:
        row.pop(order, None)
        if not row:
            del acc[deg]
    else:
        row[order] = new


def gg_sum(*groups):
    acc = {}
    for G in groups:
        for d in sorted(G):
            for o, k in sorted(G[d].items()):
                gg_add_into(acc, d, o, k)
    return acc


def gg_shift(G, s):
    return {d + s: dict(row) for d, row in G.items()}


def gg_scale(G, k):
    acc = {}
    for d in sorted(G):
        for o, x in sorted(G[d].items()):
            gg_add_into(acc, d, o, x * k)
    return acc


def gg_to_aff(G):
    return {d: {o: Aff.lift(k) for o, k in row.items()} for d, row in G.items()}


def kunneth(A, B):
    """Integral Kunneth formula on cyclic summands.  Z/a (x) Z/b = Z/gcd(a,b)
    with Z = Z/0, and Tor(Z/a, Z/b) = Z/gcd(a,b) for a, b > 0, else 0.
    Returns (H(A x B), Tor part alone)."""
    tensor = {}
    tor = {}
    for i in sorted(A):
        for a, ma in sorted(A[i].items()):
            for j in sorted(B):
                for b, mb in sorted(B[j].items()):
                    g = math.gcd(a, b)
                    if g != 1:
                        gg_add_into(tensor, i + j, g, ma * mb)
                    if a > 0 and b > 0 and g > 1:
                        gg_add_into(tor, i + j + 1, g, ma * mb)
    return gg_sum(tensor, tor), tor


def cp_homology(n):
    return {2 * k: {0: 1} for k in range(n + 1)}


def point_homology():
    return {0: {0: 1}}


def blowup(A, Zh, c, shifts):
    """geometry.tex:238-243: H(A) (+) sum over the shifts j of H_{i-2j}(Z)."""
    return gg_sum(A, *[gg_shift(Zh, 2 * j) for j in shifts(c)])


def rank_at(G, d):
    return G.get(d, {}).get(0, 0)


def tors_at(G, d):
    return {o: k for o, k in G.get(d, {}).items() if o > 1}


def primary_counts(tors):
    """Number of cyclic summands of order divisible by p, for each prime p."""
    out = {}
    for o in sorted(tors):
        for p in prime_factors(o):
            out[p] = out.get(p, 0) + tors[o]
    return out


def orders_list(row, torsion_only=False):
    out = []
    for o, k in sorted(row.items()):
        if torsion_only and o <= 1:
            continue
        out.extend([o] * k)
    return out


# ---------------------------------------------------------------------------
# Laurent polynomials over Q in named variables (items M02, M03, D01).
# ---------------------------------------------------------------------------

class LP:
    __slots__ = ("t",)

    def __init__(self, terms=None):
        self.t = {}
        if terms:
            for mon, c in terms.items():
                c = Fraction(c)
                if c:
                    self.t[mon] = self.t.get(mon, 0) + c
            self.t = {k: v for k, v in self.t.items() if v}

    @staticmethod
    def var(name, power=1):
        return LP({((name, power),): 1})

    @staticmethod
    def const(c):
        return LP({(): c})

    @staticmethod
    def lift(x):
        return x if isinstance(x, LP) else LP.const(x)

    def __add__(self, other):
        o = LP.lift(other)
        out = dict(self.t)
        for k, v in o.t.items():
            out[k] = out.get(k, 0) + v
        return LP(out)

    __radd__ = __add__

    def __neg__(self):
        return LP({k: -v for k, v in self.t.items()})

    def __sub__(self, other):
        return self + (-LP.lift(other))

    def __rsub__(self, other):
        return LP.lift(other) - self

    def __mul__(self, other):
        o = LP.lift(other)
        out = {}
        for m1, c1 in self.t.items():
            for m2, c2 in o.t.items():
                ex = dict(m1)
                for v, e in m2:
                    ex[v] = ex.get(v, 0) + e
                mon = tuple(sorted((v, e) for v, e in ex.items() if e))
                out[mon] = out.get(mon, 0) + c1 * c2
        return LP(out)

    __rmul__ = __mul__

    def __pow__(self, n):
        out = LP.const(1)
        for _ in range(n):
            out = out * self
        return out

    def is_zero(self):
        return not self.t

    def diff(self, name):
        out = {}
        for mon, c in self.t.items():
            ex = dict(mon)
            e = ex.get(name, 0)
            if e:
                ex[name] = e - 1
                nm = tuple(sorted((v, x) for v, x in ex.items() if x))
                out[nm] = out.get(nm, 0) + c * e
        return LP(out)

    def subs(self, values):
        """Substitute exact rationals for some variables."""
        out = {}
        for mon, c in self.t.items():
            coef = Fraction(c)
            rest = []
            for v, e in mon:
                if v in values:
                    coef *= Fraction(values[v]) ** e
                else:
                    rest.append((v, e))
            key = tuple(rest)
            out[key] = out.get(key, 0) + coef
        return LP(out)

    def value(self):
        if not self.t:
            return Fraction(0)
        if list(self.t) != [()]:
            raise ValueError("not a constant")
        return self.t[()]


def lp_equal(a, b):
    return (LP.lift(a) - LP.lift(b)).is_zero()


# ---------------------------------------------------------------------------
# Univariate polynomials in m with Fraction coefficients (items T04, T07).
# ---------------------------------------------------------------------------

def up_trim(a):
    a = [Fraction(x) for x in a]
    while a and a[-1] == 0:
        a.pop()
    return a


def up_add(a, b):
    n = max(len(a), len(b))
    return up_trim([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)
                    for i in range(n)])


def up_neg(a):
    return [-x for x in a]


def up_mul(a, b):
    if not a or not b:
        return []
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += Fraction(x) * Fraction(y)
    return up_trim(out)


def up_shift1(a):
    """a(m + 1)."""
    out = []
    for k, c in enumerate(a):
        out = up_add(out, [Fraction(c) * math.comb(k, i) for i in range(k + 1)])
    return out


def up_eval(a, x):
    total = Fraction(0)
    for c in reversed(a):
        total = total * x + c
    return total


# ---------------------------------------------------------------------------
# Chain complexes with named cells; the triangulated torus; mapping tori.
# ---------------------------------------------------------------------------

class Complex:
    def __init__(self, cells, bd):
        self.cells = cells      # {dim: [keys]}
        self.bd = bd            # {key: {face key: coefficient}}

    def top(self):
        return max(k for k, v in self.cells.items() if v)


def chain_add(acc, key, c):
    if c == 0:
        return
    new = acc.get(key, 0) + c
    if new:
        acc[key] = new
    else:
        acc.pop(key, None)


def boundary_entries(cx, k):
    low = {key: i for i, key in enumerate(cx.cells.get(k - 1, []))}
    ent = {}
    for j, key in enumerate(cx.cells.get(k, [])):
        for f, c in cx.bd.get(key, {}).items():
            if f not in low:
                raise Missing("boundary face outside the complex")
            if c:
                ent[(low[f], j)] = c
    return ent


def dd_zero(cx):
    for k in sorted(cx.cells):
        for key in cx.cells[k]:
            acc = {}
            for f, c in cx.bd.get(key, {}).items():
                for g, e in cx.bd.get(f, {}).items():
                    chain_add(acc, g, c * e)
            if acc:
                return False
    return True


def homology(cx):
    top = cx.top()
    inv = {0: [], top + 1: []}
    for k in range(1, top + 1):
        inv[k] = smith_invariants(boundary_entries(cx, k))
    out = {}
    for k in range(top + 1):
        dim_c = len(cx.cells.get(k, []))
        rank_out = len(inv[k])
        rank_in = len(inv[k + 1])
        out[k] = {"dimC": dim_c, "rankB": rank_in,
                  "free": dim_c - rank_out - rank_in,
                  "tors": [f for f in inv[k + 1] if f > 1]}
    return out


EDGE_DIRS = ((1, 0), (0, 1), (1, 1))
TRI_SHAPES = (("L", ((0, 0), (1, 0), (1, 1))), ("U", ((0, 0), (0, 1), (1, 1))))


def vadd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def vsub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def vmod(a, n):
    return (a[0] % n, a[1] % n)


def matvec(M, v):
    return (M[0][0] * v[0] + M[0][1] * v[1], M[1][0] * v[0] + M[1][1] * v[1])


def identify_simplex(verts, n):
    """Ordered lifted simplex in Z^2 -> (sign, cell key) of the grid
    triangulation of R^2/(nZ)^2 (unit squares cut along (1,1))."""
    k = len(verts) - 1
    if k == 0:
        return 1, ("v", vmod(verts[0], n))
    hits = []
    if k == 1:
        for d in EDGE_DIRS:
            if vsub(verts[1], verts[0]) == d:
                hits.append((1, ("e", d, vmod(verts[0], n))))
            if vsub(verts[0], verts[1]) == d:
                hits.append((-1, ("e", d, vmod(verts[1], n))))
    elif k == 2:
        vs = sorted(verts)
        for name, offs in TRI_SHAPES:
            for base in verts:
                canon = [vadd(base, o) for o in offs]
                if sorted(canon) == vs:
                    perm = [canon.index(v) for v in verts]
                    hit = (perm_sign(perm), ("t", name, vmod(base, n)))
                    if hit not in hits:
                        hits.append(hit)
    if len(hits) != 1:
        raise Missing("image of a simplex is not a simplex of the triangulation")
    return hits[0]


def grid_torus(n):
    pts = [(i, j) for i in range(n) for j in range(n)]
    cells = {0: [("v", b) for b in pts],
             1: [("e", d, b) for d in EDGE_DIRS for b in pts],
             2: [("t", s, b) for s, _ in TRI_SHAPES for b in pts]}
    lifts = {}
    for b in pts:
        lifts[("v", b)] = [b]
        for d in EDGE_DIRS:
            lifts[("e", d, b)] = [b, vadd(b, d)]
        for s, offs in TRI_SHAPES:
            lifts[("t", s, b)] = [vadd(b, o) for o in offs]
    bd = {}
    face_signs_ok = True
    for k in (1, 2):
        for key in cells[k]:
            vs = lifts[key]
            acc = {}
            for i in range(len(vs)):
                sgn, fkey = identify_simplex(vs[:i] + vs[i + 1:], n)
                if sgn != 1:
                    face_signs_ok = False
                chain_add(acc, fkey, (-1) ** i * sgn)
            bd[key] = acc
    return Complex(cells, bd), lifts, face_signs_ok


def simplicial_checks(cx, lifts, n):
    """(label, ok) pairs: the grid is a simplicial complex, a closed surface,
    and has Euler characteristic 0."""
    out = []
    for k in (0, 1, 2):
        vsets = [tuple(sorted(set(vmod(v, n) for v in lifts[key])))
                 for key in cx.cells[k]]
        out.append(("dim %d simplices have %d distinct vertices" % (k, k + 1),
                    all(len(s) == k + 1 for s in vsets)))
        out.append(("dim %d simplices are determined by their vertex sets" % k,
                    len(set(vsets)) == len(vsets)))
    count = {}
    for key in cx.cells[2]:
        for f in cx.bd[key]:
            count[f] = count.get(f, 0) + 1
    out.append(("every edge lies in exactly two triangles",
                all(count.get(e, 0) == 2 for e in cx.cells[1])))
    euler = len(cx.cells[0]) - len(cx.cells[1]) + len(cx.cells[2])
    out.append(("Euler characteristic of the grid is 0", euler == 0))
    return out


def induced_map(cx, lifts, Z, n):
    """Simplicial map of the linear map Z: key -> (sign, image key).
    Returns the map and checks that it permutes the cells in each dimension
    and commutes with the boundary."""
    phi = {}
    perm_ok = True
    for k in (0, 1, 2):
        images = []
        for key in cx.cells[k]:
            img = [matvec(Z, v) for v in lifts[key]]
            sgn, ikey = identify_simplex(img, n)
            phi[key] = (sgn, ikey)
            images.append(ikey)
        if sorted(images) != sorted(cx.cells[k]):
            perm_ok = False
    chain_ok = True
    for k in (1, 2):
        for key in cx.cells[k]:
            lhs = {}
            for f, c in cx.bd[key].items():
                s, f2 = phi[f]
                chain_add(lhs, f2, s * c)
            s, k2 = phi[key]
            rhs = {}
            for f, c in cx.bd[k2].items():
                chain_add(rhs, f, s * c)
            if lhs != rhs:
                chain_ok = False
    return phi, perm_ok, chain_ok


def mapping_torus(cx, phi):
    """Cells e x {0} ('X', e) and e x (0,1) ('I', e); with (x,1) ~ (phi x, 0):
    d(e x I) = (de) x I + (-1)^dim(e) (phi(e) - e)."""
    top = cx.top()
    cells = {}
    bd = {}
    for k in range(top + 2):
        cells[k] = ([("X", s) for s in cx.cells.get(k, [])]
                    + [("I", s) for s in cx.cells.get(k - 1, [])])
    for k in range(top + 1):
        for s in cx.cells.get(k, []):
            bd[("X", s)] = {("X", f): c for f, c in cx.bd.get(s, {}).items()}
            acc = {}
            for f, c in cx.bd.get(s, {}).items():
                chain_add(acc, ("I", f), c)
            sgn = (-1) ** k
            ps, pkey = phi[s]
            chain_add(acc, ("X", pkey), sgn * ps)
            chain_add(acc, ("X", s), -sgn)
            bd[("I", s)] = acc
    return Complex({k: v for k, v in cells.items() if v}, bd)


def circle_complex():
    acc = {}
    chain_add(acc, "pt", 1)     # end point of the arc
    chain_add(acc, "pt", -1)    # start point of the arc
    return Complex({0: ["pt"], 1: ["arc"]}, {"arc": acc})


def tensor_complex(A, B):
    """Cellular chains of a product: d(a x b) = da x b + (-1)^|a| a x db."""
    cells = {}
    bd = {}
    for p in sorted(A.cells):
        for q in sorted(B.cells):
            for a in A.cells[p]:
                for b in B.cells[q]:
                    cells.setdefault(p + q, []).append((a, b))
                    acc = {}
                    for fa, c in A.bd.get(a, {}).items():
                        chain_add(acc, (fa, b), c)
                    for fb, c in B.bd.get(b, {}).items():
                        chain_add(acc, (a, fb), (-1) ** p * c)
                    bd[(a, b)] = acc
    return Complex(cells, bd)


def complex_euler(cx):
    return sum((-1) ** k * len(v) for k, v in cx.cells.items())


# ---------------------------------------------------------------------------
# The hypotheses (possibly mutated by a negative control) and shared,
# cached computations.
# ---------------------------------------------------------------------------

class Ctx:
    def __init__(self, control):
        self.control = control
        self._cache = {}

    def cached(self, key, fn):
        if key not in self._cache:
            try:
                self._cache[key] = ("ok", fn())
            except Missing as e:
                self._cache[key] = ("missing", str(e))
        status, val = self._cache[key]
        if status == "missing":
            raise Missing(val)
        return val

    # ----- configuration ---------------------------------------------------
    def zeta_element(self, p):
        """zeta_p in the lattice basis (1, omega): zeta_2 = -1 on Z + iZ,
        zeta_3 = omega on Z + zeta_3 Z; the control uses zeta_6 = 1 + zeta_3."""
        if p == 2:
            return (-1, 0)
        if self.control == "zeta6-action":
            return (1, 1)
        return (0, 1)

    @staticmethod
    def omega_square(p):
        """omega^2 = s + t omega: i^2 = -1, zeta_3^2 = -1 - zeta_3."""
        return (-1, 0) if p == 2 else (-1, -1)

    def shifts(self, c):
        if self.control == "blowup-c-shifts":
            return list(range(1, c + 1))
        return list(range(1, c))

    def z3_factors(self):
        if self.control == "drop-P1xP1":
            return ["S3"]
        return ["S3", "CP1", "CP1"]

    def gen_mode(self):
        return "sum-primes" if self.control == "sum-primes" else "max"

    def grading(self):
        return "mod2" if self.control == "mod2-grading" else "degree"

    def t04_delta(self):
        return Fraction(1, 127) if self.control == "delta-127" else Fraction(1, 128)

    # ----- generator counts ------------------------------------------------
    def gen_sym(self, tors):
        counts = primary_counts(tors)
        vals = [counts[p] for p in sorted(counts)]
        if self.gen_mode() == "sum-primes":
            return aff_sum(vals)
        return aff_max(vals)

    def gen_inv(self, inv):
        if self.gen_mode() == "sum-primes":
            return sum(len(prime_factors(f)) for f in inv)
        return len([f for f in inv if f > 1])

    # ----- lattice action --------------------------------------------------
    def zeta_matrix(self, p):
        x, y = self.zeta_element(p)
        s, t = self.omega_square(p)
        # e * 1 = x + y omega;  e * omega = x omega + y omega^2
        return [[x, y * s], [y, x + y * t]]

    def abelianization(self, p):
        return self.cached(("ab", p), lambda: self._abelianization(p))

    def _abelianization(self, p):
        Z = self.zeta_matrix(p)
        a = deck_a(p, Z)
        d = deck_d()
        rows = []
        conj = {}
        for name, g in (("a", a), ("d", d)):
            for idx, l in enumerate(((1, 0), (0, 1))):
                h = aff_compose(aff_compose(g, deck_t(l)), aff_inverse(g))
                A, b = h
                pure = (A == identity_fr(4) and b[0] == 0 and b[1] == 0
                        and b[2].denominator == 1 and b[3].denominator == 1)
                lp = (int(b[2]), int(b[3])) if pure else None
                conj[(name, idx)] = (pure, lp)
                if not pure:
                    raise Missing("conjugate of a lattice translation is not a lattice translation")
                rows.append([0, 0, l[0] - lp[0], l[1] - lp[1]])
        ad = aff_compose(a, d)
        da = aff_compose(d, a)
        comm = aff_compose(ad, aff_inverse(da))
        rows.append([0, 0, 0, 0] if comm == aff_identity(4) else None)
        if rows[-1] is None:
            raise Missing("a and d do not commute")
        rows.append([0, 0, 0, 0])   # t_1 t_2 = t_2 t_1
        free, tors = abelian_from_relations(4, rows)
        return {"free": free, "tors": tors, "conj": conj, "rows": rows}

    # ----- the surfaces S_p (S05) -----------------------------------------
    def surface(self, p):
        return self.cached(("surface", p), lambda: self._surface(p))

    def _surface(self, p):
        Z = self.zeta_matrix(p)
        checks = []
        results = {}
        for n in GRID_SIZES:
            torus, lifts, face_ok = grid_torus(n)
            checks.append(("n=%d: faces of ordered simplices are ordered" % n, face_ok))
            for label, ok in simplicial_checks(torus, lifts, n):
                checks.append(("n=%d: %s" % (n, label), ok))
            checks.append(("n=%d: torus boundary squares to zero" % n, dd_zero(torus)))
            th = homology(torus)
            checks.append(("n=%d: torus homology Z, Z^2, Z" % n,
                           [(th[k]["free"], th[k]["tors"]) for k in range(3)]
                           == [(1, []), (2, []), (1, [])]))
            phi, perm_ok, chain_ok = induced_map(torus, lifts, Z, n)
            checks.append(("n=%d: Z_p permutes vertices, edges and triangles" % n, perm_ok))
            checks.append(("n=%d: induced map is a chain map" % n, chain_ok))
            mt = mapping_torus(torus, phi)
            checks.append(("n=%d: mapping torus boundary squares to zero" % n, dd_zero(mt)))
            sp = tensor_complex(mt, circle_complex())
            checks.append(("n=%d: S_p complex boundary squares to zero" % n, dd_zero(sp)))
            checks.append(("n=%d: S_p complex has cells only in degrees 0..4" % n,
                           sp.top() == 4 and min(sp.cells) == 0))
            hom = homology(sp)
            results[n] = (sp, hom)
        homs = [[(results[n][1][k]["free"], results[n][1][k]["tors"]) for k in range(5)]
                for n in GRID_SIZES]
        checks.append(("homology agrees for grid sizes %s" % (GRID_SIZES,),
                       all(h == homs[0] for h in homs)))
        sp, hom = results[GRID_SIZES[0]]
        G = {}
        for k in range(5):
            gg_add_into(G, k, 0, hom[k]["free"])
            for f in hom[k]["tors"]:
                gg_add_into(G, k, f, 1)
        tokens = [group_token(hom[k]["free"], hom[k]["tors"]) for k in range(5)]
        return {"checks": checks, "H": G, "tokens": tokens, "hom": hom,
                "complexes": [results[n] for n in GRID_SIZES]}

    def hom_S(self, p):
        try:
            data = self.surface(p)
        except Missing as e:
            raise Missing("H_*(S_%d) from the S05 chain complex: %s" % (p, e))
        bad = [label for label, ok in data["checks"] if not ok]
        if bad:
            raise Missing("S_%d chain complex check failed: %s" % (p, bad[0]))
        return data["H"]

    # ----- building blocks -------------------------------------------------
    def factor(self, name):
        """(complex dimension, homology) of a building block."""
        if name == "S2":
            return 2, self.hom_S(2)
        if name == "S3":
            return 2, self.hom_S(3)
        if name == "CP1":
            return 1, cp_homology(1)
        if name == "P1xP1":
            return 2, kunneth(cp_homology(1), cp_homology(1))[0]
        if name == "Y":
            return 2, self.Y()["H"]
        raise Missing("unknown factor %s" % name)

    def center(self, name):
        return self.cached(("center", name), lambda: self._center(name))

    def _center(self, name):
        if name == "Z2":
            dim, H = self.factor("S2")
            return {"dim": dim, "H": H, "tor": {}}
        dim = 0
        H = point_homology()
        tor_all = {}
        for f in self.z3_factors():
            df, Hf = self.factor(f)
            H, tor = kunneth(H, Hf)
            tor_all = gg_sum(tor_all, tor)
            dim += df
        return {"dim": dim, "H": H, "tor": tor_all}

    def half_turn(self):
        return self.cached("half_turn", self._half_turn)

    def _half_turn(self):
        # dynamics.tex:229-231: t.z = e^{2 pi i t} z in the chart at 0.
        weight = {"0": 1}
        # the chart at infinity has coordinate 1/z, so its weight is inverted
        weight["inf"] = -weight["0"]
        half = Fraction(1, 2)
        fixed = []
        chart_report = {}
        for pt in ("0", "inf"):
            lam = (weight[pt] * half) % 1      # e^{2 pi i lam}
            # fixed points of x -> lambda x in this chart: (lambda - 1) x = 0
            only_origin = lam != 0
            chart_report[pt] = only_origin
            if only_origin:
                fixed.append(pt)
            else:
                raise Missing("half-turn fixes a whole chart")
        centers = [(x, y) for x in fixed for y in fixed]
        weights = [(weight[x], weight[y]) for x, y in centers]
        return {"fixed": fixed, "centers": centers, "weights": weights,
                "chart_only_origin": chart_report}

    def Y(self):
        return self.cached("Y", self._Y)

    def _Y(self):
        base_dim, H = self.factor("P1xP1")
        centers = self.half_turn()["centers"]
        c = base_dim - 0            # complex codimension of a point
        for _ in centers:
            H = blowup(H, point_homology(), c, self.shifts)
        return {"H": H, "codim": c, "count": len(centers)}

    # ----- X_m, C_m, M_m ---------------------------------------------------
    def complex_dim(self, name):
        if name == "X":
            return AMBIENT_N
        if name == "C":
            return AMBIENT_N + self.factor("CP1")[0]
        return AMBIENT_N + self.factor("Y")[0]

    def real_dim(self, name):
        return 2 * self.complex_dim(name)

    def center_codim(self, name):
        return AMBIENT_N - self.center(name)["dim"]

    def sym_X(self):
        return self.cached("symX", self._sym_X)

    def _sym_X(self):
        G = gg_to_aff(cp_homology(AMBIENT_N))
        for name in ("Z2", "Z3"):
            Zh = self.center(name)["H"]
            c = self.center_codim(name)
            added = gg_sum(*[gg_shift(Zh, 2 * j) for j in self.shifts(c)])
            G = gg_sum(G, gg_scale(added, Aff(0, 1)))
        return gg_to_aff(G)

    def sym(self, name):
        return self.cached(("sym", name), lambda: self._sym(name))

    def _sym(self, name):
        if name == "X":
            return {"H": self.sym_X(), "tor": {}}
        B = "CP1" if name == "C" else "Y"
        H, tor = kunneth(self.sym_X(), gg_to_aff(self.factor(B)[1]))
        return {"H": gg_to_aff(H), "tor": tor}

    def exp(self, name, m):
        return self.cached(("exp", name, m), lambda: self._exp(name, m))

    def _exp(self, name, m):
        if name == "X":
            G = cp_homology(AMBIENT_N)
            for cname in ("Z2", "Z3"):
                Zh = self.center(cname)["H"]
                c = self.center_codim(cname)
                for _ in range(m):
                    G = blowup(G, Zh, c, self.shifts)
            return {"H": G, "tor": {}}
        B = "CP1" if name == "C" else "Y"
        H, tor = kunneth(self.exp("X", m)["H"], self.factor(B)[1])
        return {"H": H, "tor": tor}

    def exp_deg(self, name, m, d):
        """Explicit group in degree d at m, via the SNF of its diagonal
        relation matrix: (free rank, invariant factors > 1)."""
        return self.cached(("expdeg", name, m, d), lambda: diagonal_group(
            orders_list(self.exp(name, m)["H"].get(d, {}))))

    def exp_agg(self, name, m, parity):
        """SNF of the torsion of all degrees of one parity, aggregated."""
        def build():
            G = self.exp(name, m)["H"]
            orders = []
            for d in sorted(G):
                if d % 2 == parity:
                    orders.extend(orders_list(G[d], torsion_only=True))
            return diagonal_group(orders)[1]
        return self.cached(("expagg", name, m, parity), build)

    def sym_agg(self, name, parity):
        G = self.sym(name)["H"]
        acc = {}
        for d in sorted(G):
            if d % 2 == parity:
                for o, k in tors_at(G, d).items():
                    acc[o] = acc.get(o, Aff(0, 0)) + k
        return {o: k for o, k in acc.items() if k != 0}

    # ----- counts ----------------------------------------------------------
    def degrees(self, name):
        return range(0, self.real_dim(name) + 1)

    def b_sym(self, name):
        G = self.sym(name)["H"]
        return aff_sum(Aff.lift(rank_at(G, d)) for d in sorted(G))

    def b_exp(self, name, m):
        G = self.exp(name, m)["H"]
        return sum(self.exp_deg(name, m, d)[0] for d in sorted(G))

    def t_sym(self, name, d):
        return self.gen_sym(tors_at(self.sym(name)["H"], d))

    def tsum_sym(self, name):
        if self.grading() == "mod2":
            return self.gen_sym(self.sym_agg(name, 1)) + self.gen_sym(self.sym_agg(name, 0))
        G = self.sym(name)["H"]
        return aff_sum(self.t_sym(name, d) for d in sorted(G))

    def tsum_exp(self, name, m):
        if self.grading() == "mod2":
            return (self.gen_inv(self.exp_agg(name, m, 1))
                    + self.gen_inv(self.exp_agg(name, m, 0)))
        G = self.exp(name, m)["H"]
        return sum(self.gen_inv(self.exp_deg(name, m, d)[1]) for d in sorted(G))

    def lam_sym(self, name):
        return self.b_sym(name) + 2 * self.tsum_sym(name)

    def lam_exp(self, name, m):
        return self.b_exp(name, m) + 2 * self.tsum_exp(name, m)

    def chi_sym(self, name):
        G = self.sym(name)["H"]
        return aff_sum(Aff.lift(rank_at(G, d)) * ((-1) ** d) for d in sorted(G))

    def fix_sym(self):
        return self.lam_sym("C") * len(self.half_turn()["centers"])

    def list_rows_sym(self, name):
        """Per parity list ('odd': degrees 1+2j, 'even': 2+2j, j >= 1):
        Affs of the 2-primary, 3-primary and generator counts."""
        G = self.sym(name)["H"]
        D = self.real_dim(name)
        out = {}
        for parity, off in (("odd", 1), ("even", 2)):
            rows = {"2": [], "3": [], "gen": []}
            j = 1
            while off + 2 * j <= D:
                t = tors_at(G, off + 2 * j)
                pc = primary_counts(t)
                rows["2"].append(Aff.lift(pc.get(2, 0)))
                rows["3"].append(Aff.lift(pc.get(3, 0)))
                rows["gen"].append(self.gen_sym(t))
                j += 1
            out[parity] = rows
        return out

    def list_rows_exp(self, name, m):
        D = self.real_dim(name)
        out = {}
        for parity, off in (("odd", 1), ("even", 2)):
            rows = {"2": [], "3": [], "gen": []}
            j = 1
            while off + 2 * j <= D:
                inv = self.exp_deg(name, m, off + 2 * j)[1]
                rows["2"].append(len([f for f in inv if f % 2 == 0]))
                rows["3"].append(len([f for f in inv if f % 3 == 0]))
                rows["gen"].append(self.gen_inv(inv))
                j += 1
            out[parity] = rows
        return out

    def deficit_ratio(self):
        return self.cached("ratio", self._deficit_ratio)

    def _deficit_ratio(self):
        sm = self.lam_sym("M")
        fix = self.fix_sym()
        num = sm - fix
        den = sm
        g = math.gcd(math.gcd(num.c0, num.c1), math.gcd(den.c0, den.c1))
        if g == 0:
            raise Missing("stable Morse count is identically zero")
        n0, n1, d0, d1 = num.c0 // g, num.c1 // g, den.c0 // g, den.c1 // g
        if d1 < 0 or (d1 == 0 and d0 < 0):
            n0, n1, d0, d1 = -n0, -n1, -d0, -d1
        return {"raw": (num, den), "reduced": (n0, n1, d0, d1)}


# ----- exact affine maps of R^4 for S03 -------------------------------------

def identity_fr(n):
    return tuple(tuple(Fraction(1 if i == j else 0) for j in range(n)) for i in range(n))


def aff_identity(n):
    return (identity_fr(n), tuple(Fraction(0) for _ in range(n)))


def aff_make(A, b):
    return (tuple(tuple(Fraction(x) for x in row) for row in A),
            tuple(Fraction(x) for x in b))


def aff_compose(f, g):
    """(f o g)(x) = A_f (A_g x + b_g) + b_f."""
    Af, bf = f
    Ag, bg = g
    n = len(bf)
    A = tuple(tuple(sum(Af[i][k] * Ag[k][j] for k in range(n)) for j in range(n))
              for i in range(n))
    b = tuple(sum(Af[i][k] * bg[k] for k in range(n)) + bf[i] for i in range(n))
    return (A, b)


def aff_inverse(f):
    A, b = f
    n = len(b)
    M = [list(A[i]) + [Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = next((r for r in range(col, n) if M[r][col] != 0), None)
        if piv is None:
            raise Missing("singular linear part")
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [x / pv for x in M[col]]
        for r in range(n):
            if r != col and M[r][col] != 0:
                fac = M[r][col]
                M[r] = [x - fac * y for x, y in zip(M[r], M[col])]
    Ainv = tuple(tuple(M[i][n:]) for i in range(n))
    binv = tuple(-sum(Ainv[i][k] * b[k] for k in range(n)) for i in range(n))
    return (Ainv, binv)


def aff_power(f, k):
    out = aff_identity(len(f[1]))
    for _ in range(k):
        out = aff_compose(out, f)
    return out


def deck_a(p, Z):
    A = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, Z[0][0], Z[0][1]], [0, 0, Z[1][0], Z[1][1]]]
    return aff_make(A, (Fraction(1, p), 0, 0, 0))


def deck_d():
    return aff_make(identity(4), (0, 1, 0, 0))


def deck_t(l):
    return aff_make(identity(4), (0, 0, l[0], l[1]))


# ---------------------------------------------------------------------------
# Item bookkeeping.
# ---------------------------------------------------------------------------

class Checker:
    def __init__(self):
        self.failures = []
        self.count = 0

    def true(self, label, cond):
        self.count += 1
        if not cond:
            self.failures.append(label)

    def eq(self, label, got, want):
        self.count += 1
        if not (got == want):
            self.failures.append("%s: got %r, expected %r" % (label, got, want))

    def fail(self, label):
        self.count += 1
        self.failures.append(label)

    @property
    def ok(self):
        return not self.failures


def per_m(values):
    """Affine multiplicities that are multiples of m -> their coefficients."""
    out = []
    for v in values:
        v = Aff.lift(v)
        if v.c0 != 0:
            return None
        out.append(v.c1)
    return out


def ints(xs):
    return " ".join(str(x) for x in xs)


# ---------------------------------------------------------------------------
# Items.
# ---------------------------------------------------------------------------

def item_S01(ctx, ck):
    for p in (2, 3):
        Z = ctx.zeta_matrix(p)
        ck.true("p=%d: Z_p has integer entries" % p,
                all(type(x) is int for row in Z for x in row))
        ck.eq("p=%d: det Z_p" % p, det2(Z), 1)
        I = identity(2)
        powers = [I]
        for _ in range(12):
            powers.append(matmul(powers[-1], Z))
        ck.eq("p=%d: Z_p^p" % p, powers[p], I)
        for k in range(1, p):
            ck.true("p=%d: Z_p^%d != I" % (p, k), powers[k] != I)
            ck.true("p=%d: %d/%d is not an integer" % (p, k, p),
                    Fraction(k, p).denominator != 1)
        # order of sigma_p = least k with k/p integral and Z_p^k = I
        order = next((k for k in range(1, 13)
                      if Fraction(k, p).denominator == 1 and powers[k] == I), None)
        ck.eq("p=%d: order of sigma_p" % p, order, p)
    return {}


def item_S02(ctx, ck):
    vals = {}
    for p in (2, 3):
        M = matsub(ctx.zeta_matrix(p), identity(2))
        diag = snf_dense(M)
        entries_gcd = math.gcd(*[abs(x) for row in M for x in row])
        det = det2(M)
        # determinantal divisors of a 2x2 matrix: d1 = gcd of entries, d1 d2 = |det|
        if det != 0 and entries_gcd != 0:
            ck.eq("p=%d: SNF agrees with determinantal divisors" % p,
                  diag, [entries_gcd, abs(det) // entries_gcd])
        else:
            ck.fail("p=%d: Z_p - I is singular" % p)
        if p == 2:
            ck.eq("p=2: Z_2 - I", M, [[-2, 0], [0, -2]])
            ck.eq("p=2: SNF diagonal", diag, [2, 2])
        else:
            ck.eq("p=3: Z_3 - I equals the printed matrix", M, [[-1, -1], [1, -2]])
            ck.eq("p=3: determinant", det, 3)
            ck.eq("p=3: gcd of entries", entries_gcd, 1)
            ck.eq("p=3: SNF diagonal", diag, [1, 3])
        vals["zeta_minus_one_p%d" % p] = ints(x for row in M for x in row)
        vals["snf_p%d" % p] = ints(diag)
    return vals


def item_S03(ctx, ck):
    for p in (2, 3):
        Z = ctx.zeta_matrix(p)
        a = deck_a(p, Z)
        d = deck_d()
        ck.eq("p=%d: a^p is translation by (1,0) in z" % p,
              aff_power(a, p), aff_make(identity(4), (1, 0, 0, 0)))
        ck.eq("p=%d: a d = d a" % p, aff_compose(a, d), aff_compose(d, a))
        for l in ((1, 0), (0, 1), (2, -1)):
            Zl = matvec(Z, l)
            ck.eq("p=%d: a t_%r a^-1 = t_(Z l)" % (p, l),
                  aff_compose(aff_compose(a, deck_t(l)), aff_inverse(a)), deck_t(Zl))
            ck.eq("p=%d: d t_%r d^-1 = t_l" % (p, l),
                  aff_compose(aff_compose(d, deck_t(l)), aff_inverse(d)), deck_t(l))
        ck.eq("p=%d: t_1 t_2 = t_2 t_1" % p,
              aff_compose(deck_t((1, 0)), deck_t((0, 1))),
              aff_compose(deck_t((0, 1)), deck_t((1, 0))))
        try:
            ab = ctx.abelianization(p)
        except Missing as e:
            ck.fail("p=%d: abelianization not computable: %s" % (p, e))
            continue
        ck.eq("p=%d: free rank of the abelianization" % p, ab["free"], 2)
        ck.eq("p=%d: torsion of the abelianization" % p, ab["tors"], TEX_SURFACE_TORSION[p])
    return {}


def item_S04(ctx, ck):
    chi_t4 = sum((-1) ** k * math.comb(4, k) for k in range(5))
    ck.eq("chi(E x E_p)", chi_t4, 0)
    for p in (2, 3):
        chi_s = Fraction(chi_t4, p)          # p chi(S_p) = chi(E x E_p)
        ck.eq("p=%d: chi(S_p)" % p, chi_s, 0)
        r1 = ctx.abelianization(p)["free"]   # rank H_1 from the deck group
        r3 = r1                              # Poincare duality, geometry.tex:134-136
        r0 = r4 = 1
        r2 = chi_s - (r0 - r1 - r3 + r4)
        ck.eq("p=%d: ranks in degrees 0,1,3,4" % p, [r0, r1, r3, r4], [1, 2, 2, 1])
        ck.eq("p=%d: rank in degree 2" % p, r2, 2)
        ck.eq("p=%d: total Betti number" % p, r0 + r1 + r2 + r3 + r4, 8)
    return {}


def item_S05(ctx, ck):
    vals = {}
    for p in (2, 3):
        try:
            data = ctx.surface(p)
        except Missing as e:
            ck.fail("p=%d: chain complex not constructible: %s" % (p, e))
            continue
        for label, ok in data["checks"]:
            ck.true("p=%d: %s" % (p, label), ok)
        T = TEX_SURFACE_TORSION[p]
        expected = [(1, []), (2, T), (2, T), (2, []), (1, [])]
        got = [(data["hom"][k]["free"], data["hom"][k]["tors"]) for k in range(5)]
        ck.eq("p=%d: H_0..H_4 of S_p" % p, got, expected)
        vals["H_S%d" % p] = " ".join(data["tokens"])
    return vals


def item_S06(ctx, ck):
    z2 = ctx.center("Z2")
    z3 = ctx.center("Z3")
    ck.eq("dim_C Z_2", z2["dim"], 2)
    ck.eq("dim_C Z_3", z3["dim"], 4)
    for name, c in (("Z_2", z2), ("Z_3", z3)):
        top = max(c["H"])
        ck.eq("%s: top homology degree is 2 dim_C" % name, top, 2 * c["dim"])
    H3 = z3["H"]
    expect3 = {}
    for k, mult in enumerate((1, 2, 1)):
        expect3[1 + 2 * k] = mult
        expect3[2 + 2 * k] = mult
    for d in range(0, 2 * z3["dim"] + 1):
        mult3 = primary_counts(tors_at(H3, d)).get(3, 0)
        ck.eq("Z_3: number of Z/3 summands in degree %d" % d, mult3, expect3.get(d, 0))
        _, inv = diagonal_group(orders_list(H3.get(d, {})))
        ck.true("Z_3: torsion in degree %d is a sum of copies of Z/3" % d,
                all(f == 3 for f in inv))
    ck.eq("Z_3: Kunneth Tor terms", z3["tor"], {})
    b = {}
    for p in (2, 3):
        H = ctx.hom_S(p)
        b[p] = sum(rank_at(H, d) for d in H)
        ck.eq("b(S_%d)" % p, b[p], 8)
    bz2 = sum(rank_at(z2["H"], d) for d in z2["H"])
    bz3 = sum(rank_at(H3, d) for d in H3)
    ck.eq("b(Z_3)", bz3, 32)
    return {"b_centers": "%d %d" % (bz2, bz3)}


def item_S07(ctx, ck):
    g = 1

    def h0(deg):
        if deg > 2 * g - 2:
            return deg - g + 1
        return None

    ck.eq("h^0 of a degree-3 bundle", h0(3), 3)
    ck.eq("projective space of the linear system", h0(3) - 1, 2)
    ck.true("degrees 3, 2, 1 exceed 2g - 2 = 0", all(dg > 2 * g - 2 for dg in (3, 2, 1)))
    ck.eq("subtracting one point", h0(3) - h0(2), 1)
    ck.eq("subtracting two points", h0(3) - h0(1), 2)
    ck.eq("Segre product of CP^2 and CP^2", (2 + 1) * (2 + 1) - 1, 8)
    return {}


def item_P01(ctx, ck):
    count = 0
    ok = True
    for d in range(0, 13):
        for D in range(2 * d + 2, 2 * d + 41):
            for ea in range(0, d + 1):
                if not (2 * ea <= 2 * d < D):
                    ok = False
                for eb in range(0, d + 1):
                    count += 1
                    if not (ea + eb + 1 <= 2 * d + 1 < D):
                        ok = False
    ck.true("finite range d = 0..12, D = 2d+2..2d+40 (%d triples)" % count, ok)
    # linear argument in d: max(e_a + e_b + 1) = 2d + 1, max(2 e_a) = 2d, D >= 2d + 2
    secant = Aff(1, 2)
    tangent = Aff(0, 2)
    dmin = Aff(2, 2)
    ck.true("2d + 2 - (2d + 1) is a positive constant",
            (dmin - secant).c1 == 0 and (dmin - secant).c0 > 0)
    ck.true("2d + 2 - 2d is a positive constant",
            (dmin - tangent).c1 == 0 and (dmin - tangent).c0 > 0)
    # projection steps stop at 2d + 1
    D = 2 * PROJ_D + 12
    while D > 2 * PROJ_D + 1:
        D -= 1
    ck.eq("final ambient dimension for d = 4", D, 9)
    ck.eq("CP^(2d+1) is the ambient CP^9", AMBIENT_N, 9)
    for name in ("Z2", "Z3"):
        ck.true("dim %s <= 4" % name, ctx.center(name)["dim"] <= PROJ_D)
    return {}


def item_B01(ctx, ck):
    ok = True
    n_checks = 0
    for n in range(2, 13):
        for c in range(2, n + 1):
            js = list(range(1, c))
            if sorted(c - j for j in js) != js:
                ok = False
            for i in range(0, 2 * n + 1):
                k = 2 * n - i
                for j in js:
                    n_checks += 1
                    dual = 2 * (n - c) - (k - 2 * j)
                    if dual != i - 2 * c + 2 * j:
                        ok = False
                    if i - 2 * c + 2 * (c - j) != i - 2 * j:
                        ok = False
    ck.true("duality index and j -> c - j (%d cases)" % n_checks, ok)
    return {}


def item_B02(ctx, ck):
    n = AMBIENT_N
    ck.eq("ambient complex dimension", n, 2 * PROJ_D + 1)
    expected = {"Z2": (7, [1, 2, 3, 4, 5, 6]), "Z3": (5, [1, 2, 3, 4])}
    for name in ("Z2", "Z3"):
        c = ctx.center_codim(name)
        dim = ctx.center(name)["dim"]
        sh = ctx.shifts(c)
        ck.eq("%s codimension" % name, c, expected[name][0])
        ck.eq("%s shift range" % name, sh, expected[name][1])
        ck.eq("%s shift range is 1..c-1" % name, sh, list(range(1, c)))
        ck.true("%s real codimension 2c >= 4" % name, 2 * c >= 4)
        top = 2 * dim + 2 * max(sh)
        ck.eq("%s top shifted degree" % name, top, 2 * n - 2)
        ck.true("%s top shifted degree <= 2n" % name, top <= 2 * n)
    ck.eq("number of centers", Aff(0, 1) + Aff(0, 1), Aff(0, 2))
    return {}


def item_X01(ctx, ck):
    b = ctx.b_sym("X")
    ck.eq("b(X_m)", b, Aff(10, 176))
    ck.eq("6*8 + 4*32", 6 * 8 + 4 * 32, 176)
    for name, nsh, bz in (("Z2", 6, 8), ("Z3", 4, 32)):
        c = ctx.center_codim(name)
        H = ctx.center(name)["H"]
        ck.eq("%s number of blow-up shifts" % name, len(ctx.shifts(c)), nsh)
        ck.eq("%s total Betti number" % name, sum(rank_at(H, d) for d in H), bz)
    for m in CHECK_M:
        ck.eq("m=%d: b(X_m) from explicit SNF" % m, ctx.b_exp("X", m), b.at(m))
    return {"b_X": "%d %d" % (b.c0, b.c1)}


def item_X02(ctx, ck):
    z3 = ctx.center("Z3")
    c = ctx.center_codim("Z3")
    first = [0] * (max(ctx.shifts(c)) + 1)
    for r in ctx.shifts(c):
        first[r] += 1
    first = ptrim(first)
    H3 = z3["H"]
    odd = []
    even = []
    k = 0
    while 1 + 2 * k <= 2 * z3["dim"]:
        odd.append(primary_counts(tors_at(H3, 1 + 2 * k)).get(3, 0))
        even.append(primary_counts(tors_at(H3, 2 + 2 * k)).get(3, 0))
        k += 1
    ck.eq("3-torsion multiplicities agree in degrees 1+2k and 2+2k", odd, even)
    second = ptrim(odd)
    tex_first = [0, 1, 1, 1, 1]
    tex_second = [1, 2, 1]
    tex_prod = [0, 1, 3, 4, 4, 3, 1]
    ck.eq("printed identity", pmul(tex_first, tex_second), tex_prod)
    ck.eq("first factor from the codimension of Z_3", first, tex_first)
    ck.eq("second factor from the Kunneth torsion of Z_3", second, tex_second)
    ck.eq("product", pmul(first, second), tex_prod)
    return {}


def item_X03(ctx, ck):
    G = ctx.sym("X")["H"]
    D = ctx.real_dim("X")
    expected = {}
    for j in range(1, 7):
        for off in (1, 2):
            expected[off + 2 * j] = (Aff(0, TEX_A[j - 1]), Aff(0, TEX_Q[j - 1]))
    for d in range(0, D + 1):
        t = tors_at(G, d)
        pc = primary_counts(t)
        ck.true("degree %d: torsion orders are 2 or 3" % d, all(o in (2, 3) for o in t))
        want = expected.get(d, (Aff(0, 0), Aff(0, 0)))
        ck.eq("degree %d: (2-primary, 3-primary)" % d,
              (Aff.lift(pc.get(2, 0)), Aff.lift(pc.get(3, 0))), want)
    ck.eq("no homology above degree %d" % D, [d for d in G if d > D or d < 0], [])
    for m in CHECK_M:
        for d in range(0, D + 1):
            _, inv = ctx.exp_deg("X", m, d)
            want = expected.get(d, (Aff(0, 0), Aff(0, 0)))
            got = (len([f for f in inv if f % 2 == 0]), len([f for f in inv if f % 3 == 0]))
            ck.true("m=%d degree %d: invariant factors divide 6" % (m, d),
                    all(6 % f == 0 for f in inv))
            ck.eq("m=%d degree %d: primary counts" % (m, d), got,
                  (want[0].at(m), want[1].at(m)))
    rows = ctx.list_rows_sym("X")
    a = per_m(rows["odd"]["2"])
    q = per_m(rows["odd"]["3"])
    ck.true("profiles are multiples of m", a is not None and q is not None)
    a = trim_list(a or [])
    q = trim_list(q or [])
    ck.eq("profile a", a, TEX_A)
    ck.eq("profile q", q, TEX_Q)
    return {"tors_a": ints(a), "tors_q": ints(q)}


def item_X04(ctx, ck):
    chis = []
    for name, D in (("X", 18), ("C", 20), ("M", 22)):
        ck.eq("%s real dimension" % name, ctx.real_dim(name), D)
        G = ctx.sym(name)["H"]
        ck.eq("%s: H_0" % name, (Aff.lift(rank_at(G, 0)), tors_at(G, 0)), (Aff(1, 0), {}))
        ck.eq("%s: H_1" % name, G.get(1, {}), {})
        for i in range(0, D + 1):
            ck.eq("%s: rank H_%d = rank H_%d" % (name, i, D - i),
                  Aff.lift(rank_at(G, i)), Aff.lift(rank_at(G, D - i)))
        for i in range(0, D):
            ck.eq("%s: Tor H_%d = Tor H_%d" % (name, i, D - 1 - i),
                  tors_at(G, i), tors_at(G, D - 1 - i))
        chi = ctx.chi_sym(name)
        ck.eq("%s: chi has no m term" % name, chi.c1, 0)
        chis.append(chi.c0)
        for m in CHECK_M:
            grp = {i: ctx.exp_deg(name, m, i) for i in range(0, D + 1)}
            ck.eq("m=%d %s: H_0 = Z, H_1 = 0" % (m, name), (grp[0], grp[1]),
                  ((1, []), (0, [])))
            ck.true("m=%d %s: free ranks are symmetric" % (m, name),
                    all(grp[i][0] == grp[D - i][0] for i in range(D + 1)))
            ck.true("m=%d %s: invariant factors of Tor H_i and Tor H_(D-1-i) agree" % (m, name),
                    all(grp[i][1] == grp[D - 1 - i][1] for i in range(D)))
            ck.eq("m=%d %s: chi" % (m, name),
                  sum((-1) ** i * grp[i][0] for i in range(D + 1)), chi.at(m))
    ck.eq("chi of X, C, M", chis, [10, 20, 80])
    return {"chi": ints(chis)}


def item_Y01(ctx, ck):
    ht = ctx.half_turn()
    ck.eq("fixed points of the half-turn of CP^1", ht["fixed"], ["0", "inf"])
    ck.true("in each chart only the origin is fixed", all(ht["chart_only_origin"].values()))
    ck.eq("fixed centers", ht["centers"],
          [("0", "0"), ("0", "inf"), ("inf", "0"), ("inf", "inf")])
    ck.eq("circle weights", ht["weights"], [(1, 1), (1, -1), (-1, 1), (-1, -1)])
    rel = [b - a for a, b in ht["weights"]]
    ck.eq("relative weights", rel, [0, -2, 2, 0])
    for (a, b), r in zip(ht["weights"], rel):
        ck.true("relative weight +-2 exactly when the signs differ",
                (abs(r) == 2) == ((a > 0) != (b > 0)))
        half = Fraction(1, 2)
        la = (a * half) % 1
        lb = (b * half) % 1
        ck.true("t = 1/2 acts as the identity on the exceptional line", la == lb)
        ck.eq("t = 1/2 acts by -1 on the normal line", la, Fraction(1, 2))
        ck.eq("time-one map of k/2 equals time 1/2 of the generator",
              (a * (half * 1)) % 1, (a * half) % 1)
    return {"rel_weights": ints(rel)}


def item_Y02(ctx, ck):
    y = ctx.Y()
    H = y["H"]
    ck.eq("blow-up centers of Y", y["count"], 4)
    ck.eq("codimension of a point", y["codim"], 2)
    ck.eq("shift range", ctx.shifts(y["codim"]), [1])
    ranks = [rank_at(H, d) for d in range(5)]
    ck.eq("ranks H_0..H_4 of Y", ranks, [1, 0, 6, 0, 1])
    ck.eq("Y has no torsion", [d for d in H if tors_at(H, d)], [])
    ck.eq("Y has no homology outside degrees 0..4", [d for d in H if d < 0 or d > 4], [])
    e = [rank_at(H, 2 * k) for k in range(3)]
    ck.eq("e for Y", e, [1, 6, 1])
    return {"H_Y": ints(ranks)}


def item_Y03(ctx, ck):
    H = ctx.Y()["H"]
    chi_y = sum((-1) ** d * rank_at(H, d) for d in H)
    cp1 = cp_homology(1)
    chi_p1 = sum((-1) ** d * rank_at(cp1, d) for d in cp1)
    ncurves = len(ctx.half_turn()["centers"])
    ck.eq("chi(Y)", chi_y, 8)
    ck.eq("chi of the fixed locus", ncurves * chi_p1, 8)
    ck.eq("chi(Y) = chi(Fix)", chi_y, ncurves * chi_p1)
    return {}


def item_K01(ctx, ck):
    n = 0
    for p, q in ((2, 3), (2, 5), (3, 5)):
        for a in range(9):
            for b in range(9):
                _, inv = diagonal_group([p] * a + [q] * b)
                n += 1
                ck.eq("d((Z/%d)^%d + (Z/%d)^%d)" % (p, a, q, b), ctx.gen_inv(inv), max(a, b))
    return {}


def item_K02(ctx, ck):
    for name, B in (("C", "CP1"), ("M", "Y")):
        HB = ctx.factor(B)[1]
        ck.eq("%s: factor %s is torsion-free" % (name, B), [d for d in HB if tors_at(HB, d)], [])
        ck.eq("%s: factor %s has no odd homology" % (name, B), [d for d in HB if d % 2], [])
        e = [rank_at(HB, 2 * k) for k in range(max(HB) // 2 + 1)]
        ck.eq("%s: e" % name, e, TEX_E[name])
        ck.eq("%s: symbolic Kunneth Tor terms" % name, ctx.sym(name)["tor"], {})
        for m in CHECK_M:
            ck.eq("m=%d %s: explicit Kunneth Tor terms" % (m, name), ctx.exp(name, m)["tor"], {})
        conv2 = pmul(TEX_E[name], [0] + TEX_A)[1:]
        conv3 = pmul(TEX_E[name], [0] + TEX_Q)[1:]
        rows = ctx.list_rows_sym(name)
        for parity in ("odd", "even"):
            p2 = per_m(rows[parity]["2"])
            p3 = per_m(rows[parity]["3"])
            ck.eq("%s %s: 2-primary = e*a" % (name, parity), trim_list(p2 or [None]), conv2)
            ck.eq("%s %s: 3-primary = e*q" % (name, parity), trim_list(p3 or [None]), conv3)
        for m in CHECK_M:
            ex = ctx.list_rows_exp(name, m)
            for parity in ("odd", "even"):
                ck.eq("m=%d %s %s: 2-primary" % (m, name, parity),
                      trim_list(ex[parity]["2"]), [m * x for x in conv2])
                ck.eq("m=%d %s %s: 3-primary" % (m, name, parity),
                      trim_list(ex[parity]["3"]), [m * x for x in conv3])
    return {}


def _table_item(ctx, ck, name):
    t2, t3, tg, sums = TEX_TABLE[name]
    rows = ctx.list_rows_sym(name)
    G = ctx.sym(name)["H"]
    D = ctx.real_dim(name)
    ck.eq("%s: no torsion in degrees 0, 1, 2" % name,
          [d for d in (0, 1, 2) if tors_at(G, d)], [])
    ck.eq("%s: no homology outside degrees 0..%d" % (name, D), [d for d in G if d < 0 or d > D], [])
    ck.true("%s: only primes 2 and 3 occur" % name,
            all(set(prime_factors(o)) <= {2, 3} for d in G for o in tors_at(G, d)))
    got = {}
    for parity in ("odd", "even"):
        prof = {}
        for key in ("2", "3", "gen"):
            pm = per_m(rows[parity][key])
            ck.true("%s %s %s: multiples of m" % (name, parity, key), pm is not None)
            prof[key] = trim_list(pm or [])
        ck.eq("%s %s: 2-primary" % (name, parity), prof["2"], t2)
        ck.eq("%s %s: 3-primary" % (name, parity), prof["3"], t3)
        ck.eq("%s %s: generators" % (name, parity), prof["gen"], tg)
        ck.eq("%s %s: sums" % (name, parity),
              (sum(prof["2"]), sum(prof["3"]), sum(prof["gen"])), sums)
        got[parity] = prof
    for m in CHECK_M:
        ex = ctx.list_rows_exp(name, m)
        for parity in ("odd", "even"):
            for key, want in (("2", t2), ("3", t3), ("gen", tg)):
                ck.eq("m=%d %s %s %s (SNF per degree)" % (m, name, parity, key),
                      trim_list(ex[parity][key]), [m * x for x in want])
    prof = got["odd"]
    return {
        "%s_2primary" % name: ints(prof["2"]),
        "%s_3primary" % name: ints(prof["3"]),
        "%s_generators" % name: ints(prof["gen"]),
        "%s_sums" % name: ints((sum(prof["2"]), sum(prof["3"]), sum(prof["gen"]))),
    }


def item_K03(ctx, ck):
    return _table_item(ctx, ck, "C")


def item_K04(ctx, ck):
    return _table_item(ctx, ck, "M")


def item_K05(ctx, ck):
    out = []
    for name, total in (("C", 34), ("M", 140)):
        ts = ctx.tsum_sym(name)
        ck.eq("sum_i t_i(%s_m)" % name, ts, Aff(0, 2 * total))
        for m in CHECK_M:
            ck.eq("m=%d: sum_i t_i(%s_m) from explicit SNF" % (m, name),
                  ctx.tsum_exp(name, m), ts.at(m))
        out.append(ts.c1 if ts.c0 == 0 else None)
    ck.eq("2*34 and 2*140", (2 * 34, 2 * 140), (68, 280))
    return {"t_sums": "%s %s" % tuple(out)}


def item_K06(ctx, ck):
    bx = ctx.b_sym("X")
    bc = ctx.b_sym("C")
    bm = ctx.b_sym("M")
    ck.eq("b(C_m) = 2 b(X_m)", bc, bx * 2)
    ck.eq("b(M_m) = 8 b(X_m)", bm, bx * 8)
    lc = ctx.lam_sym("C")
    lm = ctx.lam_sym("M")
    ck.eq("lambda(C_m)", lc, Aff(20, 488))
    ck.eq("lambda(M_m)", lm, Aff(80, 1968))
    for m in CHECK_M:
        ck.eq("m=%d: lambda(C_m) explicit" % m, ctx.lam_exp("C", m), lc.at(m))
        ck.eq("m=%d: lambda(M_m) explicit" % m, ctx.lam_exp("M", m), lm.at(m))
    return {"lambda_C": "%d %d" % (lc.c0, lc.c1), "lambda_M": "%d %d" % (lm.c0, lm.c1)}


def item_K07(ctx, ck):
    sums = {}
    for name in ("C", "M"):
        rows = ctx.list_rows_sym(name)
        for parity in ("odd", "even"):
            s = tuple(aff_sum(rows[parity][k]) for k in ("2", "3", "gen"))
            sums[(name, parity)] = s
    for parity in ("odd", "even"):
        c2, c3, cg = sums[("C", parity)]
        m2, m3, mg = sums[("M", parity)]
        ck.eq("%s: 2-primary total of M is 4 times that of C" % parity, m2, c2 * 4)
        ck.eq("%s: 3-primary total of M is 4 times that of C" % parity, m3, c3 * 4)
        ck.eq("%s: maximum adds 2m for C" % parity, cg - c3, Aff(0, 2))
        ck.eq("%s: maximum adds 12m for M" % parity, mg - m3, Aff(0, 12))
        ck.eq("%s: (12 - 4*2) m = generators(M) - 4 generators(C)" % parity,
              Aff(0, 12 - 4 * 2), mg - cg * 4)
    ck.eq("96 = 4*24 and 128 = 4*32", (4 * 24, 4 * 32), (96, 128))
    ck.eq("140 - 4*34", 140 - 4 * 34, 4)
    return {}


def item_K08(ctx, ck):
    gap = ctx.lam_sym("M") - ctx.lam_sym("C") * 4
    ck.eq("lambda(M_m) - 4 lambda(C_m)", gap, Aff(0, 16))
    ck.eq("free ranks cancel", ctx.b_sym("M") - ctx.b_sym("C") * 4, Aff(0, 0))
    ck.eq("gap = 2 (sum t(M) - 4 sum t(C))", gap,
          (ctx.tsum_sym("M") - ctx.tsum_sym("C") * 4) * 2)
    ck.eq("2(280 - 4*68)", 2 * (280 - 4 * 68), 16)
    for m in CHECK_M:
        ck.eq("m=%d: explicit gap" % m,
              ctx.lam_exp("M", m) - 4 * ctx.lam_exp("C", m), gap.at(m))
    return {"gap": "%d %d" % (gap.c0, gap.c1)}


def item_T01(ctx, ck):
    for name, D in (("X", 18), ("C", 20), ("M", 22)):
        G = ctx.sym(name)["H"]
        top = max(d for d in G if G[d])
        ck.eq("%s: top nonzero degree" % name, top, D)
        ck.eq("%s: H_D" % name, (Aff.lift(rank_at(G, D)), tors_at(G, D)), (Aff(1, 0), {}))
        for m in CHECK_M:
            Ge = ctx.exp(name, m)["H"]
            ck.eq("m=%d %s: top degree and H_D" % (m, name),
                  (max(Ge), ctx.exp_deg(name, m, D)), (D, (1, [])))
    ck.true("20 >= 9 and 22 >= 9", ctx.real_dim("C") >= 9 and ctx.real_dim("M") >= 9)
    return {}


def item_T02(ctx, ck):
    G = ctx.sym("C")["H"]
    D = ctx.real_dim("C")
    t = {d: ctx.t_sym("C", d) for d in range(-1, D + 2)}
    c = [Aff.lift(rank_at(G, i)) + t[i] + t[i - 1] for i in range(0, D + 1)]
    ck.eq("t_D(C_m) = 0", t[D], Aff(0, 0))
    total = aff_sum(c)
    ck.eq("sum of index counts = lambda(C_m)", total, ctx.lam_sym("C"))
    ck.eq("sum of index counts = 20 + 488m", total, Aff(20, 488))
    ck.eq("c_0 and c_20", (c[0], c[D]), (Aff(1, 0), Aff(1, 0)))
    ck.eq("c_1 and c_19", (c[1], c[D - 1]), (Aff(0, 0), Aff(0, 0)))
    alt = aff_sum(c[i] * ((-1) ** i) for i in range(len(c)))
    ck.eq("alternating sum = chi(C_m)", alt, ctx.chi_sym("C"))
    ck.eq("alternating sum = 20", alt, Aff(20, 0))
    for m in CHECK_M:
        te = {i: ctx.gen_inv(ctx.exp_deg("C", m, i)[1]) if 0 <= i <= D else 0
              for i in range(-1, D + 1)}
        ce = [ctx.exp_deg("C", m, i)[0] + te[i] + te[i - 1] for i in range(0, D + 1)]
        ck.eq("m=%d: explicit index counts" % m, ce, [x.at(m) for x in c])
    return {"index_counts_C": " ".join(x.token() for x in c)}


def item_T03(ctx, ck):
    ncomp = len(ctx.half_turn()["centers"])
    ck.eq("fixed components", ncomp, 4)
    fix = ctx.fix_sym()
    ck.eq("4 lambda(C_m)", fix, Aff(80, 1952))
    ck.eq("4 (20 + 488m)", Aff(20, 488) * 4, Aff(80, 1952))
    return {"fix": "%d %d" % (fix.c0, fix.c1)}


def item_T04(ctx, ck):
    r = ctx.deficit_ratio()
    num, den = r["raw"]
    n0, n1, d0, d1 = r["reduced"]
    ck.eq("SM - Fix", num, Aff(0, 16))
    ck.eq("SM", den, Aff(80, 1968))
    ck.eq("lowest terms", (n0, n1, d0, d1), (0, 1, 5, 123))
    ck.eq("content of the reduced pair", math.gcd(math.gcd(n0, n1), math.gcd(d0, d1)), 1)
    ck.true("numerator and denominator have no common root", n0 * d1 - n1 * d0 != 0)
    ck.true("denominator positive for m >= 0", d0 > 0 and d1 >= 0)
    delta = ctx.t04_delta()
    p, q = delta.numerator, delta.denominator
    alpha = q * n1 - p * d1
    beta = q * n0 - p * d0
    # for m >= 0: ratio >= delta  <=>  alpha m + beta >= 0
    ck.true("ratio >= delta exactly when m >= 1 (symbolic)",
            beta < 0 and alpha + beta >= 0 and alpha >= 0)
    for m in range(0, 6):
        sm = den.at(m)
        ratio = Fraction(num.at(m), sm) if sm else None
        ck.eq("m=%d: ratio" % m, ratio, Fraction(n0 + n1 * m, d0 + d1 * m))
        ck.eq("m=%d: ratio >= delta iff m >= 1" % m,
              ratio is not None and ratio >= delta, m >= 1)
    return {"deficit_ratio": ints((n0, n1, d0, d1))}


def item_T05(ctx, ck):
    ok1 = True
    for k in range(1, 80001):
        # R = k/8; (R - 80)/1968 = (k - 640)/15744
        m = max(1, ceil_div(k - 640, 8 * 1968))
        if not (8 * (80 + 1968 * m) >= k):
            ok1 = False
    ck.true("R = k/8, 1 <= k <= 80000", ok1)
    ok2 = True
    for k in range(1, 201):
        for e in (Fraction(-1), Fraction(-1, 1000), Fraction(0), Fraction(1, 1000)):
            R = 80 + 1968 * k + e
            m = max(1, ceil_frac((R - 80) / 1968))
            if not (80 + 1968 * m >= R):
                ok2 = False
    ck.true("R = 80 + 1968k + e", ok2)
    return {}


def item_T06(ctx, ck):
    delta = Fraction(1, 128)
    ck.eq("1 - delta", 1 - delta, Fraction(127, 128))
    sm = ctx.lam_sym("M")
    fix = ctx.fix_sym()
    diff = sm * 127 - fix * 128
    ck.eq("127 SM - 128 Fix", diff, Aff(-80, 80))
    ck.true("80(m-1) >= 0 for m >= 1 with equality at m = 1",
            diff.c1 > 0 and diff.at(1) == 0)
    for m in range(1, 6):
        lhs = Fraction(fix.at(m))
        rhs = (1 - delta) * sm.at(m)
        ck.true("m=%d: Fix <= (1-delta) SM" % m, lhs <= rhs)
        ck.eq("m=%d: equality exactly at m = 1" % m, lhs == rhs, m == 1)
    return {}


def item_T07(ctx, ck):
    n0, n1, d0, d1 = ctx.deficit_ratio()["reduced"]
    num = up_trim([n0, n1])
    den = up_trim([d0, d1])
    ck.eq("r(m) = m/(5 + 123m)", (num, den), (up_trim([0, 1]), up_trim([5, 123])))
    # r(m+1) - r(m) = [num(m+1) den(m) - num(m) den(m+1)] / [den(m) den(m+1)]
    dnum = up_add(up_mul(up_shift1(num), den), up_neg(up_mul(num, up_shift1(den))))
    dden = up_mul(den, up_shift1(den))
    ck.eq("numerator of r(m+1) - r(m)", dnum, up_trim([5]))
    ck.eq("denominator of r(m+1) - r(m)", dden, up_mul(up_trim([5, 123]), up_trim([128, 123])))
    ck.true("denominator coefficients positive", all(x > 0 for x in dden))
    r1 = up_eval(num, 1) / up_eval(den, 1)
    ck.eq("r(1)", r1, Fraction(1, 128))
    limit = Fraction(num[-1], den[-1]) if len(num) == len(den) else None
    ck.eq("limit", limit, Fraction(1, 123))
    # 1/123 - r(m) = (den(m) - 123 num(m)) / (123 den(m)); the numerator is 5
    gapn = up_add(den, up_neg(up_mul([Fraction(123)], num)))
    ck.eq("1/123 - r(m) has numerator 5", gapn, up_trim([5]))
    prev = None
    for m in range(0, 6):
        rm = up_eval(num, m) / up_eval(den, m)
        ck.true("m=%d: r(m) < 1/123" % m, rm < Fraction(1, 123))
        if prev is not None:
            ck.eq("m=%d: r(m) - r(m-1)" % m, rm - prev,
                  Fraction(5, (5 + 123 * (m - 1)) * (128 + 123 * (m - 1))))
        prev = rm
    return {"delta": "%s %s" % (fmt_q(r1), fmt_q(limit) if limit is not None else "none")}


def item_T08(ctx, ck):
    cc = ctx.chi_sym("C")
    cm = ctx.chi_sym("M")
    ck.eq("4 chi(C_m)", cc * 4, Aff(80, 0))
    ck.eq("chi(M_m)", cm, Aff(80, 0))
    return {"lefschetz": "%d %d" % ((cc * 4).c0, cm.c0)}


def item_R01(ctx, ck):
    G = ctx.sym("M")["H"]
    D = ctx.real_dim("M")
    out = []
    want = {2: Aff(80, 1792), 3: Aff(80, 1920), 5: Aff(80, 1408)}
    fix = ctx.fix_sym()
    for p in (2, 3, 5):
        tp = {d: Aff.lift(primary_counts(tors_at(G, d)).get(p, 0)) for d in range(-1, D + 2)}
        total = aff_sum(Aff.lift(rank_at(G, i)) + tp[i] + tp[i - 1] for i in range(0, D + 2))
        ck.eq("total Betti number over F_%d" % p, total, want[p])
        for m in CHECK_M:
            te = {}
            for i in range(-1, D + 2):
                te[i] = (len([f for f in ctx.exp_deg("M", m, i)[1] if f % p == 0])
                         if i >= 0 else 0)
            tot = sum(ctx.exp_deg("M", m, i)[0] + te[i] + te[i - 1] for i in range(0, D + 2))
            ck.eq("m=%d: Betti number over F_%d (SNF)" % (m, p), tot, total.at(m))
        out.extend([total.c0, total.c1])
        if p in (2, 3):
            gap = fix - total
            ck.true("F_%d count below 80 + 1952m for m >= 1" % p,
                    gap.c1 >= 0 and gap.at(1) > 0)
    ck.eq("characteristic 0 equals b(M_m)", ctx.b_sym("M"), want[5])
    return {"field_betti": ints(out)}


def item_R02(ctx, ck):
    deg_tangent = sum((-1) ** d * rank_at(cp_homology(1), d) for d in range(3))
    deg_normal = -1          # normal bundle O(-1) of an exceptional line, geometry.tex:252
    deg_x = 0                # T X restricted to a point is trivial
    c1 = deg_x + deg_tangent + deg_normal
    ck.eq("c_1 on {x} x E", c1, 1)
    N = abs(c1)              # c_1(pi_2) contains 1, so its positive generator is 1
    ck.eq("grading modulus 2N", 2 * N, 2)
    gens = {}
    for parity, label in ((1, "odd"), (0, "even")):
        agg = ctx.sym_agg("M", parity)
        pc = primary_counts(agg)
        ck.eq("%s: 2-primary" % label, Aff.lift(pc.get(2, 0)), Aff(0, 96))
        ck.eq("%s: 3-primary" % label, Aff.lift(pc.get(3, 0)), Aff(0, 128))
        g = ctx.gen_sym(agg)
        ck.eq("%s: generators" % label, g, Aff(0, 128))
        gens[parity] = g
        for m in CHECK_M:
            inv = ctx.exp_agg("M", m, parity)
            ck.eq("m=%d %s: generators of the aggregated group (SNF)" % (m, label),
                  ctx.gen_inv(inv), g.at(m))
            ck.eq("m=%d %s: primary counts (SNF)" % (m, label),
                  (len([f for f in inv if f % 2 == 0]), len([f for f in inv if f % 3 == 0])),
                  (96 * m, 128 * m))
    bound = ctx.b_sym("M") + (gens[1] + gens[0]) * 2
    ck.eq("cyclically graded bound", bound, Aff(80, 1920))
    gap = ctx.fix_sym() - bound
    ck.eq("gap below 80 + 1952m", gap, Aff(0, 32))
    return {"floer": "%d %d %d" % (bound.c0, bound.c1, gap.c1)}


def _lin_add(acc, key, c):
    if c:
        acc[key] = acc.get(key, 0) + c
        if acc[key] == 0:
            del acc[key]


def _rank_sum_forms(N):
    """Linear forms in the symbols rho_i, B_i, t_i for a length-N complex."""
    def B(i):
        return ("B", i) if 0 <= i <= N - 2 else None
    total = {}
    for i in range(N):
        _lin_add(total, ("r", i), 1)
        for b in (B(i), B(i - 1)):
            if b is not None:
                _lin_add(total, b, 1)
    return total, B


def item_M01(ctx, ck):
    for N in range(1, 9):
        total, B = _rank_sum_forms(N)
        rhs = {}
        for i in range(N):
            _lin_add(rhs, ("r", i), 1)
            if B(i) is not None:
                _lin_add(rhs, B(i), 2)
        ck.eq("N=%d: sum rank C_i = sum rho_i + 2 sum rank B_i" % N, total, rhs)
    for p in (2, 3):
        for sp, hom in ctx.surface(p)["complexes"]:
            for k in sorted(hom):
                rb_prev = hom[k - 1]["rankB"] if k - 1 in hom else 0
                ck.eq("p=%d degree %d: rank C = rho + rank B_i + rank B_(i-1)" % (p, k),
                      hom[k]["dimC"], hom[k]["free"] + hom[k]["rankB"] + rb_prev)
                ck.true("p=%d degree %d: rank B_i >= tau_i" % (p, k),
                        hom[k]["rankB"] >= ctx.gen_inv(hom[k]["tors"]))
    return {}


def item_M02(ctx, ck):
    T = LP.var("T")
    mu = LP.var("mu")
    for du, dv in ((1, 1), (1, 2), (2, 1), (2, 2)):
        us = [LP.var("u%d" % k) for k in range(du)]
        vs = [LP.var("v%d" % k) for k in range(dv)]
        U = sum((u * u for u in us), LP())
        V = sum((v * v for v in vs), LP())
        Q = V - U
        g = U + V - T * T
        tag = "(%d,%d)" % (du, dv)
        ck.true("%s: Q - (T^2 - 2|u|^2) is the constraint" % tag,
                lp_equal(Q - (T * T - 2 * U), g))
        eu = [Q.diff("u%d" % k) - mu * g.diff("u%d" % k) for k in range(du)]
        ev = [Q.diff("v%d" % k) - mu * g.diff("v%d" % k) for k in range(dv)]
        # certificates: u_k v_l and T^2 (1 - mu^2) lie in the Lagrange ideal
        for k in range(du):
            for l in range(dv):
                ck.true("%s: u%d v%d = (u ev - v eu)/4" % (tag, k, l),
                        lp_equal(us[k] * vs[l], (us[k] * ev[l] - vs[l] * eu[k]) * Fraction(1, 4)))
        su = sum((us[k] * eu[k] for k in range(du)), LP())
        sv = sum((vs[l] * ev[l] for l in range(dv)), LP())
        cert = ((1 - mu) * su * Fraction(-1, 2) + (1 + mu) * sv * Fraction(1, 2)
                - (1 - mu * mu) * g)
        ck.true("%s: T^2 (1 - mu^2) lies in the ideal" % tag,
                lp_equal(T * T * (1 - mu * mu), cert))
        # mu = 1: equations force 2u = 0, so u = 0 and Q = |v|^2 = T^2;
        # mu = -1: v = 0 and Q = -|u|^2 = -T^2.
        for sgn in (1, -1):
            sub = {"mu": sgn}
            forced = eu if sgn == 1 else ev
            ck.true("%s: mu = %d forces the %s block to vanish" % (tag, sgn, "u" if sgn == 1 else "v"),
                    all(lp_equal(e.subs(sub), (us[k] if sgn == 1 else vs[k]) * (-4 if sgn == 1 else 4))
                        for k, e in enumerate(forced)))
            others = ev if sgn == 1 else eu
            ck.true("%s: mu = %d leaves the other block free" % (tag, sgn),
                    all(e.subs(sub).is_zero() for e in others))
        # explicit critical points with T = 7/3 and the two critical values
        Tv = Fraction(7, 3)
        for sgn, val in ((1, Tv * Tv), (-1, -Tv * Tv)):
            pt = {"T": Tv, "mu": sgn}
            for k in range(du):
                pt["u%d" % k] = Tv if (sgn == -1 and k == 0) else 0
            for l in range(dv):
                pt["v%d" % l] = Tv if (sgn == 1 and l == 0) else 0
            ck.true("%s: mu = %d point solves the system" % (tag, sgn),
                    all(e.subs(pt).is_zero() for e in eu + ev + [g]))
            ck.eq("%s: critical value" % tag, Q.subs(pt).value(), val)
        # independent cross-check: ideal membership by a sympy Groebner basis
        try:
            ck.true("%s: sympy Groebner basis contains T^2(mu^2-1), u_k v_l, "
                    "T^2(mu-1)+2|u|^2 and -T^2(mu+1)+2|v|^2" % tag, _sympy_lagrange(du, dv))
        except ImportError:
            ck.fail("%s: sympy unavailable (skipped cross-check)" % tag)
    # T^2 > A >= 0: T^2 = A + s, s > 0
    A = LP.var("A")
    s = LP.var("s")
    T2 = A + s
    ck.true("T^2 - A = s > 0 and (-A) - (-T^2) = s > 0",
            lp_equal(T2 - A, s) and lp_equal((-A) - (-T2), s))
    for a_val in (Fraction(0), Fraction(1, 2), Fraction(5)):
        for t2 in (a_val + Fraction(1, 1000), a_val + 3):
            ck.true("T^2=%s, A=%s: both values outside [-A, A]" % (t2, a_val),
                    not (-a_val <= t2 <= a_val) and not (-a_val <= -t2 <= a_val))
    # the deformation (u, (1-s) v)
    sv = LP.var("s")
    v2 = LP.var("V2")      # |v|^2
    u2 = LP.var("U2")      # |u|^2
    q0 = v2 - u2
    q1 = (1 - sv) * (1 - sv) * v2 - u2
    ck.true("Q(u,v) - Q(u,(1-s)v) = s(2-s)|v|^2", lp_equal(q0 - q1, sv * (2 - sv) * v2))
    ck.true("norm decreases by the same amount",
            lp_equal((u2 + v2) - (u2 + (1 - sv) * (1 - sv) * v2), sv * (2 - sv) * v2))
    for sval in (Fraction(0), Fraction(1, 4), Fraction(1, 2), Fraction(1)):
        ck.true("s=%s: s(2-s) >= 0" % sval, sval * (2 - sval) >= 0)
    return {}


def _sympy_lagrange(du, dv):
    """Groebner basis of the Lagrange ideal in Q[u, v, mu, T].  Membership of
    T^2(mu^2-1), u_k v_l, T^2(mu-1)+2|u|^2 and -T^2(mu+1)+2|v|^2 means that for
    real points with T > 0: mu = +-1; mu = 1 gives u = 0 and Q = |v|^2 = T^2;
    mu = -1 gives v = 0 and Q = -|u|^2 = -T^2."""
    import sympy
    T = sympy.Symbol("T")
    us = sympy.symbols("u1:%d" % (du + 1))
    vs = sympy.symbols("v1:%d" % (dv + 1))
    mu = sympy.Symbol("mu")
    U = sum(u ** 2 for u in us)
    V = sum(v ** 2 for v in vs)
    Q = V - U
    g = U + V - T ** 2
    eqs = [sympy.diff(Q, x) - mu * sympy.diff(g, x) for x in list(us) + list(vs)] + [g]
    G = sympy.groebner(eqs, *(list(us) + list(vs) + [mu, T]), order="lex")
    members = ([T ** 2 * (mu ** 2 - 1)] + [u * v for u in us for v in vs]
               + [T ** 2 * (mu - 1) + 2 * U, -T ** 2 * (mu + 1) + 2 * V])
    return all(G.contains(p) for p in members)


def item_M03(ctx, ck):
    L = LP.var("L")
    C = LP.var("C")
    K0 = LP.var("K0")
    R = LP.var("R")
    Rinv = LP.var("R", -1)
    c = LP.var("c")
    lhs = L + (K0 + 2 * L * R) * (C * Rinv)
    rhs = L + C * (K0 * Rinv + 2 * L)
    ck.true("L + (K0 + 2LR)(C/R) = L + C(K0/R + 2L)", lp_equal(lhs, rhs))
    # c R - (L + C(K0/R + 2L)) = [c R - (L + C K0 + 2 C L)] + C K0 (1 - 1/R)
    ck.true("certificate for the annulus inequality",
            lp_equal(c * R - rhs, (c * R - (L + C * K0 + 2 * C * L)) + C * K0 * (1 - Rinv)))
    # exact samples: critical radius and the inequality just above the threshold
    ok = True
    ok_thr = True
    vals = (Fraction(0), Fraction(1, 2), Fraction(1), Fraction(3))
    for Lv in vals:
        for Cv in vals:
            for Kv in vals:
                for cv in (Fraction(1, 3), Fraction(1), Fraction(2)):
                    thr = (Lv + Cv * Kv + 2 * Cv * Lv) / cv
                    if thr < Lv / cv:
                        ok_thr = False
                    for eps in (Fraction(1, 1000), Fraction(1), Fraction(7)):
                        Rv = max(Fraction(1), thr) + eps
                        bound = Lv + Cv * (Kv / Rv + 2 * Lv)
                        if not bound < cv * Rv:
                            ok = False
                        for z in (Rv, Rv * Fraction(3, 2), 2 * Rv):
                            # |h| <= K0 + L|z| <= K0 + 2LR on the annulus
                            if Kv + Lv * z > Kv + 2 * Lv * Rv:
                                ok = False
    ck.true("threshold is at least the critical radius L/c", ok_thr)
    ck.true("L + C(K0/R + 2L) < cR for R >= 1 above the threshold (samples)", ok)
    # critical points of Q + h: 0 = |dF| >= c|z| - L gives c|z| <= L
    for Lv in vals:
        for cv in (Fraction(1, 3), Fraction(1), Fraction(2)):
            for z in (Fraction(0), Lv / cv, Lv / cv + 1):
                lower = cv * z - Lv
                ck.true("c|z| - L <= 0 exactly when |z| <= L/c (L=%s, c=%s, z=%s)" % (Lv, cv, z),
                        (lower <= 0) == (z <= Lv / cv))
    return {}


def item_H01(ctx, ck):
    for N in range(1, 9):
        total, B = _rank_sum_forms(N)
        lam = {}
        for i in range(N):
            _lin_add(lam, ("r", i), 1)
            _lin_add(lam, ("t", i), 2)
        lhs = dict(total)
        for k, v in lam.items():
            _lin_add(lhs, k, -v)
        rhs = {}
        for i in range(N):
            if B(i) is not None:
                _lin_add(rhs, B(i), 2)
            _lin_add(rhs, ("t", i), -2)
        ck.eq("N=%d: sum rank C_i - lambda = 2 sum (rank B_i - t_i)" % N, lhs, rhs)
    return {}


def item_H02(ctx, ck):
    ok = True
    n_checks = 0
    for D in range(9, 65):
        def rev(i):
            return D - i          # index of handle i in the reversed decomposition
        inserted = sorted(rev(x) for x in (2, 3))   # original indices of a reversed 2/3 pair
        conds = [
            3 - (D - 1) < 0,
            (rev(0), rev(1)) == (D, D - 1),
            inserted == [D - 3, D - 2],
            all(x >= 2 for x in inserted),
            2 + 2 + 1 - (D - 1) < 0,
            D - 1 >= 8,
        ]
        for i in range(2, D - 2):
            n_checks += 1
            cases = [i >= 3 and D - 1 - i >= 3, i == 2, i == D - 3]
            conds.append(D - i >= 3)
            conds.append(sum(1 for x in cases if x) == 1)
            if i == D - 3:
                conds.append(D - (i + 1) == 2)
        if not all(conds):
            ok = False
    ck.true("handle index arithmetic for D = 9..64 (%d values of i)" % n_checks, ok)
    return {}


def item_D01(ctx, ck):
    L = LP.var("L")
    T = LP.var("T")
    Tinv = LP.var("T", -1)
    m = LP.var("m")
    ck.true("(L/T) T (T m) = L T m", lp_equal((L * Tinv) * T * (T * m), L * T * m))
    ck.true("m - L T m = (1 - L T) m", lp_equal(m - L * T * m, (1 - L * T) * m))
    ok = True
    for Lv in (Fraction(1, 2), Fraction(1), Fraction(3), Fraction(17, 5)):
        for frac in (Fraction(1, 1000), Fraction(1, 2), Fraction(999, 1000)):
            Tv = frac / Lv            # 0 < T < 1/L
            if not (0 < Tv < 1 / Lv and 1 - Lv * Tv > 0):
                ok = False
            for mv in (Fraction(0), Fraction(1, 10), Fraction(1), Fraction(5)):
                holds = mv <= Lv * Tv * mv
                if holds != (mv == 0):
                    ok = False
    ck.true("m <= L T m with 0 < T < 1/L and m >= 0 forces m = 0 (samples)", ok)
    return {}


ITEMS = {
    "S01": item_S01, "S02": item_S02, "S03": item_S03, "S04": item_S04,
    "S05": item_S05, "S06": item_S06, "S07": item_S07, "P01": item_P01,
    "B01": item_B01, "B02": item_B02, "X01": item_X01, "X02": item_X02,
    "X03": item_X03, "X04": item_X04, "Y01": item_Y01, "Y02": item_Y02,
    "Y03": item_Y03, "K01": item_K01, "K02": item_K02, "K03": item_K03,
    "K04": item_K04, "K05": item_K05, "K06": item_K06, "K07": item_K07,
    "K08": item_K08, "T01": item_T01, "T02": item_T02, "T03": item_T03,
    "T04": item_T04, "T05": item_T05, "T06": item_T06, "T07": item_T07,
    "T08": item_T08, "R01": item_R01, "R02": item_R02, "M01": item_M01,
    "M02": item_M02, "M03": item_M03, "H01": item_H01, "H02": item_H02,
    "D01": item_D01,
}


# ---------------------------------------------------------------------------
# Driver.
# ---------------------------------------------------------------------------

def parse_args(argv):
    control = None
    i = 0
    while i < len(argv):
        a = argv[i]
        if a == "--negative-control":
            if i + 1 >= len(argv):
                raise UsageError("--negative-control needs a name")
            control = argv[i + 1]
            i += 2
        elif a.startswith("--negative-control="):
            control = a.split("=", 1)[1]
            i += 1
        else:
            raise UsageError("unknown argument %s" % a)
    if control is not None and control not in CONTROLS:
        raise UsageError("unknown negative control %s (known: %s)"
                         % (control, ", ".join(sorted(CONTROLS))))
    return control


def short(text, limit=240):
    text = " ".join(str(text).split())
    return text if len(text) <= limit else text[:limit - 3] + "..."


def run(control):
    ctx = Ctx(control)
    results = {}
    for iid in ITEM_IDS:
        ck = Checker()
        values = {}
        status = "fails"
        note = None
        try:
            values = ITEMS[iid](ctx, ck) or {}
            status = "holds" if ck.ok else "fails"
        except Missing as e:
            status = "skipped"
            note = "prerequisite missing: %s" % e
        except Exception as e:      # recorded as a failure, never a traceback
            status = "fails"
            note = "error %s: %s" % (type(e).__name__, e)
        results[iid] = (status, ck, values, note)

    block = ["family347 canonical summary v1", "source_commit %s" % SOURCE_COMMIT]
    for iid in ITEM_IDS:
        block.append("%s %s" % (iid, "holds" if results[iid][0] == "holds" else "fails"))
    for name, owner in VALUE_SPEC:
        status, _, values, _ = results[owner]
        if status == "holds" and name in values:
            block.append("value %s %s" % (name, values[name]))
        else:
            block.append("value %s missing" % name)
    block.append("end")
    data = "".join(line + "\n" for line in block)
    digest = hashlib.sha256(data.encode("ascii")).hexdigest()
    sys.stdout.write(data)
    print("summary_sha256 = %s" % digest)

    for iid in ITEM_IDS:
        status, ck, _, note = results[iid]
        if status == "holds":
            print("# %s holds (%d exact checks)" % (iid, ck.count))
        elif status == "skipped":
            print("# %s skipped: %s" % (iid, short(note)))
        else:
            msgs = list(ck.failures[:3])
            if note:
                msgs.append(note)
            extra = len(ck.failures) - 3
            tail = " (+%d more)" % extra if extra > 0 else ""
            print("# %s fails: %s%s" % (iid, short("; ".join(msgs)), tail))

    all_hold = all(results[i][0] == "holds" for i in ITEM_IDS)
    pinned_ok = digest == PINNED_SUMMARY_SHA256
    print("# items holding: %d of %d" % (sum(1 for i in ITEM_IDS if results[i][0] == "holds"),
                                         len(ITEM_IDS)))
    if pinned_ok:
        print("# summary hash equals PINNED_SUMMARY_SHA256")
    else:
        print("# summary hash differs from PINNED_SUMMARY_SHA256 = %s" % PINNED_SUMMARY_SHA256)
    if control is not None:
        target = CONTROLS[control]
        print("# negative control: %s" % control)
        t_status, t_ck, _, t_note = results[target]
        # a successful rejection needs a recorded mathematical mismatch at
        # the intended item, not an exception or a skipped prerequisite
        if t_status == "fails" and t_note is None and t_ck.failures:
            print("# intended rejection: %s fails" % target)
        else:
            print("# intended rejection: %s DID NOT FAIL (status %s)" % (target, t_status))
        print("RESULT: fails")
        return 1
    if all_hold and pinned_ok:
        print("RESULT: holds")
        return 0
    print("RESULT: fails")
    return 1


def main(argv):
    try:
        control = parse_args(argv)
    except UsageError as e:
        print("# usage error: %s" % e)
        print("RESULT: fails")
        return 2
    try:
        return run(control)
    except Exception as e:      # never a traceback
        print("# internal error: %s: %s" % (type(e).__name__, e))
        print("RESULT: fails")
        return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))

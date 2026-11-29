"""DIMACS: m=3 transversal with all points of T_* in the box [L, H]^3 (general-lift sub-case),
plus the implied redundant constraints of gen_cnf2 (AMO per pair, per-class cardinality)."""
import itertools, sys
from gen_cnf2 import seqcounter_atleast
m = 3; L, H, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
NZ = list(itertools.product(range(m), repeat=3))[1:]
var = {}; cls = []
def new(key=None):
    k = len(var) + 1; var[key if key is not None else ('aux', k)] = k; return k
allowed = {(v, i): [a for a in range(L, H + 1) if a % m == v[i]] for v in NZ for i in range(3)}
for (v, i), A in allowed.items():
    for a in A: new(('x', v, i, a))
    cls.append([var['x', v, i, a] for a in A])
    for a, b in itertools.combinations(A, 2): cls.append([-var['x', v, i, a], -var['x', v, i, b]])
E = {}
def eq(u, v, i, e):   # t_i(v) - t_i(u) = e
    k = (u, v, i, e)
    if k in E: return E[k]
    z = new(); E[k] = z
    for a in allowed[u, i]:
        if a + e in allowed[v, i]: cls.append([-z, -var['x', u, i, a], var['x', v, i, a + e]])
        else: cls.append([-z, -var['x', u, i, a]])
    return z
bypair = {}
for d in itertools.product(range(-m, m + 1), repeat=3):
    if not any(c % m for c in d): continue
    r = tuple(c % m for c in d); ors = []
    for u in NZ:
        v = tuple((u[i] + r[i]) % m for i in range(3))
        if v == (0, 0, 0): continue
        c = new(); ors.append(c)
        for i in range(3): cls.append([-c, eq(u, v, i, d[i])])
        bypair.setdefault((u, r), []).append(c)
    cls.append(ors)
byclass = {}
for (u, r), xs in bypair.items():
    for a, b in itertools.combinations(xs, 2): cls.append([-a, -b])
    y = new(); cls.append([-y] + xs)
    for x in xs: cls.append([-x, y])
    byclass.setdefault(r, []).append(y)
for r, ys in byclass.items():
    need = 1
    for c in r: need *= 3 if c == 0 else 2
    seqcounter_atleast(ys, need, lambda: new(), cls)
with open(out, 'w') as f:
    f.write(f'p cnf {len(var)} {len(cls)}\n')
    for c in cls: f.write(' '.join(map(str, c)) + ' 0\n')
print(out, len(var), len(cls))

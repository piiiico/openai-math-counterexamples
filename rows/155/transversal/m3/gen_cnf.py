"""Write the DIMACS CNF 'a residue transversal with the difference property exists'
for modulus m with lifts t(v) = v + m*h(v), h(v) in [lo, hi]^3 (v canonical in [0, m-1]^3).
Standard library only. Variables are numbered deterministically."""
import itertools, sys

def build(m, lo, hi):
    R = list(itertools.product(range(m), repeat=3))
    NZ = [v for v in R if v != (0, 0, 0)]
    A = list(range(lo, hi + 1))
    var = {}
    def new(key):
        var[key] = len(var) + 1
        return var[key]
    for v in NZ:
        for i in range(3):
            for a in A:
                new(('x', v, i, a))
    cls = []
    for v in NZ:
        for i in range(3):
            cls.append([var['x', v, i, a] for a in A])
            for a, b in itertools.combinations(A, 2):
                cls.append([-var['x', v, i, a], -var['x', v, i, b]])
    def edge(u, v, i, dl):
        key = ('e', u, v, i, dl)
        if key in var:
            return var[key]
        e = new(key)
        for a in A:
            if a + dl in A:
                cls.append([-e, -var['x', u, i, a], var['x', v, i, a + dl]])
            else:
                cls.append([-e, -var['x', u, i, a]])
        return e
    req = [d for d in itertools.product(range(-m, m + 1), repeat=3) if any(c % m for c in d)]
    for d in req:
        r = tuple(c % m for c in d)
        ors = []
        for u in NZ:
            v = tuple((u[i] + r[i]) % m for i in range(3))
            if v == (0, 0, 0):
                continue
            dl = [(d[i] - (v[i] - u[i])) // m for i in range(3)]
            c = new(('c', d, u))
            ors.append(c)
            for i in range(3):
                cls.append([-c, edge(u, v, i, dl[i])])
        cls.append(ors)
    return var, cls

def main():
    m, lo, hi, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    var, cls = build(m, lo, hi)
    with open(out, 'w') as f:
        f.write(f'p cnf {len(var)} {len(cls)}\n')
        for c in cls:
            f.write(' '.join(map(str, c)) + ' 0\n')
    print(out, len(var), len(cls))

if __name__ == '__main__':
    main()

"""gen_cnf.py plus redundant constraints: per ordered pair at most one realized d,
per residue class r a cardinality constraint (#pairs realizing some d in class r) >= |class r|.
Both are implied by the base encoding (so equisatisfiable)."""
import itertools, sys
sys.path.insert(0, '.')
from gen_cnf import build

def seqcounter_atleast(lits, k, new, cls):
    # at least k of lits true  <=>  at most n-k of negations true; sequential counter (Sinz) on negations
    neg = [-l for l in lits]; n = len(neg); K = n - k
    if K < 0:
        cls.append([]); return
    if K == 0:
        for l in lits: cls.append([l])
        return
    s = [[new() for j in range(K)] for i in range(n)]
    cls.append([-neg[0], s[0][0]])
    for j in range(1, K): cls.append([-s[0][j]])
    for i in range(1, n):
        cls.append([-neg[i], s[i][0]]); cls.append([-s[i-1][0], s[i][0]])
        for j in range(1, K):
            cls.append([-neg[i], -s[i-1][j-1], s[i][j]]); cls.append([-s[i-1][j], s[i][j]])
        cls.append([-neg[i], -s[i-1][K-1]])

def main():
    m, lo, hi, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    var, cls = build(m, lo, hi)
    cnt = [len(var)]
    def new():
        cnt[0] += 1; return cnt[0]
    bypair = {}
    for key, x in list(var.items()):
        if key[0] == 'c':
            _, d, u = key
            r = tuple(c % m for c in d)
            bypair.setdefault((u, r), []).append(x)
    byclass = {}
    for (u, r), xs in bypair.items():
        for a, b in itertools.combinations(xs, 2): cls.append([-a, -b])
        y = new()   # pair useful <-> OR xs
        cls.append([-y] + xs)
        for x in xs: cls.append([-x, y])
        byclass.setdefault(r, []).append(y)
    for r, ys in byclass.items():
        need = 1
        for c in r: need *= 3 if c == 0 else 2
        seqcounter_atleast(ys, need, new, cls)
    with open(out, 'w') as f:
        f.write(f'p cnf {cnt[0]} {len(cls)}\n')
        for c in cls: f.write(' '.join(map(str, c)) + ' 0\n')
    print(out, cnt[0], len(cls))
if __name__ == "__main__": main()

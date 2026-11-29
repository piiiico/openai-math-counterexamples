#!/usr/bin/env python3
"""Write a DIMACS CNF for the difference property at m = 3.

Usage:  python3 cnf_m3.py LO HI OUT.cnf

The CNF is satisfiable if and only if there is an assignment
h: (nonzero residues mod 3) -> {LO..HI}^3 such that, with t(v) = v + 3 h(v)
and T_* = {t(v) : v != 0},

    R_3 = {d in Z^3 : max|d_i| <= 3, d not in 3 Z^3}  is a subset of  T_* - T_*.

(t(0) is not in T_*, so h(0) plays no role and is not encoded.)

Encoding
--------
Variables (numbered by ``encoding``; ``decode_m3.py`` uses the same function):

  x[v, i, a]   for each nonzero residue v (26 of them), coordinate i in
               {0,1,2} and value a in LO..HI: "h(v)_i = a".
  y[d, u]      for each requested d in R_3 and each nonzero residue u whose
               partner v = (u + d) mod 3 is also nonzero: "the pair (u, v)
               realizes d, i.e. t(v) - t(u) = d".

For a pair (u, v = (u + d) mod 3) put q = (d - (v - u)) / 3, an integer
vector because v = u + d (mod 3).  Then t(v) - t(u) = d iff h(v) - h(u) = q.

Clauses:

  (1) exactly one value per (v, i):  OR_a x[v,i,a]  and, for a < b,
      (-x[v,i,a] OR -x[v,i,b]);
  (2) for each d in R_3:  OR_u y[d,u]  (some candidate pair realizes d);
  (3) for each y[d,u], coordinate i and value a in LO..HI:
        if a + q_i is in LO..HI:  (-y[d,u] OR -x[u,i,a] OR x[v,i,a+q_i]),
        otherwise:                (-y[d,u] OR -x[u,i,a]).

Soundness (model -> valid h).  By (1) each (v, i) has exactly one true
x[v,i,a]; let h(v)_i be that a, so h maps into {LO..HI}^3.  Fix d in R_3.
By (2) some y[d,u] is true; let v = (u + d) mod 3 (nonzero by construction).
For each i, x[u,i,h(u)_i] is true, so the clause of (3) with a = h(u)_i
forces a + q_i into LO..HI (otherwise that clause is falsified) and forces
x[v,i,h(u)_i+q_i], hence h(v)_i = h(u)_i + q_i by (1).  So h(v) - h(u) = q
and t(v) - t(u) = (v - u) + 3q = d with u, v nonzero, i.e. d is in
T_* - T_*.

Completeness (valid h -> model).  Set x[v,i,a] true iff h(v)_i = a, so (1)
holds.  Set y[d,u] true iff t(v) - t(u) = d for v = (u + d) mod 3.  For each
d in R_3 there are nonzero u, v with t(v) - t(u) = d; reducing mod 3 gives
v = u + d (mod 3), so v = (u + d) mod 3 and y[d,u] is a candidate variable
that is true, giving (2).  For (3): if y[d,u] is false the clause holds; if
it is true then h(v) - h(u) = q, so for a = h(u)_i the value a + q_i = h(v)_i
lies in LO..HI and x[v,i,a+q_i] is true, and for a != h(u)_i the literal
-x[u,i,a] is true.  Hence every clause is satisfied.

Standard library only.
"""

import sys
from itertools import combinations

M = 3


def residues():
    """All residues in {0,1,2}^3 in lexicographic order."""
    return [(a, b, c) for a in range(M) for b in range(M) for c in range(M)]


def nonzero_residues():
    return [v for v in residues() if v != (0, 0, 0)]


def requested():
    """R_3 in lexicographic order."""
    span = range(-M, M + 1)
    return [(a, b, c) for a in span for b in span for c in span
            if a % M or b % M or c % M]


def partner(u, d):
    return tuple((u[i] + d[i]) % M for i in range(3))


def quotient(u, v, d):
    """q with t(v) - t(u) = d  iff  h(v) - h(u) = q."""
    return tuple((d[i] - (v[i] - u[i])) // M for i in range(3))


def candidate_pairs(d):
    """Nonzero u (lexicographic) whose partner (u + d) mod 3 is nonzero."""
    return [u for u in nonzero_residues() if partner(u, d) != (0, 0, 0)]


def encoding(lo, hi):
    """Return (num_vars, x_var, y_var, clauses).

    x_var[(v, i, a)] and y_var[(d, u)] give DIMACS variable numbers.
    """
    if lo > hi:
        raise ValueError("LO must be <= HI")
    values = range(lo, hi + 1)
    x_var = {}
    for v in nonzero_residues():
        for i in range(3):
            for a in values:
                x_var[(v, i, a)] = len(x_var) + 1
    y_var = {}
    for d in requested():
        for u in candidate_pairs(d):
            y_var[(d, u)] = len(x_var) + len(y_var) + 1
    clauses = []
    for v in nonzero_residues():
        for i in range(3):
            clauses.append([x_var[(v, i, a)] for a in values])
            for a, b in combinations(values, 2):
                clauses.append([-x_var[(v, i, a)], -x_var[(v, i, b)]])
    for d in requested():
        clauses.append([y_var[(d, u)] for u in candidate_pairs(d)])
    for (d, u), y in y_var.items():
        v = partner(u, d)
        q = quotient(u, v, d)
        for i in range(3):
            for a in values:
                if lo <= a + q[i] <= hi:
                    clauses.append([-y, -x_var[(u, i, a)], x_var[(v, i, a + q[i])]])
                else:
                    clauses.append([-y, -x_var[(u, i, a)]])
    return len(x_var) + len(y_var), x_var, y_var, clauses


def write_dimacs(lo, hi, path):
    num_vars, x_var, y_var, clauses = encoding(lo, hi)
    with open(path, "w", encoding="ascii") as out:
        out.write(f"c difference property at m = {M}, h(v) in {{{lo}..{hi}}}^3\n")
        out.write(f"c x variables 1..{len(x_var)}, y variables "
                  f"{len(x_var) + 1}..{num_vars} (see cnf_m3.encoding)\n")
        out.write(f"p cnf {num_vars} {len(clauses)}\n")
        for clause in clauses:
            out.write(" ".join(map(str, clause)) + " 0\n")
    return num_vars, len(clauses)


def main(argv):
    if len(argv) != 4:
        print(__doc__.split("\n")[2].strip(), file=sys.stderr)
        return 2
    lo, hi, path = int(argv[1]), int(argv[2]), argv[3]
    num_vars, num_clauses = write_dimacs(lo, hi, path)
    print(f"wrote {path}: {num_vars} variables, {num_clauses} clauses")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))

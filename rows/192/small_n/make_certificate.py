#!/usr/bin/env python3
"""Generate certificate.json: exact dual certificates for the bound of PROOF.md Lemma 4.

For every 2 <= d < n <= N_MAX this solves the symmetric L1 regression

    minimize  E|s_n - sum_k y_k e_k|   over y_k, k odd, d < k <= n,

exactly in rational arithmetic, by enumerating the vertices of the problem.
Here e_k is the k-th elementary symmetric polynomial of the coordinates. At a
point with w coordinates equal to -1 it takes the Krawtchouk value K_k(w), and
the residual at n - w is minus the residual at w. So only w < n/2 matter, and
an optimum makes the residual vanish at m = #k of those points.

Soundness does not depend on optimality: check.py verifies the recorded bound
of whatever y is written, and any y gives a valid upper bound by Lemma 4.
Standard library only. Usage: python3 make_certificate.py [--stdout]
"""
from fractions import Fraction
from itertools import combinations
from math import comb
import json
import sys

N_MAX = 12
SCHEMA = "family192_small_n dual certificates v1"


def kraw(n, k, w):
    """Value of e_k = sum_{|S|=k} chi_S at a point with w coordinates equal to -1."""
    return sum((-1) ** j * comb(w, j) * comb(n - w, k - j) for j in range(k + 1))


def solve(rows, rhs):
    """Solve a square rational system by Gauss-Jordan elimination; None if singular."""
    m = len(rows)
    a = [[Fraction(x) for x in row] + [Fraction(b)] for row, b in zip(rows, rhs)]
    for c in range(m):
        piv = next((r for r in range(c, m) if a[r][c] != 0), None)
        if piv is None:
            return None
        a[c], a[piv] = a[piv], a[c]
        for r in range(m):
            if r != c and a[r][c] != 0:
                f = a[r][c] / a[c][c]
                a[r] = [x - f * y for x, y in zip(a[r], a[c])]
    return [a[i][m] / a[i][i] for i in range(m)]


def objective(n, ks, y):
    total = Fraction(0)
    for w in range(n + 1):
        r = (n - 2 * w) - sum(yk * kraw(n, k, w) for k, yk in zip(ks, y))
        total += comb(n, w) * abs(r)
    return total / 2 ** n


def optimal_dual(n, d):
    ks = [k for k in range(d + 1, n + 1) if k % 2 == 1]
    if not ks:
        return ks, [], objective(n, ks, [])
    points = range((n + 1) // 2)  # w < n/2
    best = None
    for sub in combinations(points, len(ks)):
        y = solve([[kraw(n, k, w) for k in ks] for w in sub], [n - 2 * w for w in sub])
        if y is None:
            continue
        val = objective(n, ks, y)
        if best is None or val < best[1]:
            best = (y, val)
    return ks, best[0], best[1]


def build():
    entries = []
    for n in range(3, N_MAX + 1):
        for d in range(2, n):
            ks, y, val = optimal_dual(n, d)
            entries.append({
                "n": n,
                "d": d,
                "y": [[k, str(v)] for k, v in zip(ks, y)],
                "bound": str(val),
            })
    return {
        "schema": SCHEMA,
        "convention": ("p = sum over [k, y_k] of y_k * e_k, with e_k(x) = sum over |S| = k "
                       "of prod_{i in S} x_i; bound = E|x_1 + ... + x_n - p(x)| over the "
                       "uniform cube, exactly; rationals are Python Fraction strings"),
        "n_max": N_MAX,
        "entries": entries,
    }


def dumps(obj):
    return json.dumps(obj, indent=1) + "\n"


if __name__ == "__main__":
    text = dumps(build())
    if "--stdout" in sys.argv[1:]:
        sys.stdout.write(text)
    else:
        with open("certificate.json", "w", encoding="utf-8") as fh:
            fh.write(text)

#!/usr/bin/env python3
"""Generate the explicit residue transversals in transversals/ (not part of the trust base).

The checkers read only the JSON files.  This script records how they were found:

* m = 64: the SHA-256 rule.  Each nonzero residue v gets h(v)_i = bit i (i = 0, 1, 2)
  of the first byte of SHA-256 of the ASCII string "m,v1,v2,v3" (decimal).  The
  same rule is checked directly, without a file, for every m in 6..27.
* m = 4 and m = 5: the SHA-256 rule fails there, so a min-conflicts local search
  over h(v) in {0,1}^3 seeded with SEED_LOCAL[m] is used instead.

In both files t(0) = 0 (omega(0) = 222).  The lift of residue 0 does not enter
the difference property, which only uses T_* = T_0 minus {t(0)}.

Encoding (matches Lean's LiftAssignment m = Residue3 m -> Fin 3 -> Fin 5 and
representative m w v i = v_i + m * (w v i - 2)): row k = v1*m + v2 is a string of
3m digits; characters 3*v3 .. 3*v3+2 are omega(v)_1, omega(v)_2, omega(v)_3.

Usage: python3 make_transversals.py [--out-dir transversals]
"""

import argparse
import hashlib
import itertools
import json
import os
import random
from collections import Counter

SEED_LOCAL = {4: 1, 5: 1}
SCHEMA = "family155-residue-transversal/1"


def requested(m):
    return [d for d in itertools.product(range(-m, m + 1), repeat=3)
            if any(c % m for c in d)]


def local_search(m, seed, max_iterations=400000):
    rnd = random.Random(seed)
    nonzero = list(itertools.product(range(m), repeat=3))[1:]
    req = set(requested(m))
    h = {v: tuple(rnd.randint(0, 1) for _ in range(3)) for v in nonzero}
    count = Counter()

    def point(v):
        return tuple(v[i] + m * h[v][i] for i in range(3))

    def contribute(v, sign):
        p = point(v)
        for u in nonzero:
            if u != v:
                q = point(u)
                a = tuple(p[i] - q[i] for i in range(3))
                b = tuple(-x for x in a)
                if a in req:
                    count[a] += sign
                if b in req:
                    count[b] += sign

    for i, v in enumerate(nonzero):
        p = point(v)
        for u in nonzero[i + 1:]:
            q = point(u)
            a = tuple(p[k] - q[k] for k in range(3))
            if a in req:
                count[a] += 1
                count[tuple(-x for x in a)] += 1
    missing = sum(1 for d in req if count[d] == 0)
    for _ in range(max_iterations):
        if missing == 0:
            return h
        v = rnd.choice(nonzero)
        old = h[v]
        new = tuple(rnd.randint(0, 1) for _ in range(3))
        if new == old:
            continue
        contribute(v, -1)
        h[v] = new
        contribute(v, +1)
        now = sum(1 for d in req if count[d] == 0)
        if now <= missing or rnd.random() < 0.3 ** (now - missing):
            missing = now
        else:
            contribute(v, -1)
            h[v] = old
            contribute(v, +1)
    raise RuntimeError("local search did not finish")


def sha_offsets(m, v):
    """The SHA-256 rule: bits 0, 1, 2 of the first digest byte of 'm,v1,v2,v3'."""
    byte = hashlib.sha256(f"{m},{v[0]},{v[1]},{v[2]}".encode("ascii")).digest()[0]
    return (byte & 1, byte >> 1 & 1, byte >> 2 & 1)


def sha_rule(m):
    return {v: sha_offsets(m, v)
            for v in itertools.product(range(m), repeat=3) if v != (0, 0, 0)}


def encode(m, h, method):
    rows = []
    for v1 in range(m):
        for v2 in range(m):
            row = []
            for v3 in range(m):
                v = (v1, v2, v3)
                offsets = (0, 0, 0) if v == (0, 0, 0) else h[v]
                row.append("".join(str(x + 2) for x in offsets))
            rows.append("".join(row))
    return {
        "schema": SCHEMA,
        "m": m,
        "encoding": ("omega_rows[v1*m+v2][3*v3+i] is the Fin 5 digit omega(v)_i; "
                     "t(v)_i = v_i + m*(omega(v)_i - 2) for v in {0..m-1}^3"),
        "method": method,
        "omega_rows": rows,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--out-dir", default="transversals")
    args = parser.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)
    jobs = [(m, local_search(m, seed),
             f"min-conflicts local search over h in {{0,1}}^3, random.Random({seed})")
            for m, seed in sorted(SEED_LOCAL.items())]
    jobs.append((64, sha_rule(64),
                 "SHA-256 rule: h(v)_i = bit i of sha256('m,v1,v2,v3')[0], i = 0, 1, 2"))
    for m, h, method in jobs:
        path = os.path.join(args.out_dir, f"m{m}.json")
        with open(path, "w") as handle:
            json.dump(encode(m, h, method), handle, indent=1)
            handle.write("\n")
        print(path)


if __name__ == "__main__":
    main()

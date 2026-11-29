#!/usr/bin/env python3
"""Decode a SAT-solver model for ``cnf_m3.py LO HI`` and check it directly.

Usage:  python3 decode_m3.py LO HI MODEL.txt

MODEL.txt is solver output with DIMACS ``v`` lines (an ``s`` status line is
optional; ``s UNSATISFIABLE`` is reported and exits 2).  The variable
numbering is regenerated with ``cnf_m3.encoding(LO, HI)``.

The script
  1. reads every literal from the ``v`` lines and requires each variable
     1..N to be assigned exactly once;
  2. checks that the model satisfies every clause of the regenerated CNF;
  3. decodes h(v) from the x variables (exactly one true value per (v, i));
  4. checks the difference property directly, without the y variables:
     T_* = {v + 3 h(v) : v != 0} and every d in R_3 is some x - y with
     x, y in T_*.
Exit 0 if all of this holds, 1 if a check fails, 2 on unusable input.
"""

import sys

from cnf_m3 import M, encoding, nonzero_residues, requested


def read_model(path):
    status = None
    literals = []
    with open(path, encoding="ascii") as handle:
        for line in handle:
            fields = line.split()
            if not fields:
                continue
            if fields[0] == "s":
                status = " ".join(fields[1:])
            elif fields[0] == "v":
                literals.extend(int(field) for field in fields[1:])
    return status, literals


def assignment_from(literals, num_vars):
    values = {}
    for literal in literals:
        if literal == 0:
            continue
        var = abs(literal)
        if var > num_vars or var in values:
            raise ValueError(f"variable {var} out of range or assigned twice")
        values[var] = literal > 0
    missing = [var for var in range(1, num_vars + 1) if var not in values]
    if missing:
        raise ValueError(f"{len(missing)} variables unassigned, e.g. {missing[0]}")
    return values


def decode_h(values, x_var, lo, hi):
    h = {}
    for v in nonzero_residues():
        coords = []
        for i in range(3):
            true_values = [a for a in range(lo, hi + 1) if values[x_var[(v, i, a)]]]
            if len(true_values) != 1:
                raise ValueError(f"h{v}_{i} has {len(true_values)} true values")
            coords.append(true_values[0])
        h[v] = tuple(coords)
    return h


def property_holds(h):
    points = {tuple(v[i] + M * h[v][i] for i in range(3)) for v in h}
    differences = {tuple(x[i] - y[i] for i in range(3))
                   for x in points for y in points if x != y}
    missing = [d for d in requested() if d not in differences]
    return len(points) == len(h), missing


def main(argv):
    if len(argv) != 4:
        print(__doc__.split("\n")[2].strip(), file=sys.stderr)
        return 2
    lo, hi, path = int(argv[1]), int(argv[2]), argv[3]
    num_vars, x_var, _, clauses = encoding(lo, hi)
    status, literals = read_model(path)
    if status is not None and status.upper().startswith("UNSAT"):
        print(f"solver status: {status}; no model to decode")
        return 2
    try:
        values = assignment_from(literals, num_vars)
        h = decode_h(values, x_var, lo, hi)
    except ValueError as error:
        print(f"FAIL: unusable model: {error}")
        return 2
    good = True
    unsatisfied = sum(1 for clause in clauses
                      if not any(values[abs(l)] == (l > 0) for l in clause))
    print(("ok" if unsatisfied == 0 else "FAIL")
          + f": model satisfies all {len(clauses)} clauses ({unsatisfied} violated)")
    good &= unsatisfied == 0
    for v in nonzero_residues():
        print(f"h{v} = {h[v]}")
    distinct, missing = property_holds(h)
    print(("ok" if distinct else "FAIL") + ": the 26 points of T_* are distinct")
    print(("ok" if not missing else "FAIL")
          + f": difference property at m = 3 ({len(requested()) - len(missing)}"
          f" of {len(requested())} requested vectors realized)")
    good &= distinct and not missing
    print("RESULT: holds" if good else "RESULT: fails")
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))

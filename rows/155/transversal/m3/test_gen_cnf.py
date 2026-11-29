"""Spot check of m3/gen_cnf.py: a known valid lift gives a satisfying assignment,
and a broken one violates exactly the coverage clauses of its uncovered vectors."""

import itertools
import json
import os
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gen_cnf  # noqa: E402


def canonical_assignment(m, var, offsets):
    """Truth values forced by offsets h (dict residue -> triple)."""
    value = {}
    for key, x in var.items():
        if key[0] == "x":
            _, v, i, a = key
            value[x] = offsets[v][i] == a
        elif key[0] == "e":
            _, u, v, i, dl = key
            value[x] = offsets[v][i] - offsets[u][i] == dl
        else:
            _, d, u = key
            v = tuple((u[i] + d[i]) % m for i in range(3))
            value[x] = all(v[i] + m * offsets[v][i] - u[i] - m * offsets[u][i] == d[i]
                           for i in range(3))
    return value


def violated(cls, value):
    return [c for c in cls if not any(value[abs(l)] == (l > 0) for l in c)]


class GenCnf(unittest.TestCase):
    def offsets_m4(self):
        with open(os.path.join(HERE, "..", "transversals", "m4.json")) as handle:
            rows = json.load(handle)["omega_rows"]
        return {v: tuple(int(rows[v[0] * 4 + v[1]][3 * v[2] + i]) - 2 for i in range(3))
                for v in itertools.product(range(4), repeat=3) if v != (0, 0, 0)}

    def test_valid_lift_satisfies(self):
        var, cls = gen_cnf.build(4, 0, 1)
        self.assertEqual(violated(cls, canonical_assignment(4, var, self.offsets_m4())), [])

    def test_broken_lift_violates_only_coverage(self):
        offsets = self.offsets_m4()
        offsets[(0, 0, 1)] = (0, 0, 0)
        var, cls = gen_cnf.build(4, 0, 1)
        bad = violated(cls, canonical_assignment(4, var, offsets))
        self.assertTrue(bad)
        cover = {x for key, x in var.items() if key[0] == "c"}
        self.assertTrue(all(all(abs(l) in cover and l > 0 for l in c) for c in bad))


if __name__ == "__main__":
    unittest.main()

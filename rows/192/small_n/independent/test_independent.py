"""Unit tests for the light parts of the independent implementation.

Written by a separate Anthropic Claude agent (Claude Code, Opus) from
../PROOF.md, ../certificate.json and TASK.md, without seeing ../check.py,
../test_check.py, ../make_certificate.py or ../output.txt.

Run from this directory: python3 -m unittest discover -s . -p 'test_*.py'.
If F192_BIN names the compiled f192, its cube mode is also compared with a
pure-Python evaluation.
"""

from __future__ import annotations

import itertools
import json
import math
import os
import subprocess
import unittest
from fractions import Fraction

import verify


def cube_rows_python(n: int):
    """(multiplicity, s_n, e_0..e_n) from the definition, merged like f192."""
    counts: dict[tuple[int, ...], int] = {}
    for x in itertools.product((-1, 1), repeat=n):
        e = [0] * (n + 1)
        for k in range(n + 1):
            for S in itertools.combinations(range(n), k):
                e[k] += math.prod(x[i] for i in S)
        key = (sum(x), *e)
        counts[key] = counts.get(key, 0) + 1
    return [(counts[key], key[0], tuple(key[1:])) for key in sorted(counts)]


def krawtchouk_mean(n: int, y: dict[int, Fraction]) -> Fraction:
    """The closed form of PROOF.md, used here only as a test oracle."""
    total = Fraction(0)
    for w in range(n + 1):
        p = sum(
            (yk * sum((-1) ** j * math.comb(w, j) * math.comb(n - w, k - j) for j in range(k + 1))
             for k, yk in y.items()),
            Fraction(0),
        )
        total += math.comb(n, w) * abs(n - 2 * w - p)
    return total / 2**n


class TestFractions(unittest.TestCase):
    def test_fstr(self):
        self.assertEqual(verify.fstr(Fraction(6, 4)), "3/2")
        self.assertEqual(verify.fstr(Fraction(4, 2)), "2")
        self.assertEqual(verify.fstr(Fraction(-1, 3)), "-1/3")

    def test_parse_fraction_is_strict(self):
        self.assertEqual(verify.parse_fraction("143/70"), Fraction(143, 70))
        for bad in ("2/4", "1.5", " 1/3", "3/1", 3):
            with self.assertRaises(verify.InputError):
                verify.parse_fraction(bad)

    def test_floor_grid(self):
        self.assertEqual(verify.floor_grid(Fraction(331, 144), Fraction(1, 16)), Fraction(9, 4))
        self.assertEqual(verify.floor_grid(Fraction(12, 7), Fraction(1, 4)), Fraction(3, 2))
        self.assertEqual(verify.floor_grid(Fraction(-1, 3), Fraction(1, 2)), Fraction(-1, 2))
        self.assertEqual(verify.floor_grid(Fraction(7, 4), Fraction(1, 4)), Fraction(7, 4))


class TestTransforms(unittest.TestCase):
    def test_walsh_fast_matches_definition(self):
        for n in range(1, 5):
            for mask in (0, 1, 0b0110, 0xE8, 0xBEEF & ((1 << 2**n) - 1)):
                mask &= (1 << 2**n) - 1
                values = verify.table_values(n, mask)
                fast = verify.walsh_fast(n, values)
                direct = verify.spectrum_direct(n, values)
                for S_tuple, coeff in direct.items():
                    S = sum(1 << (n - 1 - i) for i in S_tuple)  # x_{i+1} is bit n-1-i
                    self.assertEqual(Fraction(fast[S], 2**n), coeff)

    def test_majority_and_dictator(self):
        degree, L = verify.degree_and_L(3, verify.spectrum_direct(3, verify.table_values(3, 0xE8)))
        self.assertEqual((degree, L), (3, Fraction(3, 2)))
        for n in range(1, 8):
            self.assertEqual(verify.dictator_ratio_squared(n), 1)

    def test_python_brute_force_small(self):
        stats = verify.brute_force_table(2)
        self.assertEqual({d: c for d, (c, _, _) in stats.items()}, {0: 2, 1: 4, 2: 10})


class TestCertificateEvaluation(unittest.TestCase):
    def test_cube_rows_agree_with_krawtchouk(self):
        y = {3: Fraction(-1), 5: Fraction(1, 3)}
        for n in range(1, 8):
            rows = cube_rows_python(n)
            yy = {k: v for k, v in y.items() if k <= n}
            self.assertEqual(verify.mean_abs_residual(n, rows, yy), krawtchouk_mean(n, yy))

    def test_degree_two_certificate_gives_one(self):
        for n in range(3, 8):
            y = {k: Fraction(-1) for k in range(3, n + 1, 2)}
            self.assertEqual(verify.mean_abs_residual(n, cube_rows_python(n), y), 1)

    @unittest.skipUnless(os.environ.get("F192_BIN"), "F192_BIN not set")
    def test_c_cube_matches_python(self):
        out = subprocess.run([os.environ["F192_BIN"], "cube", "7"], capture_output=True, check=True)
        for block in json.loads(out.stdout)["cube"]:
            n = block["n"]
            rows = [(r[0], r[1], tuple(r[2:])) for r in block["rows"]]
            self.assertEqual(rows, cube_rows_python(n))

    def test_malformed_certificates_are_rejected(self):
        import tempfile
        from pathlib import Path

        bad_entries = (
            {"n": 3, "d": 2, "y": [[3, "-2/2"]], "bound": "1"},
            {"n": 3, "d": 2, "y": [[3, "-1"], [3, "-1"]], "bound": "1"},
            {"n": 3, "d": 2, "y": [["3", "-1"]], "bound": "1"},
            {"n": 3.0, "d": 2, "y": [], "bound": "1"},
        )
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "c.json"
            for entry in bad_entries:
                path.write_text(json.dumps({"entries": [entry]}), encoding="utf-8")
                with self.assertRaises(verify.InputError):
                    verify.load_certificate(path)

    def test_odd_indices(self):
        self.assertEqual(verify.odd_indices(7, 3), {5, 7})
        self.assertEqual(verify.odd_indices(4, 3), set())
        self.assertEqual(verify.odd_indices(12, 2), {3, 5, 7, 9, 11})

    def test_t6_small(self):
        checks = verify.Checks()
        text, attained = verify.t6_entry(5, 3, Fraction(3, 2), cube_rows_python(5), checks)
        self.assertIn("attains the bound", text)
        self.assertTrue(attained)
        self.assertEqual(checks.failures, [])
        verify.t6_entry(5, 3, Fraction(1), cube_rows_python(5), checks)
        self.assertTrue(checks.failures)  # a feasible f beats a false bound

    def test_t6_requires_attainment(self):
        entries = [{"n": 5, "d": 3, "y": {5: Fraction(1)}, "bound": Fraction(2)}]
        checks, out = verify.Checks(), []
        verify.section_t6(entries, {5: cube_rows_python(5)}, checks, out)
        self.assertEqual(len(checks.failures), 1)
        self.assertIn("not attained", checks.failures[0])


class TestAssembly(unittest.TestCase):
    def setUp(self):
        self.B = {}
        for n in range(1, verify.N_MAX + 1):
            for d in range(1, n + 1):
                self.B[(n, d)] = Fraction(n)  # weak: the averaging term decides

    def test_recursion_and_floor(self):
        U, terms = verify.assemble(self.B, Fraction(3, 2), None)
        self.assertEqual(U[(2, 2)], 2)
        self.assertEqual(terms[(3, 2)]["avg"], Fraction(3, 2) * U[(2, 2)])
        self.assertEqual(U[(3, 3)], verify.floor_grid(Fraction(3, 2) * U[(2, 2)], Fraction(1, 4)))
        self.assertEqual(U[(7, 3)], Fraction(3, 2))
        self.assertNotIn("X", terms[(8, 3)])

    def test_controls_change_the_recursion(self):
        U, _ = verify.assemble(self.B, Fraction(3, 2), "no-exact-d3")
        self.assertGreater(U[(7, 3)], Fraction(3, 2))
        U0, _ = verify.assemble(self.B, Fraction(3, 2), None)
        U1, _ = verify.assemble(self.B, Fraction(3, 2), "no-granularity")
        self.assertTrue(all(U1[k] >= U0[k] for k in U0))
        self.assertTrue(any(U1[k] > U0[k] for k in U0))


class TestOpen12Pin(unittest.TestCase):
    def test_a_different_open_case_is_a_failure(self):
        B = {(n, d): Fraction(n) for n in range(1, 13) for d in range(1, n + 1)}
        t1 = {"A_le": {}, "r2max": {}}
        t2 = {"A63": Fraction(3, 2), "A73": Fraction(3, 2)}
        checks, out = verify.Checks(), []
        _, open12, _ = verify.section_assembly(B, t1, t2, None, checks, out)
        self.assertNotEqual(open12, verify.EXPECTED_OPEN12)
        self.assertTrue(any(f.startswith("open12 is") for f in checks.failures))


class TestCanonical(unittest.TestCase):
    def test_key_order_and_format(self):
        B = {(n, d): Fraction(1) for n in range(1, 13) for d in range(1, n + 1)}
        U = dict(B)
        obj = verify.canonical_object(
            {"A63": Fraction(3, 2), "A73": Fraction(3, 2), "D53": 1, "D63": 2},
            B, U, [[1, "1"]], [[5, "9/4"]],
        )
        text = verify.canonical_bytes(obj).decode()
        keys = ["A63", "A73", "B", "D53", "D63", "R2", "U", "open12"]
        positions = [text.index(f'"{k}":') for k in keys]
        self.assertEqual(positions, sorted(positions))
        self.assertNotIn(" ", text)
        self.assertFalse(text.endswith("\n"))
        self.assertEqual(len(obj["B"]), sum(n - 1 for n in range(2, 13)))


if __name__ == "__main__":
    unittest.main()

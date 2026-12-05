"""Unit tests for check.py (row 195).  Run from the packet directory:

    uv run --no-project --python 3.13 --with-requirements requirements.txt \
        python -m unittest -q test_check
"""

import contextlib
import io
import json
import pathlib
import unittest

import sympy as sp

import check

HERE = pathlib.Path(__file__).resolve().parent
n = check.n


def run_main(argv):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        status = check.main(argv)
    return status, buf.getvalue()


class Helpers(unittest.TestCase):
    def setUp(self):
        check.CONTROL = None

    def test_fmt_and_tokens(self):
        self.assertEqual(check.fmt(sp.Rational(-10, 4)), "-5/2")
        self.assertEqual(check.fmt(7), "7")
        self.assertEqual(check.poly_token(5 * n ** 3, n), "0,0,0,5")
        self.assertEqual(check.poly_token(0, n), "0")
        self.assertEqual(check.in_t(5 - 20 / n + 20 / n ** 2), "5,-20,20")
        with self.assertRaises(check.CheckFailure):
            check.poly_token(n / sp.Symbol("y"), n)

    def test_lattice(self):
        self.assertEqual(check.dot(check.K_B, check.K_B), 5)
        self.assertEqual(list(check.delta_class()), [6, -2, -2, -2, -2])
        self.assertEqual(check.dot(check.comp_class(("L", 1)),
                                   check.comp_class(("L", 6))), 1)
        self.assertEqual(check.dot(check.comp_class(("L", 1)),
                                   check.comp_class(("L", 2))), 0)
        self.assertEqual(check.genus(("e", 3)), 0)
        self.assertEqual(check.opposite_pairs(), [(1, 6), (2, 5), (3, 4)])

    def test_formal_divisors(self):
        a = {("L", 1): 1, ("e", 1): 2}
        self.assertEqual(check.dsum(a, check.dscale(-1, a)), {})
        self.assertEqual(list(check.divisor_class(check.total_transform(4))),
                         [1, 0, 0, 0, 0])

    def test_coordinates(self):
        self.assertEqual(check.cross((1, 0, 0), (0, 1, 0)), (0, 0, 1))
        self.assertEqual(check.normalize((0, -2, -2)), (0, 1, 1))
        self.assertTrue(check.proportional((1, 2, 3), (-2, -4, -6)))
        with self.assertRaises(check.CheckFailure):
            check.normalize((0, 0, 0))

    def test_valuation(self):
        self.assertEqual([check.valuation(("e", 3), check.LINES, b)
                          for b in range(1, 6)], [-1, 0, -1, 0, -1])
        self.assertEqual([check.valuation(("L", 6), check.LINES, b)
                          for b in range(1, 6)], [-1] * 5)

    def test_euler_and_chern(self):
        self.assertEqual(check.euler_data(), (7, -10, 15, 2))
        K2, c2 = check.chern_numbers()
        self.assertEqual(sp.expand(K2 - 2 * c2 - n ** 3 * (n ** 2 - 10)), 0)
        self.assertEqual(check.H_squared().subs(n, 7), 1715)

    def test_multiplier_rejects_non_multiples(self):
        with self.assertRaises(check.CheckFailure):
            check.multiplier_of_minus_KB(check.L_CLASS)

    def test_hrr_P2_line_bundle(self):
        # chi(O_{P^2}(t)) = (t+1)(t+2)/2
        t = sp.Symbol("t")
        self.assertEqual(sp.expand(check.hrr_P2(t, 1, 0, 0)
                                   - (t + 1) * (t + 2) / 2), 0)

    def test_hrr_surface_structure_sheaf(self):
        # chi(O_X(tH)) = chi(O_X) + (t^2 h - t k)/2 for u = 1, c_1 = 0
        t, h, k, chiO = sp.symbols("t h k chiO")
        val = check.hrr_surface(t, 1, 0, h, k, 0, chiO, 0)
        self.assertEqual(sp.expand(val - (chiO + (t ** 2 * h - t * k) / 2)), 0)

    def test_truncated_mul(self):
        x = sp.Symbol("x")
        self.assertEqual(check.truncated_mul(1 + x, 1 + x ** 2, x),
                         1 + x + x ** 2)


class Ledger(unittest.TestCase):
    def test_ledger_ids_and_fragments(self):
        ledger = json.loads((HERE / "identities.json").read_text())
        self.assertEqual([e["id"] for e in ledger["checked"]], list(check.ORDER))
        self.assertTrue(all(e["result"] == "holds" for e in ledger["checked"]))
        self.assertTrue(all(e["kind"] in ledger["kinds"]
                            for e in ledger["checked"]))
        self.assertEqual(check.source_fragments(), [])
        self.assertGreaterEqual(len(ledger["not_checked"]), 10)

    def test_value_owners_are_items(self):
        self.assertTrue(set(check.VALUE_OWNER.values()) <= set(check.ORDER))


class Main(unittest.TestCase):
    def test_holds(self):
        status, out = run_main([])
        self.assertEqual(status, 0, out)
        self.assertIn("RESULT: holds", out)
        self.assertIn(f"summary_sha256 = {check.PINNED_SUMMARY_SHA256}", out)

    def test_output_file_matches(self):
        _, out = run_main([])
        self.assertEqual(out, (HERE / "output.txt").read_text())

    def test_every_control_fails(self):
        self.assertEqual(set(check.CONTROLS), set(check.CONTROL_TARGETS))
        for name, target in check.CONTROL_TARGETS.items():
            with self.subTest(control=name):
                status, out = run_main(["--negative-control", name])
                self.assertEqual(status, 1)
                self.assertIn("RESULT: fails", out)
                self.assertIn(f"\n{target} fails\n", out)
                self.assertIn(f"# intended rejection: {target} fails", out)
                self.assertNotIn("Traceback", out)
        check.CONTROL = None

    def test_polarization_items_use_the_H01_divisor(self):
        # dropping e_4 from T_6 changes J, hence H; every item that uses H
        # must notice, not only H01 (review finding 1)
        orig = check.total_transform

        def broken(a):
            d = dict(orig(a))
            if a == 6:
                d.pop(("e", 4))
            return d
        check.CONTROL = None
        check.total_transform = broken
        try:
            check.VERDICT.clear()
            for run in check.ITEMS:
                run()
            failing = {k for k, v in check.VERDICT.items() if v == "fails"}
        finally:
            check.total_transform = orig
            check.VERDICT.clear()
            check.NOTES.clear()
            check.VALUES.clear()
        self.assertTrue({"H01", "H04", "P01", "P02", "A03", "A05"} <= failing,
                        failing)


if __name__ == "__main__":
    unittest.main()

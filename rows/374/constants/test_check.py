"""Unit tests for check.py (row 374).  Run from the packet directory:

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

Q = sp.Rational
HERE = pathlib.Path(__file__).resolve().parent


def run_main(argv):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        status = check.main(argv)
    return status, buf.getvalue()


class Helpers(unittest.TestCase):
    def setUp(self):
        check.CONTROL = None
        check.B_ = check.b_of(check.a)

    def test_fmt(self):
        self.assertEqual(check.fmt(Q(-11, 9)), "-11/9")
        self.assertEqual(check.fmt(Q(66, 2)), "33")
        self.assertEqual(check.fmt(0), "0")

    def test_coeffs_ascending(self):
        a = check.a
        self.assertEqual(check.coeffs(a / 4 + a ** 3 / 4), "0 1/4 0 1/4")

    def test_surd(self):
        self.assertEqual(check.surd(Q(5, 2) + sp.sqrt(6), 6), "5/2 1")
        self.assertEqual(check.surd(3 - 2 * sp.sqrt(2), 2), "3 -2")
        with self.assertRaises(check.CheckFailure):
            check.surd(1 + sp.sqrt(3), 2)

    def test_affine_domain_check(self):
        a = check.a
        self.assertTrue(check.on_domain_nonneg_linear(1 - 3 * a / 2))
        self.assertFalse(check.on_domain_nonneg_linear(a - Q(1, 4)))
        with self.assertRaises(check.CheckFailure):
            check.on_domain_nonneg_linear(a ** 2)

    def test_max_of_affine(self):
        self.assertEqual(check.max_of_affine([(1, 0), (0, Q(1, 3))], Q(1, 4)), 1)
        self.assertEqual(check.max_of_affine([(1, 0), (0, Q(1, 3))], Q(1, 2)), 0)

    def test_piecewise_integral_simple(self):
        # int_0^1 (max(x, c2) - max(x, c1))^2 with c1 = 1/4, c2 = 1/2:
        # (1/4)^2 * 1/4 + int_{1/4}^{1/2} (1/2 - x)^2 = 1/64 + 1/192
        x = check.x
        pieces = [[(1, sp.Integer(0)), (0, Q(1, 4))],
                  [(1, sp.Integer(0)), (0, Q(1, 2))]]
        val = check.piecewise_integral(
            pieces, lambda ex: (ex[1] - ex[0]) ** 2, sp.Integer(0),
            sp.Integer(1), [Q(1, 4), Q(1, 2)], [{}])
        self.assertEqual(val, Q(1, 64) + Q(1, 192))
        _ = x

    def test_piecewise_rejects_misordered_breaks(self):
        pieces = [[(1, sp.Integer(0)), (0, Q(1, 4))]]
        with self.assertRaises(check.CheckFailure):
            check.piecewise_integral(pieces, lambda ex: ex[0], sp.Integer(0),
                                     sp.Integer(1), [Q(1, 2), Q(1, 4)], [{}])

    def test_map_and_potential_closed_forms(self):
        a = check.a
        self.assertEqual(sp.expand(check.map_sq_direct()),
                         sp.expand(a * (1 + a ** 2) / 4))
        self.assertEqual(sp.expand(check.cond_f_sq(1)),
                         sp.expand(a * (a * check.t / 2) ** 2
                                   + (a * check.t / 2) ** 3 / 3))

    def test_cube_cells_partition(self):
        m, _ = check.cube_cells(0, 0, Q(1, 5))
        self.assertEqual(sum(m.values()), 1)
        self.assertEqual(m["C"], Q(1, 5))

    def test_target_laws(self):
        mu, nu = check.target_laws()
        a = check.a
        self.assertEqual([sp.expand(m) for m, _ in mu],
                         [(1 - a) / 2, (1 - a) / 2, a])
        self.assertEqual(nu[2][1], sp.Matrix([0, a / 2]))
        self.assertTrue(all(y[1] == 0 for _, y in mu))

    def test_slice_symbol_is_real_not_positive(self):
        self.assertTrue(check.t.is_real)
        self.assertIsNone(check.t.is_positive)

    def test_cstar_cube(self):
        self.assertEqual(check.surd(sp.expand(check.cstar_sq(check.d)
                                              / check.d ** 2), 2), "1970 216")


class Ledger(unittest.TestCase):
    def test_ledger_ids_and_fragments(self):
        ledger = json.loads((HERE / "identities.json").read_text())
        self.assertEqual([e["id"] for e in ledger["checked"]], list(check.ORDER))
        self.assertTrue(all(e["result"] == "holds" for e in ledger["checked"]))
        self.assertEqual(check.source_fragments(), [])
        self.assertGreaterEqual(len(ledger["not_checked"]), 5)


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
        check.CONTROL = None


if __name__ == "__main__":
    unittest.main()

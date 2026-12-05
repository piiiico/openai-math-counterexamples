"""Unit tests for check.py (row 347).  Run from the packet directory:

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
m = check.m


def run_main(argv):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        status = check.main(argv)
    return status, buf.getvalue()


class Helpers(unittest.TestCase):
    def setUp(self):
        check.CONTROL = None
        check.WORLD.clear()

    def test_fmt(self):
        self.assertEqual(check.fmt(sp.Rational(-10, 4)), "-5/2")
        self.assertEqual(check.fmt(7), "7")

    def test_affine_and_per_m(self):
        self.assertEqual(check.affine(80 + 1968 * m), (80, 1968))
        self.assertEqual(check.per_m(16 * m), 16)
        with self.assertRaises(check.CheckFailure):
            check.affine(m ** 2)
        with self.assertRaises(check.CheckFailure):
            check.affine(m / 2)
        with self.assertRaises(check.CheckFailure):
            check.per_m(1 + m)

    def test_invariant_factors(self):
        self.assertEqual(check.invariant_factors([[-1, -1], [1, -2]]), [1, 3])
        self.assertEqual(check.invariant_factors([[2, 4], [6, 8]]), [2, 4])
        self.assertEqual(check.invariant_factors([[0, 0]]), [])

    def test_diag_invariant_factors(self):
        self.assertEqual(check.diag_invariant_factors([2, 3, 2]), [2, 6])
        self.assertEqual(check.diag_invariant_factors([3, 3, 2, 2, 2]),
                         [2, 6, 6])
        self.assertEqual(check.diag_invariant_factors([4, 6]), [2, 12])
        self.assertEqual(check.diag_invariant_factors([]), [])
        with self.assertRaises(check.CheckFailure):
            check.diag_invariant_factors([2, 0])

    def test_prime_factors(self):
        self.assertEqual(check.prime_factors(12), [2, 3])
        self.assertEqual(check.prime_factors(97), [97])

    def test_dominating(self):
        self.assertEqual(check.dominating([96 * m, 128 * m]), 128 * m)
        with self.assertRaises(check.CheckFailure):
            check.dominating([1 + m, 3 - m + 2 * m - m])  # crossing forms

    def test_kunneth_tor_terms(self):
        # Moore spaces M(Z/2, 1) x M(Z/2, 1): Tor(Z/2, Z/2) lands in degree 3
        moore = {0: (1, {}), 1: (0, {2: 1})}
        prod, tor = check.kunneth(moore, moore)
        self.assertEqual(tor, {3: {2: 1}})
        self.assertEqual(prod[2], (0, {2: 1}))
        self.assertEqual(prod[1], (0, {2: 2}))
        _, tor_free = check.kunneth(moore, check.cp(1))
        self.assertEqual(tor_free, {})

    def test_blowup_shifts(self):
        g = check.blowup(check.cp(2), 2, [(check.point(), 0, 1)])
        self.assertEqual([g.get(k, (0, {}))[0] for k in range(5)],
                         [1, 0, 2, 0, 1])
        self.assertEqual(list(check.shift_range(5)), [1, 2, 3, 4])

    def test_surface_torsion(self):
        self.assertEqual(check.surface_torsion(2), {2: 2})
        self.assertEqual(check.surface_torsion(3), {3: 1})

    def test_generator_counts_agree(self):
        tors = {2: 14 * m, 3: 9 * m}
        self.assertEqual(check.gen_sym(tors), 14 * m)
        for mv in (1, 3):
            self.assertEqual(check.gen_explicit({2: 14 * mv, 3: 9 * mv}),
                             14 * mv)

    def test_surface_chain_complex(self):
        for p, facs in ((2, [2, 2]), (3, [3])):
            dims, bds = check.surface_chain_complex(p)
            self.assertEqual(dims, [1, 4, 6, 4, 1])
            hom, _ = check.chain_homology(dims, bds)
            self.assertEqual(hom, [(1, []), (2, facs), (2, facs), (2, []),
                                   (1, [])])

    def test_chart_weights(self):
        self.assertEqual(check.chart_weight("0"), 1)
        self.assertEqual(check.chart_weight("inf"), -1)
        self.assertEqual(check.half_turn_fixed_points(), ["0", "inf"])

    def test_world_profiles(self):
        W = check.world()
        self.assertEqual(check.profile(W["X"], 1, 3), [1, 3, 4, 4, 3, 1])
        self.assertEqual(check.profile(W["M"], 2, gen=check.gen_sym),
                         [2, 14, 23, 31, 31, 23, 14, 2])
        self.assertEqual(sp.expand(check.lam(W["M"]) - 4 * check.lam(W["C"])),
                         16 * m)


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


if __name__ == "__main__":
    unittest.main()

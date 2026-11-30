"""Unit tests for check.py (family 118).  Run from the packet directory:

    uv run --no-project --python 3.13 --with-requirements requirements.txt \
        python -m unittest -q test_check

The full run (main without a control) is exercised once, in FullRun; the
item-level tests call single items so the suite stays fast.
"""

import contextlib
import io
import json
import unittest
from fractions import Fraction as Fr

import sympy as sp

import check


def run_main(argv):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        status = check.main(argv)
    return status, buf.getvalue()


def run_item(ident, control=None):
    check.CONTROL = control
    check.VALUES.clear()
    try:
        out = check.ITEMS[ident]()
        return out if out else "holds"
    except check.CheckFailure:
        return "fails"
    finally:
        check.CONTROL = None


class Certificates(unittest.TestCase):
    def test_nonneg_poly(self):
        x, y = sp.symbols("x y")
        self.assertTrue(check.nonneg_poly(x * y - 1, {x: 1, y: 1}))
        self.assertFalse(check.nonneg_poly(x * y - 1, {x: 1, y: 1}, strict=True))
        self.assertTrue(check.nonneg_poly(x * y, {x: 1, y: 1}, strict=True))
        self.assertFalse(check.nonneg_poly(x - 2, {x: 1}))
        # a sufficient certificate only: (x-2)^2 >= 0 is not certified at lo=0
        self.assertFalse(check.nonneg_poly((x - 2) ** 2, {x: 0}))

    def test_positive_rational(self):
        x = sp.Symbol("x")
        self.assertTrue(check.positive_rational(1 / (x + 1), {x: 0}))
        self.assertTrue(check.positive_rational(-1 / (-x - 1), {x: 0}))
        self.assertFalse(check.positive_rational((x - 1) / (x + 1), {x: 0}))

    def test_positive_rational_keeps_excluded_points(self):
        # AI review reproducer: (x^2 + x)/x is undefined at x = 0
        x = sp.Symbol("x")
        self.assertFalse(check.positive_rational((x ** 2 + x) / x, {x: 0}))
        self.assertTrue(check.positive_rational((x ** 2 + x) / x, {x: 1}))

    def test_nonneg_poly_rejects_free_symbols(self):
        x, g = sp.symbols("x g")
        self.assertFalse(check.nonneg_poly(g * x, {x: 1}))

    def test_fr(self):
        self.assertEqual(check.fr(Fr(6, 4)), "3/2")
        self.assertEqual(check.fr(960), "960")


class Encoding(unittest.TestCase):
    def test_coefficients_match_printed_equations(self):
        # Tm: role X, then N_Tp+N_Tm-N_FT (1), Zanc eq (0), U eq (0),
        # DM eq (0), N_Tm - N_Um (1)
        self.assertEqual(check.delta("Tm"), [4, -1, -1, -1, -1, 1, 0, 0, 0, 1])
        self.assertEqual(check.delta("FT"), [-1, -1, -1, -1, 4, -1, -1, -1, -1, 0])
        self.assertEqual(check.delta("Um"), [-1, -1, 4, -1, -1, 0, 0, 1, 0, -1])

    def test_multiset_count(self):
        self.assertEqual(sum(1 for _ in check.five_multisets()), 6188)

    def test_tables_zero(self):
        for t in check.TABLE:
            self.assertEqual(sum(check.primary(s) for s in t), 0)

    def test_non_table_nonzero(self):
        bad = ("Tp", "Zanc", "Um", "DM", "FT")   # Tp with Um violates eq. 10
        self.assertNotEqual(sum(check.primary(s) for s in bad), 0)

    def test_drop_equation_control_admits_extra_patterns(self):
        check.CONTROL = "drop-Tm-Um-equation"
        try:
            bad = ("Tp", "Zanc", "Um", "DM", "FT")
            self.assertEqual(sum(check.primary(s) for s in bad), 0)
        finally:
            check.CONTROL = None


class Items(unittest.TestCase):
    def test_cheap_items_hold(self):
        for ident in ("G01", "G02", "G03", "G04", "G05", "E01", "E05", "E06",
                      "E07", "E09", "N01", "L01", "F01", "F02", "F03", "T01",
                      "T02", "T05", "S01", "S02", "S03", "S04", "S05", "S06",
                      "S07", "K01", "K02", "K03"):
            with self.subTest(ident=ident):
                self.assertEqual(run_item(ident), "holds")

    def test_row_item_is_corrected(self):
        self.assertEqual(run_item("X01"), "corrected")
        self.assertEqual(run_item("X01", "row-threshold-72K"), "holds")

    def test_controls_hit_their_items(self):
        hits = {"drop-Tm-Um-equation": ("E04",),
                "row-threshold-72K": ("G03", "S07", "K02"),
                "K-without-c-plus-one": ("G02", "L01"),
                "mu-scale-ten": ("E06", "E07", "N01"),
                "R-factor-one": ("S04", "K02")}
        for control, idents in hits.items():
            for ident in idents:
                with self.subTest(control=control, ident=ident):
                    self.assertEqual(run_item(ident, control), "fails")

    def test_threshold_values(self):
        self.assertEqual(check.d_threshold(1, Fr(1, 8)), 960)
        self.assertEqual(check.d_threshold(1, Fr(5, 3)), 72)
        self.assertEqual(check.d_threshold(1, Fr(2)), 72)

    def test_tree_d1(self):
        parent, depth, colour, quota, L = check.build_tree(1)
        self.assertEqual((parent, depth, colour, quota, L),
                         ([-1, 0, 0], [0, 1, 1], [0, 1, 2], {1: 1}, 1))

    def test_min_vertex_cover(self):
        self.assertEqual(check.min_vertex_cover(4, check.GRAPHS["K4"][1]), 3)
        self.assertEqual(check.min_vertex_cover(3, [(1, 2), (2, 3)]), 1)


class Geometry(unittest.TestCase):
    def test_wrong_child_spacing_is_rejected(self):
        # AI review reproducer: spacing 5j instead of 4j must fail G09
        saved = check.embed

        def embed5(children, root_left, lam):
            cells = {(): (Fr(root_left), Fr(root_left + 1))}
            stack = [()]
            while stack:
                v = stack.pop()
                a = cells[v][0]
                ell = len(v) + 1
                for j, c in enumerate(children[v], start=1):
                    cells[c] = (a + 5 * j * lam[ell], a + (5 * j + 1) * lam[ell])
                    stack.append(c)
            return cells

        check.embed = embed5
        try:
            self.assertEqual(run_item("G09"), "fails")
        finally:
            check.embed = saved


class Ledger(unittest.TestCase):
    def test_ledger_matches_order(self):
        with open("identities.json") as fh:
            led = json.load(fh)
        ids = [x["id"] for x in led["checked"]]
        self.assertEqual(ids, check.ORDER)
        for x in led["checked"]:
            self.assertEqual(x["result"], check.EXPECTED[x["id"]])
        self.assertTrue(all(x["result"] == "not-checked" for x in led["not_checked"]))


class FullRun(unittest.TestCase):
    def test_main_holds_and_matches_pin(self):
        status, out = run_main([])
        self.assertEqual(status, 0)
        self.assertIn(f"summary_sha256 = {check.PINNED_SUMMARY_SHA256}", out)
        self.assertTrue(out.rstrip().endswith("RESULT: holds"))


if __name__ == "__main__":
    unittest.main()

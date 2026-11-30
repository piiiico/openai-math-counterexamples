"""Tests for check.py (family 132 parameter substitution).

Run from this directory:  python3 -m unittest discover -s . -p 'test_*.py'
"""

from __future__ import annotations

import contextlib
import hashlib
import io
import json
import subprocess
import sys
import unittest
from unittest import mock
from fractions import Fraction
from pathlib import Path

import check

HERE = Path(__file__).resolve().parent


def quiet_run(control: str | None) -> tuple[int, str]:
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        status = check.run(control)
    return status, buf.getvalue()


class TestParameters(unittest.TestCase):
    def test_height_is_ceil_log2_k(self) -> None:
        for M in range(1, 3000):
            k = 2 * M * M + 1
            h = 0
            while 2 ** h < k:
                h += 1
            self.assertEqual(check.height(M), h, M)

    def test_ceil_sqrt(self) -> None:
        for n in range(1, 5000):
            c = check.ceil_sqrt(n)
            self.assertTrue((c - 1) ** 2 < n <= c * c, n)

    def test_known_values(self) -> None:
        self.assertEqual((check.height(81), check.height(90), check.height(91)), (14, 14, 15))
        self.assertEqual((check.height(289), check.ceil_sqrt(289)), (18, 17))
        self.assertEqual((check.height(290), check.ceil_sqrt(290)), (18, 18))
        self.assertEqual(check.height(729), 21)

    def test_dyadic_bound_on_h(self) -> None:
        # the first step of Lemmas 1 and 2: 2^m <= M < 2^(m+1) gives h <= 2m + 3
        for M in range(1, 1 << 14):
            m = M.bit_length() - 1
            self.assertLessEqual(check.height(M), 2 * m + 3)

    def test_step_polynomials(self) -> None:
        dt, dr = check.dyadic(7, 5, 2), check.dyadic(9, 2, 0)
        for m in range(0, 200):
            val_t = sum(c * m ** i for i, c in enumerate(dt["step_poly"]))
            val_r = sum(c * m ** i for i, c in enumerate(dr["step_poly"]))
            self.assertEqual(val_t, 2 * (2 * m + 5) ** 2 - (2 * m + 7) ** 2)
            self.assertEqual(val_r, 2 * (2 * m + 2) ** 2 - (2 * m + 4) ** 2)
            self.assertGreaterEqual(val_t, 0)
            if m >= 2:
                self.assertGreaterEqual(val_r, 0)

    def test_lemma1_and_lemma2_beyond_scan(self) -> None:
        # the dyadic proofs cover every M; spot-check far beyond the scan
        for M in (65537, 10 ** 6 + 3, 9 ** 8, 9 ** 10, 9 ** 13 + 1):
            h = check.height(M)
            self.assertLessEqual((h + 2) ** 2, 4 * M)
            self.assertLessEqual(h, check.ceil_sqrt(M))


class TestComparison(unittest.TestCase):
    def test_closed_form_bound(self) -> None:
        # U_l / L <= 1 + eps(3/2 (3^l - 1) - l) < 2 for eps = 2/3^(d+1), l <= d
        for d in range(1, 15):
            eps = Fraction(2, 3 ** (d + 1))
            for ell in range(d + 1):
                self.assertLess(eps * (Fraction(3, 2) * (3 ** ell - 1) - ell), 1)

    def test_eps_3_pow_d_breaks_at_d2(self) -> None:
        self.assertTrue(check.comparison_row(1, Fraction(2, 3))[3])
        self.assertFalse(check.comparison_row(2, Fraction(2, 9))[3])


class TestInstances(unittest.TestCase):
    def test_smallest_instance(self) -> None:
        inst = check.instance(1, 81, check.Rules())
        self.assertEqual((inst["k"], inst["h"], inst["t"], inst["r"], inst["r_manuscript"]),
                         (13123, 14, 16, 14, 9))
        self.assertFalse(inst["manuscript_r_ok"])
        self.assertEqual(inst["n"], 3 * 81 ** 2 * 13123 * 14)
        self.assertEqual(inst["n"], 3616200126)
        self.assertEqual((inst["S_d0"], inst["S_d1"], inst["s_bound"]), (291, 23085, 23571))
        self.assertEqual(inst["bs_bound"], 86100003)
        self.assertTrue(inst["profile_ok"])

    def test_corollary_seed(self) -> None:
        inst = check.instance(9, 9 ** 10, check.Rules())
        self.assertEqual((inst["h"], inst["t"], inst["r"]), (65, 67, 59049))
        self.assertTrue(inst["manuscript_r_ok"])
        self.assertEqual(Fraction(inst["theorem_ratio"]), Fraction(128, 121))
        self.assertGreater(Fraction(inst["ratio_lower"]), 1)

    def test_recurrence_ratio_crosses_one_at_d7(self) -> None:
        ratios = {d: Fraction(check.instance(d, 9 ** (d + 1), check.Rules())["ratio_lower"])
                  for d in (6, 7)}
        self.assertLess(ratios[6], 1)
        self.assertGreater(ratios[7], 1)


class TestSharpness(unittest.TestCase):
    def test_witness_is_bad(self) -> None:
        self.assertTrue(check.is_bad(check.CYCLIC5_WITNESS, 51, 25))

    def test_non_bad_set_detected(self) -> None:
        # in the cyclic M = 5 tournament vertex 2 receives 1 -> 2 (label 1) and 33 -> 2 (label 6)
        self.assertFalse(check.is_bad((1, 2, 33), 51, 25))
        self.assertTrue(check.is_bad((1, 33), 51, 25))


class TestEvaluator(unittest.TestCase):
    def setUp(self) -> None:
        self.con = check.Construction(1, 3, 5)

    def test_requires_label_range(self) -> None:
        with self.assertRaises(ValueError):
            check.Construction(1, 81, 9)

    def test_partial_block_does_not_flip(self) -> None:
        block = sorted(self.con.f_block(0, (0, 1)))
        self.assertEqual(self.con.f(frozenset(block)), 1)
        self.assertEqual(self.con.f(frozenset(block[1:])), 0)

    def test_gate_child_kills_clause(self) -> None:
        # hand-derived: 1 -> 5 in the cyclic tournament, a(1, 5) = bit_length(4) = 3
        self.assertEqual(check.gate_probe(self.con, 5, 3), 0)
        for pos in (1, 2, 4, 5):
            self.assertEqual(check.gate_probe(self.con, 5, pos), 1, pos)

    def test_constant_label_is_detected(self) -> None:
        with mock.patch.object(check.Construction, "label", staticmethod(lambda i, j: 1)):
            rep = check.Report()
            check.check_explicit(rep)
        self.assertTrue(rep.failed)

    def test_rejects_coordinates_outside_input(self) -> None:
        with self.assertRaises(ValueError):
            self.con.f(frozenset({self.con.M * self.con.N[1]}))

    def test_zero_value_used_for_empty_copies(self) -> None:
        con = check.Construction(1, 3, 5)
        con.zero[1] = (1,)  # pretend P_{1,1}(0) = 1: then f(0) must be 1
        self.assertEqual(con.f(frozenset()), 1)

    def test_level0_predicates(self) -> None:
        con = self.con  # L = 3, d = 1, H_0 = 2: P_{0,1} = [D <= 1], P_{0,2} = [D <= 0]
        z1 = frozenset(range(3))
        self.assertEqual(con.values(0, z1), (1, 1))
        self.assertEqual(con.values(0, frozenset({0, 1})), (1, 0))
        self.assertEqual(con.values(0, frozenset({0})), (0, 0))


    def test_values_at_zero_input(self) -> None:
        con = check.Construction(2, 3, 5)
        for ell in range(3):
            self.assertEqual(con.values(ell, frozenset()), (0,) * con.H(ell))

    def test_empty_children_accepting_level0(self) -> None:
        # if empty children satisfied both level-0 predicates, every target would hold
        # but every gate would fail, so no clause holds
        con = check.Construction(1, 3, 5)
        con.zero[0] = (1, 1)
        self.assertEqual(con.values(1, frozenset({0})), (0,))


class TestMain(unittest.TestCase):
    def test_interface_markdown_and_summary_json(self) -> None:
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            self.assertEqual(check.main(["--interface-markdown"]), 0)
            self.assertEqual(check.main(["--summary-json"]), 0)
        lines = buf.getvalue().splitlines()
        self.assertEqual(hashlib.sha256(lines[-1].encode()).hexdigest(), check.EXPECTED_SUMMARY_SHA256)
        self.assertEqual(len([x for x in lines if x.startswith("| ") and x[2].isdigit()]),
                         len(check.INTERFACE))

    def test_main_control(self) -> None:
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(check.main(["--negative-control", "r-manuscript"]), 1)

    def test_short_formats(self) -> None:
        self.assertEqual(check.short(10 ** 13), "<14-digit integer>")
        self.assertEqual(check.short_frac("10000000/1"), "<8-digit integer part>")
        self.assertEqual(check.short_frac("13123/84681"), "0.1549")


class TestRun(unittest.TestCase):
    def test_holds(self) -> None:
        status, out = quiet_run(None)
        self.assertEqual(status, 0)
        self.assertIn("RESULT: holds", out)
        self.assertNotIn("[FAIL]", out)

    def test_controls_fail(self) -> None:
        for control in check.CONTROLS:
            status, out = quiet_run(control)
            self.assertEqual(status, 1, control)
            self.assertIn("RESULT: fails", out, control)

    def test_controls_fail_under_O(self) -> None:
        for control in ("t-16", "anchor-shift"):
            proc = subprocess.run([sys.executable, "-O", "check.py", "--negative-control", control],
                                  cwd=HERE, capture_output=True, text=True)
            self.assertEqual(proc.returncode, 1, control)

    def test_t_rule_label_follows_control(self) -> None:
        self.assertEqual(check.build_summary(check.Rules("t-16"))["t_rule"], "16")
        self.assertEqual(check.build_summary(check.Rules("t-h-plus-1"))["t_rule"], "h+1")

    def test_summary_hash_pinned(self) -> None:
        blob = json.dumps(check.build_summary(check.Rules()), sort_keys=True, separators=(",", ":"))
        self.assertEqual(hashlib.sha256(blob.encode()).hexdigest(), check.EXPECTED_SUMMARY_SHA256)

    def test_output_file(self) -> None:
        _status, out = quiet_run(None)
        self.assertEqual(out, (HERE / "output.txt").read_text())

    def test_readme_table_is_generated(self) -> None:
        self.assertIn(check.interface_markdown(), (HERE / "README.md").read_text())


if __name__ == "__main__":
    unittest.main()

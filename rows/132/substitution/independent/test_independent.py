"""Tests for the independent family 132 parameter-substitution checker.

Run from this directory under both interpreters' modes:
    python3 -m unittest discover -s . -p 'test_*.py'
    python3 -O -m unittest discover -s . -p 'test_*.py'
"""

import hashlib
import json
import os
import subprocess
import sys
import unittest
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, "independent_check.py")
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import independent_check as ic  # noqa: E402


def run_script(args=(), optimize=False):
    cmd = [sys.executable]
    if optimize:
        cmd.append("-O")
    cmd.append(SCRIPT)
    cmd.extend(args)
    return subprocess.run(cmd, cwd=HERE, capture_output=True, text=True,
                          check=False)


def parse_stdout(stdout):
    lines = stdout.splitlines()
    prefix = "summary = "
    hash_prefix = "sha256(summary) = "
    if len(lines) != 3:
        raise ValueError("expected three stdout lines, got %d" % len(lines))
    if not lines[0].startswith(prefix) or not lines[1].startswith(hash_prefix):
        raise ValueError("unexpected stdout layout")
    return lines[0][len(prefix):], lines[1][len(hash_prefix):], lines[2]


class KnownValues(unittest.TestCase):
    def test_spec_values(self):
        self.assertEqual(ic.h_of(81), 14)
        self.assertEqual(ic.ceil_sqrt(81), 9)
        self.assertEqual(ic.ceil_sqrt(82), 10)
        self.assertEqual(ic.h_of(729), 21)

    def test_ceil_sqrt_definition(self):
        for m in range(0, 3000):
            c = ic.ceil_sqrt(m)
            self.assertGreaterEqual(c * c, m)
            if c > 0:
                self.assertLess((c - 1) * (c - 1), m)
        big = 9 ** 11
        self.assertEqual(ic.ceil_sqrt(big), 3 ** 11)
        self.assertEqual(ic.ceil_sqrt(big + 1), 3 ** 11 + 1)

    def test_ceil_log2_definition(self):
        for k in range(0, 5000):
            h = ic.ceil_log2(k)
            self.assertGreaterEqual(2 ** h, k)
            if h > 0:
                self.assertLess(2 ** (h - 1), k)
        self.assertEqual(ic.ceil_log2(2 ** 70), 70)
        self.assertEqual(ic.ceil_log2(2 ** 70 + 1), 71)

    def test_pow_int(self):
        for base in (0, 1, 2, 3, 9, -5):
            for e in range(0, 12):
                self.assertEqual(ic.pow_int(base, e), base ** e)
        with self.assertRaises(ValueError):
            ic.pow_int(2, -1)

    def test_fraction_format_keeps_denominator(self):
        self.assertEqual(ic.fmt_fraction(Fraction(3)), "3/1")
        self.assertEqual(ic.fmt_fraction(Fraction(6, 4)), "3/2")

    def test_step_polynomials_by_hand(self):
        # 2(2m+5)^2 - (2m+7)^2 = 4m^2 + 12m + 1
        self.assertEqual(ic.step_poly(5, 7), [1, 12, 4])
        # 2(2m+2)^2 - (2m+4)^2 = 4m^2 - 8
        self.assertEqual(ic.step_poly(2, 4), [-8, 0, 4])

    def test_matrix_power_matches_iteration(self):
        for d in (1, 5, 30):
            row, problems = ic.comparison_row(d, None)
            self.assertEqual(problems, [])
            self.assertTrue(row[3])
        self.assertEqual(ic.comparison_row(1, None)[0][1:3], ["11/9", "2/9"])

    def test_first_instance_by_hand(self):
        record, problems = ic.instance(1, 81, None)
        self.assertEqual(problems, [])
        self.assertEqual(record["k"], 13123)
        self.assertEqual(record["t"], 16)
        self.assertEqual(record["r"], 14)
        self.assertFalse(record["manuscript_r_ok"])
        # S_{1,0} = t L + L M and S_{1,1} = M^2 L + r L M
        self.assertEqual(record["S_d0"], 16 * 3 + 3 * 81)
        self.assertEqual(record["S_d1"], 81 * 81 * 3 + 14 * 3 * 81)

    def test_summary_keys(self):
        summary, problems = ic.build_summary(None)
        self.assertEqual(problems, [])
        self.assertEqual(set(summary), {
            "t_rule", "scan_limit", "t_sq_gt_4M_max",
            "label_range_exceptions", "widened_r_failures", "dyadic_t",
            "dyadic_r", "comparison", "instances"})
        self.assertEqual(summary["t_rule"], "h+2")
        self.assertEqual(summary["scan_limit"], 65536)
        self.assertEqual(len(summary["comparison"]), 30)
        self.assertEqual([(i["d"], i["M"]) for i in summary["instances"]],
                         [(1, 81)] + [(d, 9 ** (d + 1)) for d in range(2, 11)])


class CommandLine(unittest.TestCase):
    def test_hash_stable_and_holds(self):
        first = run_script()
        second = run_script()
        optimized = run_script(optimize=True)
        for proc in (first, second, optimized):
            self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertEqual(first.stdout, second.stdout)
        self.assertEqual(first.stdout, optimized.stdout)
        text, digest, result = parse_stdout(first.stdout)
        self.assertEqual(result, "RESULT: holds")
        self.assertEqual(hashlib.sha256(text.encode("utf-8")).hexdigest(),
                         digest)
        self.assertEqual(
            text, json.dumps(json.loads(text), sort_keys=True,
                             separators=(",", ":")))

    def test_negative_controls_fail(self):
        for control in ic.CONTROLS:
            for optimize in (False, True):
                with self.subTest(control=control, optimize=optimize):
                    proc = run_script(["--negative-control", control],
                                      optimize=optimize)
                    self.assertEqual(proc.returncode, 1)
                    _, _, result = parse_stdout(proc.stdout)
                    self.assertEqual(result, "RESULT: fails")


if __name__ == "__main__":
    unittest.main()

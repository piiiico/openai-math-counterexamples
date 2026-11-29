"""Unit and integration tests for check.py (standard library unittest)."""

import contextlib
import io
import json
import os
import tempfile
import unittest

import check

HERE = os.path.dirname(os.path.abspath(__file__))


def load(m):
    return check.load_rows(os.path.join(HERE, "transversals", f"m{m}.json"))


class RequestedSet(unittest.TestCase):
    def test_counts(self):
        for m in range(2, 9):
            self.assertEqual(len(check.requested(m)), (2 * m + 1) ** 3 - 27)

    def test_lexicographic_and_excludes_lattice(self):
        req = check.requested(3)
        self.assertEqual(req, sorted(req))
        self.assertNotIn((3, 0, -3), req)
        self.assertIn((3, 3, 1), req)
        self.assertNotIn((0, 0, 0), req)


class Decoding(unittest.TestCase):
    def test_decode_matches_lean_representative(self):
        m = 4
        rows = ["222" * m] * (m * m)
        rows[1] = "234" + rows[1][3:]          # residue (0,1,0): omega = (2,3,4)
        points = check.decode(m, rows)
        self.assertEqual(points[check.index_of(m, (0, 1, 0))], (0, 1 + 4, 0 + 8))
        self.assertEqual(points[0], (0, 0, 0))

    def test_files_are_well_formed(self):
        for m in check.FILE_TRANSVERSALS:
            got_m, rows = load(m)
            self.assertEqual(got_m, m)
            self.assertEqual(len(rows), m * m)

    def test_strict_format(self):
        bad = [
            {"schema": "other", "m": 4, "omega_rows": []},
            {"schema": check.SCHEMA, "m": 1, "omega_rows": []},
            {"schema": check.SCHEMA, "m": True, "omega_rows": []},
            {"schema": check.SCHEMA, "m": 2, "omega_rows": ["222222"] * 3},
            {"schema": check.SCHEMA, "m": 2, "omega_rows": ["22222"] * 4},
            {"schema": check.SCHEMA, "m": 2, "omega_rows": ["222225"] * 4},
            [],
        ]
        duplicate = ('{"schema": "%s", "m": 2, "omega_rows": ["2"], '
                     '"omega_rows": ["222222", "222222", "222222", "222222"]}' % check.SCHEMA)
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "bad.json")
            for data in bad:
                with open(path, "w") as handle:
                    json.dump(data, handle)
                with self.assertRaises(check.FormatError):
                    check.load_rows(path)
            with open(path, "w") as handle:
                handle.write(duplicate)
            with self.assertRaises(check.FormatError):
                check.load_rows(path)


class Structure(unittest.TestCase):
    def test_transversal_detects_wrong_residue(self):
        m, rows = load(4)
        points = check.decode(m, rows)
        self.assertTrue(check.is_residue_transversal(m, points))
        _, bad = check.mutate("wrong-residue", m, rows, points)
        self.assertFalse(check.is_residue_transversal(m, bad))
        self.assertFalse(check.is_residue_transversal(m, points + [(4, 4, 4)]))
        self.assertFalse(check.is_residue_transversal(m, points[:-1]))

    def test_offsets_and_lean_alphabet(self):
        m, rows = load(4)
        points = check.decode(m, rows)
        self.assertEqual(check.offsets(m, points), [0, 1])
        _, bad = check.mutate("lean-alphabet", m, rows, points)
        self.assertTrue(check.is_residue_transversal(m, bad))
        self.assertEqual(check.offsets(m, bad), [0, 1, 3])
        _, wrong = check.mutate("wrong-residue", m, rows, points)
        self.assertIsNone(check.offsets(m, wrong))


class DifferenceProperty(unittest.TestCase):
    def test_small_files_hold_both_ways(self):
        for m in (4, 5):
            _, rows = load(m)
            points = check.decode(m, rows)
            lines, uncovered = check.least_witnesses(m, points)
            self.assertEqual(uncovered, [])
            self.assertEqual(len(lines), len(check.requested(m)))
            diffs = check.difference_set(points)
            self.assertTrue(all(d in diffs for d in check.requested(m)))

    def test_witnesses_are_least(self):
        m, rows = load(4)
        points = check.decode(m, rows)
        lines, _ = check.least_witnesses(m, points)
        nonzero = check.residues(m)[1:]
        for line in lines[:60]:
            d1, d2, d3, *u = map(int, line.split())
            d = (d1, d2, d3)
            good = []
            for w in nonzero:
                v = tuple((w[i] + d[i]) % m for i in range(3))
                if v == (0, 0, 0):
                    continue
                p = points[check.index_of(m, w)]
                q = points[check.index_of(m, v)]
                if tuple(q[i] - p[i] for i in range(3)) == d:
                    good.append(w)
            self.assertEqual(tuple(u), min(good))

    def test_moved_lift_uncovers_exactly_four(self):
        m, rows = load(4)
        points = check.decode(m, rows)
        _, bad = check.mutate("moved-lift", m, rows, points)
        _, uncovered = check.least_witnesses(m, bad)
        self.assertEqual(uncovered, [(-4, 4, -2), (-2, 4, -2), (2, -4, 2), (4, -4, 2)])
        diffs = check.difference_set(bad)
        self.assertEqual([d for d in check.requested(m) if d not in diffs], uncovered)

    def test_m2_all_zero_fails(self):
        points = check.decode(2, ["222222"] * 4)
        _, uncovered = check.least_witnesses(2, points)
        self.assertTrue(uncovered)

    def test_sha_rule_small(self):
        for m in (6, 7):
            points = check.decode(m, check.sha_rule_rows(m))
            self.assertEqual(check.least_witnesses(m, points)[1], [])
        for m in (4, 5):
            points = check.decode(m, check.sha_rule_rows(m))
            self.assertTrue(check.least_witnesses(m, points)[1])

    def test_mutate_ignores_other_m(self):
        m, rows = load(5)
        points = check.decode(m, rows)
        self.assertEqual(check.mutate("moved-lift", m, rows, points), (rows, points))


class Counting(unittest.TestCase):
    def test_m2(self):
        report = check.Report()
        data = check.m2_counting(report)
        self.assertEqual(data, {"m": 2, "ordered_pairs": 42, "requested": 98,
                                "impossible": True})
        self.assertTrue(report.all_ok)

    def test_union_threshold(self):
        self.assertFalse(check.union_holds(27))
        self.assertTrue(check.union_holds(28))
        report = check.Report()
        data = check.union_bound(report)
        self.assertTrue(report.all_ok)
        self.assertEqual(data["first_m"], 28)
        self.assertTrue(data["lean_64"]["holds"])
        self.assertEqual(data["lean_64"]["k64"], 87380)
        report = check.Report()
        check.union_bound(report, claim_27=True)
        self.assertFalse(report.all_ok)

    def test_union_monotone_spot_values(self):
        for m in range(28, 60):
            self.assertTrue(check.union_holds(m))


class Driver(unittest.TestCase):
    def test_report(self):
        stream = io.StringIO()
        report = check.Report(stream)
        report.check("a", True)
        report.check("b", False)
        self.assertEqual(stream.getvalue(), "ok: a\nFAIL: b\n")
        self.assertEqual(report.failed(), ["b"])

    def test_missing_directory_fails_cleanly(self):
        with tempfile.TemporaryDirectory() as tmp:
            report, _ = check.run(stream=None, directory=tmp)
        self.assertFalse(report.all_ok)


class Integration(unittest.TestCase):
    def test_main_m2_control_fails_only_for_its_reason(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "summary.json")
            out = io.StringIO()
            with contextlib.redirect_stdout(out), contextlib.redirect_stderr(io.StringIO()):
                status = check.main(["--negative-control", "m2", "--summary-json", path])
            with open(path, "rb") as handle:
                summary = json.loads(handle.read())
        self.assertEqual(status, 1)
        lines = out.getvalue().splitlines()
        self.assertEqual([x for x in lines if x.startswith("FAIL: ")],
                         ["FAIL: negative control: the all-zero lift at m = 2 has the"
                          " difference property"])
        self.assertEqual(lines[-1], "RESULT: fails")
        self.assertEqual(summary["schema"], check.SUMMARY_SCHEMA)
        self.assertEqual([e["m"] for e in summary["transversals"]],
                         list(range(4, 28)) + [64])


if __name__ == "__main__":
    unittest.main()

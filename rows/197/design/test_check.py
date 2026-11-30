"""Unit and integration tests for check.py (run: python3 -m unittest)."""

import contextlib
import hashlib
import io
import unittest
from fractions import Fraction

import check


def failing(control=None, m=None):
    report, summary = check.run(control, stream=None, m=m)
    return report.failed(), summary


class FieldAndPlane(unittest.TestCase):
    def test_square_matches_multiplication(self):
        for a in (1, 2, 3, 0x1FFFFF, 0x155555, 0xABCDE, 1 << 20):
            self.assertEqual(check.gf_square(a), check.gf_mul(a, a))

    def test_trace_lands_in_subfield(self):
        # an element z lies in F_128 iff z^(2^7) = z
        y = 1
        for _ in range(200):
            z = check.relative_trace(y)
            w = z
            for _ in range(7):
                w = check.gf_square(w)
            self.assertEqual(w, z)
            y = check.gf_mul(y, 0x1234F)

    def test_order_of_x(self):
        self.assertEqual(check.order_of_x(), 2 ** 21 - 1)

    def test_singer_set_is_perfect(self):
        members = check.singer_set()
        r = check.difference_counts(members)
        self.assertEqual(len(members), 129)
        self.assertEqual(r[0], 129)
        self.assertEqual(set(r[1:]), {1})

    def test_perturbed_set_is_not_perfect(self):
        members = check.singer_set()
        moved = check.perturb(members)
        self.assertEqual(len(moved), 129)
        self.assertEqual(len(set(members) ^ set(moved)), 2)
        self.assertNotEqual(set(check.difference_counts(moved)[1:]), {1})

    def test_involution_is_fixed_point_free(self):
        for t in range(check.ALPHABET):
            u = check.partner(t)
            self.assertNotEqual(u, t)
            self.assertEqual(check.partner(u), t)
        self.assertEqual({check.partner(check.V + k) for k in range(7)},
                         set(range(7)))


class CountsAndBounds(unittest.TestCase):
    def test_extra_counts_integrality(self):
        for m in range(1, 200):
            a, b = check.extra_counts(m)
            self.assertEqual(a.denominator == 1 and b.denominator == 1, m % 4 == 1)

    def test_paper_demand_bound_threshold(self):
        self.assertFalse(check.paper_demand_bound_holds(9))
        self.assertTrue(check.paper_demand_bound_holds(13))

    def test_written_turn_bound(self):
        self.assertEqual(check.WRITTEN_TURN_BOUND, Fraction(8537349, 16513))

    def test_lambda_value(self):
        q, v = 128, 16513
        p = Fraction(q + 1, v)
        lam = Fraction(q, q + 1) + 7 * p * p + Fraction(21, (q + 1) ** 2)
        self.assertEqual(lam, Fraction(71589573988, 72026254783))

    def test_sturm_counts_known_roots(self):
        # (x-1)(x-2)(x-3) = x^3 - 6x^2 + 11x - 6, and a double root (x-1)^2(x-2)
        for poly, x, expected in (([1, -6, 11, -6], Fraction(3, 2), 2),
                                  ([1, -6, 11, -6], Fraction(7, 2), 0),
                                  ([1, -4, 5, -2], Fraction(1, 2), 2)):
            seq = check.sturm_sequence([Fraction(c) for c in poly])
            big = Fraction(100)
            self.assertEqual(check.sturm_sign_changes(seq, x)
                             - check.sturm_sign_changes(seq, big), expected)

    def test_h0_by_incremental_search(self):
        lam = Fraction(71589573988, 72026254783)
        c = (4 * check.ALPHABET) ** 2
        num, den = 1, 1          # lam^(h-2) at h = 2
        h = 2
        while c * num > den:
            num *= lam.numerator
            den *= lam.denominator
            h += 1
        self.assertEqual(h, 3653)


class Integration(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.failed, cls.summary = failing()

    def test_default_run_holds(self):
        self.assertEqual(self.failed, [])

    def test_pinned_hash(self):
        digest = hashlib.sha256(check.summary_bytes(self.summary)).hexdigest()
        self.assertEqual(digest, check.EXPECTED_SUMMARY_SHA256)

    def test_key_values(self):
        s = self.summary
        self.assertEqual(s["decay"]["h0"], 3653)
        self.assertEqual(s["decay"]["ratio_max"], "71589573988/72026254783")
        self.assertEqual(s["decay"]["perron_floor_1e12"], 993316764030)
        self.assertEqual(s["counts"]["least_m_paper_demand_bound"], 13)
        self.assertEqual(s["types"]["size_histogram"]["A"],
                         [[129, 211735], [133, 2933], [136, 1]])
        self.assertEqual(s["types"]["size_histogram"]["B"],
                         [[129, 195447], [133, 2709]])
        self.assertEqual(s["turns"]["error_range"]["B"][0], "-129/2")

    def test_other_admissible_m(self):
        for m in (5, 9, 17, 77):
            failed, summary = failing(m=m)
            self.assertEqual(failed, [], m)
            self.assertEqual(summary["parameters"]["m"], m)

    def test_stdout_is_deterministic(self):
        outputs = []
        for _ in range(2):
            buf = io.StringIO()
            check.run(stream=buf)
            outputs.append(buf.getvalue())
        self.assertEqual(outputs[0], outputs[1])


class NegativeControls(unittest.TestCase):
    EXPECTED = {
        "six-extras-root": [
            "label balance in A: every letter occurs |A|p = (q+1)m times",
            "129 <= |S_x| <= 136 at every vertex, sizes exactly {129, 133, 136}",
            "|S_{x_A}| is even",
            "AA: |S_x cap S_x'| odd for all ordered pairs except (x_A, x_A)",
            "AB: |S_x cap S_y| odd for all x in A, y in B",
            "both-extra turns: 2a_m+1 = np/2+1/2 in A, 2b_m = (n-v)p/2 in B",
        ],
        "m-3-mod-4": [
            "a_m and b_m are integers at m = 15",
            "type table and turn counts (skipped: prerequisites failed)",
        ],
        "f-one": [
            "row bound (Mf)(t) <= q/(q+1)+7p^2+21/(q+1)^2 < 1 = f(t), tbar ordinary;"
            " (Mf)(t) <= 6/4+(v+21)p^2 < 4 = f(t), tbar extra; all 16520 rows",
            "Mf <= lambda f with lambda = max ratio < 1",
            "lambda equals the paper's ordinary-row bound (attained)",
        ],
        "perturbed-singer": [
            "every nonzero residue mod v is a difference of D0 exactly once",
            "type table and turn counts (skipped: prerequisites failed)",
        ],
    }

    def test_each_control_fails_its_checks(self):
        for control in check.CONTROLS:
            failed, _ = failing(control)
            self.assertTrue(failed, control)
            if control in self.EXPECTED:
                self.assertEqual(failed, self.EXPECTED[control], control)

    def test_fano_lines_breaks_design_and_parity(self):
        failed, _ = failing("fano-lines")
        for name in ("each member of the extra family has 4 elements",
                     "each extra letter lies in exactly 4 members",
                     "AA: |S_x cap S_x'| odd for all ordered pairs except (x_A, x_A)",
                     "AB: |S_x cap S_y| odd for all x in A, y in B"):
            self.assertIn(name, failed)

    def test_unbalanced_table_is_rejected(self):
        # move one D_0 vertex of A from class 1 to class 0: totals and label
        # balance are unchanged, but the per-class spread is now 2 and 0
        m = 13
        parts = [sorted(set(range(7)) - set(line)) for line in check.fano_lines()]
        cls_a, cls_b, root = check.build_assignment(m, parts, check.FULL_EXTRA)
        d0 = check.mask_of(parts[0])
        del cls_a[1][d0]
        if not cls_a[1]:
            del cls_a[1]
        cls_a[0][d0] += 1
        members = check.singer_set()
        report = check.Report()
        plane = check.plane_data(members, report)
        check.types_data(m, members, parts, check.FULL_EXTRA, plane, report,
                         assignment=(cls_a, cls_b, root))
        self.assertEqual(report.failed(), [
            "each D_k has a_m (A) or b_m (B) vertices, spread over the classes"
            " with counts differing by <= 1"])

    def test_invalid_table_entry_is_rejected(self):
        m = 13
        parts = [sorted(set(range(7)) - set(line)) for line in check.fano_lines()]
        cls_a, cls_b, root = check.build_assignment(m, parts, check.FULL_EXTRA)
        cls_a[5][0] = -1           # an explicit empty part with multiplicity -1
        members = check.singer_set()
        report = check.Report()
        plane = check.plane_data(members, report)
        check.types_data(m, members, parts, check.FULL_EXTRA, plane, report,
                         assignment=(cls_a, cls_b, root))
        self.assertIn("type table entries are valid: classes in Z_v, nonempty extra"
                      " parts, positive multiplicities", report.failed())

    def test_main_exit_status(self):
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(check.main(["--negative-control", "f-one"]), 1)


if __name__ == "__main__":
    unittest.main()

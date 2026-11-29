"""Unit and integration tests for check.py (standard library only)."""

import contextlib
import io
import itertools
import json
import os
import subprocess
import sys
import unittest

import check

HERE = os.path.dirname(os.path.abspath(__file__))


class TestPolynomials(unittest.TestCase):
    def test_rabin_known_cases(self):
        self.assertFalse(check.rabin_irreducible([1, 0, 1]))      # x^2 + 1 = (x-2)(x+2)
        self.assertTrue(check.rabin_irreducible([2, 0, 1]))       # -2 is a non-square
        self.assertFalse(check.rabin_irreducible([4, 0, 0, 0, 1]))
        self.assertTrue(check.rabin_irreducible(list(check.M4)))
        self.assertFalse(check.rabin_irreducible([1]))            # degree 0
        self.assertFalse(check.rabin_irreducible([1, 2]))         # not monic

    def test_rabin_agrees_with_brute_force_degree_2_and_3(self):
        for deg in (2, 3):
            for low in itertools.product(range(5), repeat=deg):
                m = list(low) + [1]
                has_root = any(sum(c * x ** i for i, c in enumerate(m)) % 5 == 0
                               for x in range(5))
                self.assertEqual(check.rabin_irreducible(m), not has_root, m)

    def test_gcd_is_monic(self):
        self.assertEqual(check.pgcd([0, 2], [0, 3]), [0, 1])

    def test_compose_quadratic(self):
        m8 = check.compose_quadratic(list(check.M4), 4, 2)
        self.assertEqual(m8, [2, 0, 3, 0, 3, 0, 2, 0, 1])


class TestField(unittest.TestCase):
    def setUp(self):
        self.K0 = check.Field(check.M4, "k0")

    def test_inverse_and_order(self):
        F = self.K0
        for a in F.elements()[1:50]:
            self.assertEqual(F.mul(a, F.inv(a)), F.one())
        self.assertEqual(F.order(F.reduce([0, 1])), 624)
        with self.assertRaises(ZeroDivisionError):
            F.inv(F.zero())

    def test_subfield_sizes(self):
        F = self.K0
        for d, size in ((1, 5), (2, 25), (4, 625)):
            self.assertEqual(sum(1 for a in F.elements() if F.in_subfield(a, d)), size)

    def test_reduce_handles_short_and_long_input(self):
        F = self.K0
        self.assertEqual(F.reduce([7]), (2, 0, 0, 0))
        self.assertEqual(F.reduce([0, 0, 0, 0, 1]), F.neg((2, 4, 4, 0)))


class TestCurve(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.K0 = check.Field(check.M4, "k0")
        alpha = cls.K0.reduce([0, 1])
        cls.sigma = cls.K0.pow(alpha, check.SIGMA_EXPONENT)
        cls.E = check.Quartic(cls.K0, 1, cls.sigma)

    def test_sigma(self):
        self.assertEqual(self.sigma, (0, 4, 4, 4))
        self.assertEqual(self.E.fval(self.sigma), self.K0.zero())

    def test_weierstrass_model_is_x_plus_2_times_x2_minus_1(self):
        # sigma^2 = 2, so y^2 = x^3 + 2x^2 + 4x + 3 = (x + 2)(x - 1)(x + 1)
        self.assertEqual((self.E.a2, self.E.a4, self.E.a6),
                         ((2, 0, 0, 0), (4, 0, 0, 0), (3, 0, 0, 0)))

    def test_group_law_associative_and_commutative_on_sample(self):
        F, E = self.K0, self.E
        pts = []
        for s in F.elements()[:120]:
            val = E.fval(s)
            for w in F.elements():
                if F.mul(w, w) == val:
                    pts.append(E.to_w(("aff", s, w)))
                    break
        pts = [p for p in pts if p is not None][:8]
        self.assertGreaterEqual(len(pts), 5)
        for a, b, c in itertools.product(pts[:5], repeat=3):
            self.assertEqual(E.wadd(E.wadd(a, b), c), E.wadd(a, E.wadd(b, c)))
            self.assertEqual(E.wadd(a, b), E.wadd(b, a))

    def test_group_order_kills_points(self):
        E = self.E
        Q = ("aff", self.K0.reduce(list(check.Q_S)), self.K0.reduce(list(check.Q_W)))
        self.assertIsNone(E.wmul(640, E.to_w(Q)))
        self.assertEqual(E.worder(E.to_w(Q), 640), 40)
        self.assertIsNone(E.wmul(0, E.to_w(Q)))
        self.assertEqual(E.wmul(-1, E.to_w(Q)), E.wneg(E.to_w(Q)))

    def test_points_at_infinity_map_to_x_zero(self):
        E, F = self.E, self.K0
        for r in (F.one(), F.neg(F.one())):
            wp = E.to_w(("inf", r))
            self.assertEqual(wp[0], F.zero())
            self.assertEqual(E.from_w(wp), ("inf", r))

    def test_count_subfield_f5(self):
        self.assertEqual(check.count_subfield(self.K0, 1, 1)[1], 4)
        self.assertEqual(check.count_subfield(self.K0, 2, 1)[1], 2)   # twist: 2 points

    def test_frobenius_recursion(self):
        self.assertEqual(check.frobenius_traces(2, 8),
                         [2, 2, -6, -22, -14, 82, 234, 58, -1054])
        self.assertEqual(5 ** 8 + 1 + 1054, 391680)


class TestLocalRings(unittest.TestCase):
    def test_eisenstein(self):
        self.assertTrue(check.eisenstein_at_5([5, 10, 10, 5, 1]))
        self.assertTrue(check.eisenstein_at_5([5, 0, 0, 0, 1]))
        self.assertFalse(check.eisenstein_at_5([25, 0, 0, 0, 1]))
        self.assertFalse(check.eisenstein_at_5([5, 1, 0, 0, 1]))

    def test_bareiss_det(self):
        self.assertEqual(check.bareiss_det([[2, 1], [1, 3]]), 5)
        self.assertEqual(check.bareiss_det([[0, 1], [1, 0]]), -1)
        self.assertEqual(check.bareiss_det([[0, 0], [0, 1]]), 0)

    def test_trace_norm_of_constant(self):
        mod = [2, 0, 3, 0, 3, 0, 2, 0, 1]
        tr, nm = check.trace_norm([3] + [0] * 7, mod, 5 ** 6)
        self.assertEqual((tr, nm), (24, pow(3, 8, 5 ** 6)))

    def test_unit_inverse(self):
        cyc = [5, 10, 10, 5, 1]
        a = [1, 2, 2, 1]
        inv = check.zinv_unit(a, [1, 0, 0, 0], cyc, 5 ** 6, 12)
        self.assertEqual(check.zmul_mod(a, inv, cyc, 5 ** 6), [1, 0, 0, 0])


class TestRun(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rep, cls.summary, cls.blob, cls.digest, cls.info = check.run()

    def test_all_checks_pass(self):
        failed = [n for n, ok, _ in self.rep.checks if not ok]
        self.assertEqual(failed, [])

    def test_explicit_objects(self):
        s = self.summary
        self.assertEqual(s["Q"], {"s": [0, 1, 0, 0], "w": [2, 4, 0, 0]})
        self.assertEqual(s["P_X_over_Y"], [0, 1, 0, 0])
        self.assertEqual(s["P_Z_over_Y_squared"], [2, 4, 0, 0])
        self.assertEqual(s["point_counts_enumerated"],
                         {"1": 4, "2": 32, "4": 640, "8": 391680})
        self.assertEqual([o["sign"] for o in s["orbit"]], [1, -1, -1, 1])
        self.assertEqual(s["weight_a_sum"], s["origin"])
        self.assertEqual(s["weighted_sum_integer_lifts"], s["four_Q"])
        self.assertFalse(s["Q_in_5E_k_criterion"])
        self.assertEqual(s["fibre_over_Q_k0_count"], 0)
        self.assertEqual(s["fibre_over_Q_k_count"], 2)

    def test_summary_is_canonical_json(self):
        self.assertEqual(json.dumps(json.loads(self.blob), sort_keys=True,
                                    separators=(",", ":")).encode("ascii"), self.blob)

    def test_summary_keys_match_task(self):
        with open(os.path.join(HERE, "independent", "TASK.md")) as fh:
            task = fh.read()
        block = task.split("```")[1]
        top = [line.split()[0] for line in block.splitlines()
               if line and not line.startswith(" ") and line.split()]
        self.assertEqual(sorted(top), sorted(self.summary))


class TestControls(unittest.TestCase):
    def test_each_control_fails_cleanly(self):
        for control in check.CONTROLS:
            buf = io.StringIO()
            with contextlib.redirect_stdout(buf):
                status = check.main(["--negative-control", control])
            out = buf.getvalue()
            self.assertEqual(status, 1, control)
            self.assertIn("RESULT: fails", out)
            self.assertNotIn("internal error", out)

    def test_controls_fail_under_optimized_python(self):
        for control in ("weight-a", "branch-point"):
            proc = subprocess.run([sys.executable, "-O", "check.py",
                                   "--negative-control", control],
                                  cwd=HERE, capture_output=True, text=True)
            self.assertEqual(proc.returncode, 1, control)
            self.assertIn("RESULT: fails", proc.stdout)

    def test_weight_a_sum_is_zero(self):
        rep, summary, *_ = check.run("weight-a")
        self.assertEqual(summary["weighted_sum_reduced_weights"], summary["origin"])

    def test_twist_is_trivial_over_k0(self):
        # w^2 = 2 s^4 + 1 becomes isomorphic to E over k0 (2 = (alpha^39)^4),
        # so its k0 and k counts agree with E's; the F_5 and F_25 counts differ.
        K0, K, *_ = check.build_fields()
        counts = [check.count_subfield(K0, 2, d)[1] for d in (1, 2, 4)]
        counts.append(check.count_big_field(K, 2, None)[0])
        self.assertEqual(counts, [2, 20, 640, 391680])
        mu = K0.pow(K0.reduce([0, 1]), 39)
        self.assertEqual(K0.pow(mu, 4), K0.const(2))

    def test_twist_control_stops_at_q(self):
        rep, summary, *_ = check.run("twist-2s4")
        self.assertIsNone(summary)
        failed = [n for n, ok, _ in rep.checks if not ok]
        self.assertIn("Q lies on E over k0", failed)
        self.assertTrue(failed[-1].startswith("not evaluated: checks that depend on Q"))

    def test_p_over_k0_control_stops_at_p(self):
        rep, summary, *_ = check.run("p-over-k0")
        failed = [n for n, ok, _ in rep.checks if not ok]
        self.assertEqual(failed[0], "a point P over Q exists in the chosen field")
        self.assertTrue(failed[-1].startswith("not evaluated: checks that depend on P"))

    def test_branch_point_orbit_signs_hold(self):
        # At a 2-torsion Q, Q = -Q, so the orbit equalities themselves hold;
        # the control fails on divisibility and on Z(P) = 0.
        rep, *_ = check.run("branch-point")
        status = {n: ok for n, ok, _ in rep.checks}
        self.assertTrue(status["h(g_2 P) = -Q"] and status["h(g_3 P) = -Q"])
        self.assertFalse(status["Q not in 5E(k): [#E(k)/5] Q != O"])
        self.assertFalse(status["Z(P) != 0"])


if __name__ == "__main__":
    unittest.main()

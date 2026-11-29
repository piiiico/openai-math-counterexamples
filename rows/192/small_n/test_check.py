"""Unit and integration tests for check.py (standard library unittest)."""
import contextlib
import io
import itertools
import json
import random
import subprocess
import sys
import tempfile
import unittest
from fractions import Fraction
from math import comb
from pathlib import Path

import check
import make_certificate

HERE = Path(__file__).resolve().parent


def chi(S, x):
    """chi_S at a point x of {-1,1}^n given as a tuple."""
    out = 1
    for i in S:
        out *= x[i]
    return out


def points(n):
    """Points in walsh() order: bit i of the index set means x_{i+1} = -1."""
    return [tuple(1 - 2 * ((idx >> i) & 1) for i in range(n)) for idx in range(1 << n)]


def table_of(func, n):
    return [func(x) for x in points(n)]


def coefficients(table, n):
    """Fourier coefficients fhat(S) as Fractions, keyed by bitmask."""
    w = check.walsh(table)
    return {S: Fraction(w[S], 1 << n) for S in range(1 << n)}


def random_decision_tree(rng, n, depth):
    """A Boolean function computed by a random decision tree of the given depth."""
    def build(free, k):
        if k == 0 or not free:
            leaf = rng.choice((-1, 1))
            return lambda x: leaf
        i = rng.choice(free)
        rest = [j for j in free if j != i]
        lo, hi = build(rest, k - 1), build(rest, k - 1)
        return lambda x: hi(x) if x[i] == 1 else lo(x)
    return build(list(range(n)), depth)


_EXACT = None
_ALL4 = None
_ORIGINAL_EXACT = check.exact_seven_three


def all_functions_of_four():
    """(degree, L) of every truth table on four variables, by mask."""
    global _ALL4
    if _ALL4 is None:
        _ALL4 = [check.degree_and_linear([1 - 2 * ((m >> x) & 1) for x in range(16)], 4)
                 for m in range(1 << 16)]
    return _ALL4


def exact():
    global _EXACT
    if _EXACT is None:
        _EXACT = _ORIGINAL_EXACT()
    return _EXACT


C2_CONTROLS = {"wrong-top-coefficient", "bucket-key-drop"}


@contextlib.contextmanager
def cached_exact(control=None):
    """Reuse the (C2) enumeration for runs whose control does not touch it."""
    original = check.exact_seven_three
    if control not in C2_CONTROLS:
        check.exact_seven_three = lambda c=None: exact()
    try:
        yield
    finally:
        check.exact_seven_three = original


def run_quiet(control=None):
    with cached_exact(control), contextlib.redirect_stdout(io.StringIO()) as buf:
        ok, results = check.run_checks(control)
    return ok, results, buf.getvalue()


class Walsh(unittest.TestCase):
    def test_transform_twice_scales_by_size(self):
        rng = random.Random(192)
        for n in range(1, 6):
            t = [rng.choice((-1, 1)) for _ in range(1 << n)]
            self.assertEqual(check.walsh(check.walsh(t)), [(1 << n) * v for v in t])

    def test_matches_definition(self):
        rng = random.Random(1)
        n = 4
        t = [rng.choice((-1, 1)) for _ in range(16)]
        w = check.walsh(t)
        for S in range(16):
            members = [i for i in range(n) if (S >> i) & 1]
            self.assertEqual(w[S], sum(v * chi(members, x) for v, x in zip(t, points(n))))

    def test_degree_and_linear_known_functions(self):
        maj5 = table_of(lambda x: 1 if sum(x) > 0 else -1, 5)
        self.assertEqual(check.degree_and_linear(maj5, 5), (5, Fraction(15, 8)))
        parity = table_of(lambda x: chi(range(4), x), 4)
        self.assertEqual(check.degree_and_linear(parity, 4), (4, Fraction(0)))
        self.assertEqual(check.degree_and_linear([1] * 8, 3), (0, Fraction(0)))
        self.assertEqual(check.degree_and_linear(table_of(lambda x: -x[2], 3), 3),
                         (1, Fraction(-1)))


class RowConvention(unittest.TestCase):
    def test_pico_table_matches_itertools_product(self):
        rng = random.Random(7)
        for n in range(1, 5):
            mask = rng.getrandbits(1 << n)
            pts = list(itertools.product((-1, 1), repeat=n))
            want = {p: (1 if (mask >> t) & 1 else -1) for t, p in enumerate(pts)}
            got = check.pico_table(mask, n)
            for idx, x in enumerate(points(n)):
                self.assertEqual(got[idx], want[x])

    def test_dictator_masks_match_row_192_output(self):
        # rows/192/output.txt at destination 60945ff: masks 2, 10, 170, 43690 for n = 1..4
        self.assertEqual([check.dictator_mask(n) for n in range(1, 5)], [2, 10, 170, 43690])
        for n in range(1, 12):
            self.assertEqual(check.degree_and_linear(
                check.pico_table(check.dictator_mask(n), n), n), (1, Fraction(1)))


class CertificateArithmetic(unittest.TestCase):
    def test_krawtchouk_equals_elementary_symmetric_value(self):
        for n in range(1, 8):
            for x in points(n):
                w = sum(1 for v in x if v == -1)
                for k in range(n + 1):
                    direct = sum(chi(S, x) for S in itertools.combinations(range(n), k))
                    self.assertEqual(check.kraw(n, k, w), direct)

    def test_mean_abs_closed_form(self):
        for m in range(0, 6):
            value = Fraction((2 * m + 1) * comb(2 * m, m), 4 ** m)
            self.assertEqual(check.m_n(2 * m + 1), value)
            self.assertEqual(check.m_n(2 * m + 2), value)
        self.assertEqual(check.m_n(5), Fraction(15, 8))
        self.assertEqual(check.m_n(7), Fraction(35, 16))

    def test_mean_abs_residual_matches_full_cube(self):
        _, entries = check.load_certificate()
        for (n, d), (y, bound) in entries.items():
            if n > 9:
                continue
            total = Fraction(0)
            for x in points(n):
                p = sum(yk * sum(chi(S, x) for S in itertools.combinations(range(n), k))
                        for k, yk in y)
                total += abs(sum(x) - p)
            self.assertEqual(total / (1 << n), bound, (n, d))

    def test_floor_grid(self):
        self.assertEqual(check.floor_grid(Fraction(7, 4), 3), Fraction(7, 4))
        self.assertEqual(check.floor_grid(Fraction(9, 5), 3), Fraction(7, 4))
        self.assertEqual(check.floor_grid(Fraction(143, 70), 4), Fraction(2))
        self.assertEqual(check.floor_grid(Fraction(331, 144), 5), Fraction(9, 4))
        self.assertEqual(check.floor_grid(Fraction(1, 3), 2), Fraction(0))

    def test_certificate_regenerates_byte_for_byte(self):
        text = make_certificate.dumps(make_certificate.build())
        self.assertEqual(text, (HERE / "certificate.json").read_text(encoding="utf-8"))

    def test_certificates_resist_coordinate_perturbations(self):
        # Two perturbations per coordinate; this does not prove local optimality.
        # independent/ (T6) proves optimality by exhibiting attaining primal solutions.
        _, entries = check.load_certificate()
        for (n, d), (y, bound) in entries.items():
            for i in range(len(y)):
                for delta in (Fraction(1, 997), Fraction(-1, 997)):
                    moved = list(y)
                    moved[i] = (y[i][0], y[i][1] + delta)
                    self.assertGreaterEqual(check.mean_abs_residual(n, moved), bound, (n, d))

    def test_shape_rejects_wrong_k(self):
        data, entries = check.load_certificate()
        self.assertTrue(check.certificate_shape_ok(data, entries))
        y, b = entries[(7, 3)]
        bad = dict(entries)
        bad[(7, 3)] = ([(3, Fraction(1))] + y[1:], b)  # k = 3 is not above d = 3
        self.assertFalse(check.certificate_shape_ok(data, bad))
        missing = dict(entries)
        del missing[(12, 11)]
        self.assertFalse(check.certificate_shape_ok(data, missing))
        self.assertFalse(check.certificate_shape_ok(dict(data, n_max=11), entries))
        self.assertFalse(check.certificate_shape_ok(dict(data, n_max=12.0), entries))

    def test_parse_rejects_malformed_values(self):
        data, _ = check.load_certificate()

        def mutated(change):
            copy = json.loads(json.dumps(data))
            change(copy["entries"][0])
            return copy

        bad = [
            lambda e: e.update(n=3.5),
            lambda e: e.update(d=True),
            lambda e: e.update(bound=1),
            lambda e: e.update(bound="1/0"),
            lambda e: e.update(y=[[3.0, "-1"]]),
            lambda e: e.update(y=[[3]]),
            lambda e: e.pop("bound"),
        ]
        for change in bad:
            with self.assertRaises(check.CertificateError):
                check.parse_certificate(mutated(change))
        dup = json.loads(json.dumps(data))
        dup["entries"].append(dup["entries"][0])
        with self.assertRaises(check.CertificateError):
            check.parse_certificate(dup)
        for top in ([], {"entries": {}}, {"schema": data["schema"]}):
            with self.assertRaises(check.CertificateError):
                check.parse_certificate(top)

    def test_malformed_file_stops_the_run(self):
        data, _ = check.load_certificate()
        data["entries"][0]["n"] = 3.5
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "certificate.json"
            path.write_text(json.dumps(data), encoding="utf-8")
            original = check.CERTIFICATE
            check.CERTIFICATE = path
            try:
                ok, results, out = run_quiet()
            finally:
                check.CERTIFICATE = original
        self.assertFalse(ok)
        self.assertIsNone(results)
        self.assertIn("malformed", out)


class WrittenLemmas(unittest.TestCase):
    """Seeded and exhaustive checks of the written lemmas on small cases."""

    def test_granularity_on_every_function_of_three_variables(self):
        for m in range(256):
            t = [1 - 2 * ((m >> x) & 1) for x in range(8)]
            c = coefficients(t, 3)
            deg = max((bin(S).count("1") for S in c if c[S] != 0), default=0)
            if deg >= 1:
                step = Fraction(1, 2 ** (deg - 1))
                self.assertTrue(all((v / step).denominator == 1 for v in c.values()))

    def test_averaging_identity(self):
        rng = random.Random(5)
        n = 5
        for _ in range(30):
            t = [rng.choice((-1, 1)) for _ in range(1 << n)]
            _, lin = check.degree_and_linear(t, n)
            total = Fraction(0)
            for i in range(n):
                for b in (-1, 1):
                    sub = [t[idx] for idx, x in enumerate(points(n)) if x[i] == b]
                    total += check.degree_and_linear(sub, n - 1)[1] / 2
            self.assertEqual((n - 1) * lin, total)

    def test_extension_lemma_degree_condition(self):
        rng = random.Random(6)
        d43 = check.enumerate_d43()
        by_key = {}
        for w in d43:
            by_key.setdefault(tuple(w[S] for S in check.TRIPLES4), []).append(w)
        keys = sorted(by_key)
        seen = set()
        for trial in range(400):
            if trial % 2:
                members = by_key[rng.choice(keys)]
                g, h = rng.choice(members), rng.choice(members)
            else:
                g, h = rng.choice(d43), rng.choice(d43)
            same = all(g[S] == h[S] for S in check.TRIPLES4)
            # truth tables from Walsh vectors; x_5 = -1 is bit 4 of the point index
            f = [v // 16 for v in check.walsh(h)] + [v // 16 for v in check.walsh(g)]
            deg, _ = check.degree_and_linear(f, 5)
            self.assertEqual(deg <= 3, same)
            seen.add(same)
        self.assertEqual(seen, {True, False})

    def test_odd_reduction_by_brute_force(self):
        for d in (1, 3):
            best_f = max(lin for deg, lin in all_functions_of_four() if deg <= d)
            best_g = Fraction(-10)
            for m in range(256):
                t = [1 - 2 * ((m >> x) & 1) for x in range(8)]
                c = coefficients(t, 3)
                deg = max((bin(S).count("1") for S in c if c[S] != 0), default=0)
                if deg <= d:
                    best_g = max(best_g, c[0] + c[1] + c[2] + c[4])
            self.assertEqual(best_f, best_g, d)

    def test_exhaustive_n_at_most_4_matches_bounds(self):
        bounds, _ = check.certificate_values(check.load_certificate()[1])
        U = check.assemble(bounds, check.EXACT_73)
        for n in range(1, 5):
            best = {}
            top = Fraction(0)
            for m in range(1, (1 << (1 << n)) - 1):
                if n == 4:
                    deg, lin = all_functions_of_four()[m]
                else:
                    deg, lin = check.degree_and_linear(
                        [1 - 2 * ((m >> x) & 1) for x in range(1 << n)], n)
                best[deg] = max(best.get(deg, lin), lin)
                if lin > 0:
                    top = max(top, lin * lin / deg)
            self.assertEqual(top, 1, n)  # row 192: maximum ratio 1 for n <= 4
            for d in range(2, n + 1):
                self.assertLessEqual(max(v for k, v in best.items() if k <= d), U[(n, d)])

    def test_decision_trees_respect_bounds(self):
        bounds, _ = check.certificate_values(check.load_certificate()[1])
        U = check.assemble(bounds, check.EXACT_73)
        rng = random.Random(11)
        for _ in range(60):
            n = rng.randint(2, 9)
            depth = rng.randint(1, n)
            t = table_of(random_decision_tree(rng, n, depth), n)
            deg, lin = check.degree_and_linear(t, n)
            if deg >= 1:
                self.assertLessEqual(lin, U[(n, max(deg, 1))] if deg >= 2 else 1)
                self.assertEqual((lin * 2 ** (deg - 1)).denominator, 1)


class ExactSevenThree(unittest.TestCase):
    def test_counts_and_maxima(self):
        ex = exact()
        self.assertEqual((ex["D43"], ex["D43_classes"]), (12870, 769))
        self.assertEqual((ex["D53"], ex["D53_classes"], ex["D63"]), (807980, 155865, 16750860))
        self.assertEqual((ex["A53"], ex["A63"], ex["A73"]), (Fraction(3, 2),) * 3)

    def test_d43_is_degree_at_most_three(self):
        d43 = check.enumerate_d43()
        self.assertEqual(len(d43), comb(16, 8))
        self.assertTrue(all(w[15] == 0 for w in d43))

    def test_join_stats_match_direct_walsh_transform(self):
        rng = random.Random(4)
        d43 = check.enumerate_d43()
        by_key = {}
        for w in d43:
            by_key.setdefault(tuple(w[S] for S in check.TRIPLES4), []).append(w)
        keys = sorted(by_key)
        different_means = 0
        for _ in range(300):
            members = by_key[rng.choice(keys)]
            g, h = rng.choice(members), rng.choice(members)
            different_means += g[0] != h[0]
            # f_+ = h on points with bit 4 clear (x_5 = +1), f_- = g on the rest
            f = [v // 16 for v in check.walsh(h)] + [v // 16 for v in check.walsh(g)]
            w5 = check.walsh(f)
            key, lin, mean = check.join_stats(g, h)
            self.assertEqual(key, tuple(w5[T] for T in check.TRIPLES4)
                             + tuple(w5[P | 16] for P in check.PAIRS4))
            self.assertEqual(lin, sum(w5[1 << i] for i in range(5)))
            self.assertEqual(mean, w5[0])
        self.assertGreater(different_means, 50)

    def test_d53_members_have_degree_at_most_three(self):
        rng = random.Random(3)
        d43 = check.enumerate_d43()
        by_key = {}
        for w in d43:
            by_key.setdefault(tuple(w[S] for S in check.TRIPLES4), []).append(w)
        keys = sorted(by_key)
        for _ in range(200):
            members = by_key[rng.choice(keys)]
            g, h = rng.choice(members), rng.choice(members)
            f = [v // 16 for v in check.walsh(h)] + [v // 16 for v in check.walsh(g)]
            self.assertLessEqual(check.degree_and_linear(f, 5)[0], 3)


class Assembly(unittest.TestCase):
    def setUp(self):
        self.bounds, mism = check.certificate_values(check.load_certificate()[1])
        self.assertEqual(mism, [])
        self.U = check.assemble(self.bounds, check.EXACT_73)

    def test_claimed_range_and_first_open_case(self):
        for n in range(2, 12):
            self.assertEqual(check.violations(self.U, n), [], n)
        self.assertEqual(check.violations(self.U, 12), [(5, Fraction(9, 4))])

    def test_degree_two_and_three_rows(self):
        for n in range(2, 13):
            self.assertEqual(self.U[(n, 2)], 1)
        for n in range(3, 13):
            self.assertEqual(self.U[(n, 3)], Fraction(3, 2))

    def test_written_induction_inequalities(self):
        for n in range(4, 200):
            self.assertLess(Fraction(n, n - 1), Fraction(3, 2))
        for n in range(8, 200):
            self.assertLess(Fraction(n, n - 1) * Fraction(3, 2), Fraction(7, 4))
        self.assertEqual(Fraction(7, 6) * Fraction(3, 2), Fraction(7, 4))

    def test_bounds_never_exceed_majority_mean(self):
        for (n, d), b in self.bounds.items():
            self.assertLessEqual(b, check.m_n(n))
            self.assertLessEqual(self.U[(n, d)], b)

    def test_without_exact_value_seven_three_is_open(self):
        U = check.assemble(self.bounds, check.EXACT_73, "no-exact-d3")
        self.assertEqual(U[(7, 3)], Fraction(7, 4))


class Driver(unittest.TestCase):
    def test_normal_run_holds_and_canonical_format(self):
        ok, results, out = run_quiet()
        self.assertTrue(ok)
        text, digest = check.canonical(results)
        self.assertTrue(text.startswith('{"A63":"3/2","A73":"3/2","B":[[2,2,"1"],'))
        self.assertEqual(list(json.loads(text)), sorted(json.loads(text)))
        self.assertIn(digest, out)
        self.assertEqual(results["R2"], [[n, "1"] for n in range(1, 12)])
        self.assertEqual(results["open12"], [[5, "9/4"]])

    # check index -> expected status; every other check passes
    EXPECTED_FAILURES = {
        "no-granularity": {7, 8, 9, 10, 11},
        "no-exact-d3": {7, 8, 9, 10, 11},
        "extend-to-n12": {7, 8},
        "tamper-certificate": {1, 11},
        "wrong-top-coefficient": {3, 4, 5, 7, 8, 9, 10, 11},
        "bucket-key-drop": {4, 5, 7, 8, 9, 10, 11},
    }

    def test_each_control_fails_exactly_where_expected(self):
        self.assertEqual(set(self.EXPECTED_FAILURES), set(check.NEGATIVE_CONTROLS))
        for control, expected in self.EXPECTED_FAILURES.items():
            ok, _, out = run_quiet(control)
            self.assertFalse(ok, control)
            lines = [ln for ln in out.splitlines() if ln.startswith(("ok  ", "FAIL"))]
            failed = {i for i, ln in enumerate(lines) if ln.startswith("FAIL")}
            self.assertEqual(len(lines), 12, control)
            self.assertEqual(failed, expected, control)

    def test_main_exit_status(self):
        with cached_exact(), contextlib.redirect_stdout(io.StringIO()), \
                contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(check.main([]), 0)
            self.assertEqual(check.main(["--negative-control", "tamper-certificate"]), 1)

    def test_optimized_python_still_rejects(self):
        proc = subprocess.run([sys.executable, "-O", str(HERE / "check.py"),
                               "--negative-control", "extend-to-n12"],
                              capture_output=True, text=True, cwd=HERE)
        self.assertEqual(proc.returncode, 1)
        self.assertIn("RESULT: fails", proc.stdout)


if __name__ == "__main__":
    unittest.main()

#!/usr/bin/env python3
"""Family 192 small n: no square-root violation on at most 11 variables (standard library only).

Source theorem (openai/math fd4aeeb2ee4fc729c18d98444fed42fd0529eeeb,
preprints/Unbounded-Violations-of-the-Square-Root-Degree-Bound-September-26-2026/
build/sections/00-introduction.tex:23-34): for every C > 0 some nonconstant Boolean
f on some n variables has sum_i fhat({i}) > C sqrt(deg f). No explicit f is given.

This script verifies the finite facts (C1)-(C3) of PROOF.md, which give R_n = 1 for
every n <= 11, where R_n is the largest value of sum_i fhat({i}) / sqrt(deg f) over
nonconstant Boolean f on n variables. So a witness for any C >= 1 has n >= 12.

  (C1) every dual certificate in certificate.json has the recorded exact value
       B(n,d) = E|s_n - p| (PROOF.md Lemma 4), for 2 <= d < n <= 12;
  (C2) A(7,3) = 3/2, by enumerating D(4,3) and D(5,3) (Lemmas 6 and 7);
  (C3) the bounds U(n,d) of the PROOF.md recursion satisfy U(n,d)^2 <= d for
       2 <= d <= n <= 11; at n = 12 only d = 5 fails, with U(12,5) = 9/4.

All arithmetic is exact (integers and Fractions). The written lemmas are in PROOF.md;
this is a finite computation, not a kernel proof.

Usage: python3 check.py [--negative-control NAME]
"""
import argparse
import hashlib
import json
import sys
import time
from fractions import Fraction
from math import comb
from pathlib import Path

HERE = Path(__file__).resolve().parent
CERTIFICATE = HERE / "certificate.json"
SCHEMA = "family192_small_n dual certificates v1"
N_CLAIM = 11   # R_n = 1 is claimed for 1 <= n <= N_CLAIM
N_TABLE = 12   # the bound table runs to N_TABLE, to record the first open case
EXACT_73 = Fraction(3, 2)
EXPECTED = {
    "D43": 12870, "D43_classes": 769, "D53": 807980, "D53_classes": 155865,
    "D63": 16750860, "open12": [(5, Fraction(9, 4))],
}
# Canonical SHA-256 of the results object, as printed by independent/run.sh.
EXPECTED_CANONICAL_SHA256 = "7f6c7fef227e10728bd4a6577f194d4fe3beef84d577ae0458cfcffaca9bb374"

NEGATIVE_CONTROLS = {
    "no-granularity": "omit the floor to the 2^(1-d) grid (Lemma 2) in the recursion",
    "no-exact-d3": "omit the exact value X(7,3) = 3/2 of (C2) from the recursion",
    "extend-to-n12": "claim R_n = 1 for n <= 12 instead of n <= 11",
    "tamper-certificate": "add 1/100 to the first y value of the (11,5) certificate",
    "wrong-top-coefficient": "define D(4,3) by fhat({1,2,3}) = 0 instead of fhat([4]) = 0",
    "bucket-key-drop": "pair D(5,3) by only the four degree-3 coefficients inside [4]",
}


# ---------------------------------------------------------------- basic objects

def walsh(values):
    """Integer Walsh-Hadamard transform: out[S] = sum_x f(x) chi_S(x).

    Point index x and subset S are bitmasks; bit i of x set means x_{i+1} = -1.
    """
    a = list(values)
    h = 1
    while h < len(a):
        for i in range(0, len(a), 2 * h):
            for j in range(i, i + h):
                u, v = a[j], a[j + h]
                a[j], a[j + h] = u + v, u - v
        h *= 2
    return a


def degree_and_linear(table, n):
    """Degree and L = sum_i fhat({i}) of a +-1 truth table in walsh() order."""
    w = walsh(table)
    deg = max((bin(S).count("1") for S in range(1 << n) if w[S] != 0), default=0)
    return deg, Fraction(sum(w[1 << i] for i in range(n)), 1 << n)


def pico_table(mask, n):
    """Truth table in walsh() order from a row-192 mask.

    Row 192 indexes points by itertools.product((-1, 1), repeat=n): x_1 is the most
    significant bit of t and a 1 bit means +1; f(t) = +1 iff bit t of mask is set.
    """
    table = [0] * (1 << n)
    for t in range(1 << n):
        idx = 0
        for i in range(n):                      # coordinate x_{i+1}
            if not (t >> (n - 1 - i)) & 1:      # x_{i+1} = -1
                idx |= 1 << i
        table[idx] = 1 if (mask >> t) & 1 else -1
    return table


def dictator_mask(n):
    """Row-192 mask of f = x_n: x_n is the least significant bit of t."""
    return sum(1 << t for t in range(1 << n) if t & 1)


def kraw(n, k, w):
    """e_k = sum_{|S|=k} chi_S at a point with w coordinates equal to -1."""
    return sum((-1) ** j * comb(w, j) * comb(n - w, k - j) for j in range(k + 1))


def mean_abs_residual(n, y):
    """E|s_n - sum_k y_k e_k| exactly (PROOF.md, Evaluation)."""
    total = Fraction(0)
    for w in range(n + 1):
        r = (n - 2 * w) - sum(yk * kraw(n, k, w) for k, yk in y)
        total += comb(n, w) * abs(r)
    return total / (1 << n)


def m_n(n):
    return mean_abs_residual(n, [])


def floor_grid(x, d):
    step = 1 << (d - 1)
    return Fraction((x * step).numerator // (x * step).denominator, step)


def frac_str(x):
    return str(Fraction(x))


# ---------------------------------------------------------------- (C1) certificates

class CertificateError(ValueError):
    """certificate.json is malformed; the run stops at the first check."""


def _cert_int(value):
    if type(value) is not int:
        raise CertificateError(f"expected a JSON integer, got {value!r}")
    return value


def _cert_fraction(value):
    if not isinstance(value, str):
        raise CertificateError(f"expected a fraction string, got {value!r}")
    try:
        return Fraction(value)
    except (ValueError, ZeroDivisionError):
        raise CertificateError(f"not a fraction: {value!r}") from None


def parse_certificate(data, control=None):
    """Entries {(n, d): ([(k, y_k)], bound)}, validating every type before use."""
    if not isinstance(data, dict) or not isinstance(data.get("entries"), list):
        raise CertificateError("expected an object with an 'entries' list")
    entries = {}
    for e in data["entries"]:
        if not isinstance(e, dict) or set(e) != {"n", "d", "y", "bound"}:
            raise CertificateError(f"malformed entry {e!r}")
        key = (_cert_int(e["n"]), _cert_int(e["d"]))
        if key in entries:
            raise CertificateError(f"duplicate entry {key}")
        if not isinstance(e["y"], list) or any(
                not isinstance(pair, list) or len(pair) != 2 for pair in e["y"]):
            raise CertificateError(f"malformed y in entry {key}")
        y = [(_cert_int(k), _cert_fraction(v)) for k, v in e["y"]]
        entries[key] = (y, _cert_fraction(e["bound"]))
    if control == "tamper-certificate":
        y, bound = entries[(11, 5)]
        entries[(11, 5)] = ([(y[0][0], y[0][1] + Fraction(1, 100))] + y[1:], bound)
    return entries


def load_certificate(control=None, path=None):
    data = json.loads((path or CERTIFICATE).read_text(encoding="utf-8"))
    return data, parse_certificate(data, control)


def certificate_shape_ok(data, entries):
    wanted = {(n, d) for n in range(3, N_TABLE + 1) for d in range(2, n)}
    if data.get("schema") != SCHEMA or type(data.get("n_max")) is not int \
            or data["n_max"] != N_TABLE:
        return False
    if len(data["entries"]) != len(wanted) or set(entries) != wanted:
        return False
    for (n, d), (y, _) in entries.items():
        ks = [k for k, _ in y]
        if ks != [k for k in range(d + 1, n + 1) if k % 2 == 1]:
            return False
    return True


def certificate_values(entries):
    """Recompute every bound. Returns (B, mismatches)."""
    bounds, mismatches = {}, []
    for (n, d), (y, recorded) in sorted(entries.items()):
        value = mean_abs_residual(n, y)
        bounds[(n, d)] = value
        if value != recorded:
            mismatches.append((n, d, value, recorded))
    for n in range(2, N_TABLE + 1):
        bounds[(n, n)] = m_n(n)
    return bounds, mismatches


# ---------------------------------------------------------------- (C2) exact (7,3)

TRIPLES4 = [S for S in range(16) if bin(S).count("1") == 3]
PAIRS4 = [S for S in range(16) if bin(S).count("1") == 2]


def enumerate_d43(control=None):
    """D(4,3) as Walsh vectors: truth tables on 4 variables with fhat([4]) = 0."""
    top = 7 if control == "wrong-top-coefficient" else 15
    out = []
    for m in range(1 << 16):
        w = walsh([1 - 2 * ((m >> x) & 1) for x in range(16)])
        if w[top] == 0:
            out.append(w)
    return out


def join_stats(g, h, control=None):
    """Class key, 32 L and 32 E of the D(5,3) member with f_- = g, f_+ = h (Lemma 6).

    g and h are Walsh vectors on four variables. With x_5 = -1 on bit 4 of the point
    index, 32 fhat(T) = W_h[T] + W_g[T] and 32 fhat(T + {5}) = W_h[T] - W_g[T].
    """
    key = tuple(h[T] + g[T] for T in TRIPLES4)
    if control != "bucket-key-drop":
        key += tuple(h[P] - g[P] for P in PAIRS4)
    lin = sum(h[1 << i] + g[1 << i] for i in range(4)) + h[0] - g[0]
    return key, lin, h[0] + g[0]


def d53_classes(d43, control=None):
    """Lemma 6 from D(4,3) to D(5,3), grouped by the degree-3 coefficients.

    Each class records, in units of 1/32, [max L, max (L + 2E), max (L + E), size].
    """
    by_key = {}
    for w in d43:
        by_key.setdefault(tuple(w[S] for S in TRIPLES4), []).append(w)
    classes = {}
    for members in by_key.values():
        for g in members:
            for h in members:
                key, lin, mean = join_stats(g, h, control)
                st = classes.get(key)
                if st is None:
                    classes[key] = [lin, lin + 2 * mean, lin + mean, 1]
                else:
                    st[0] = max(st[0], lin)
                    st[1] = max(st[1], lin + 2 * mean)
                    st[2] = max(st[2], lin + mean)
                    st[3] += 1
    return len(by_key), classes


def exact_seven_three(control=None):
    d43 = enumerate_d43(control)
    n_d43_classes, classes = d53_classes(d43, control)
    unit = Fraction(1, 32)
    return {
        "D43": len(d43),
        "D43_classes": n_d43_classes,
        "D53": sum(st[3] for st in classes.values()),
        "D53_classes": len(classes),
        "D63": sum(st[3] ** 2 for st in classes.values()),
        "A53": max(st[0] for st in classes.values()) * unit,
        "A63": max(st[2] for st in classes.values()) * unit,
        "A73": max(Fraction(st[0] + st[1], 2) for st in classes.values()) * unit,
    }


# ---------------------------------------------------------------- (C3) assembly

def assemble(bounds, a73, control=None):
    """U(n,d) for 1 <= n <= N_TABLE and 1 <= d <= n (PROOF.md, Assembly)."""
    U = {}
    for n in range(1, N_TABLE + 1):
        U[(n, 1)] = Fraction(1)
        if n == 1:
            continue
        for d in range(2, n + 1):
            terms = [bounds[(n, d)], Fraction(n, n - 1) * U[(n - 1, min(d, n - 1))]]
            if (n, d) == (7, 3) and control != "no-exact-d3":
                terms.append(a73)
            best = min(terms)
            U[(n, d)] = best if control == "no-granularity" else floor_grid(best, d)
    return U


def violations(U, n):
    return [(d, U[(n, d)]) for d in range(2, n + 1) if U[(n, d)] ** 2 > d]


def canonical(results):
    text = json.dumps(results, sort_keys=True, separators=(",", ":"))
    return text, hashlib.sha256(text.encode("utf-8")).hexdigest()


# ---------------------------------------------------------------- driver

def run_checks(control=None):
    checks = []

    def record(ok, text):
        checks.append(bool(ok))
        print(f"{'ok  ' if ok else 'FAIL'} {text}")

    try:
        data, entries = load_certificate(control)
        shape, why = certificate_shape_ok(data, entries), ""
    except CertificateError as exc:
        entries, shape, why = {}, False, f"  [malformed: {exc}]"
    record(shape, f"certificate.json: {len(entries)} entries, one per 2 <= d < n <= {N_TABLE}, "
           "y indexed by the odd k with d < k <= n" + why)
    if not shape:
        print(f"{len(checks)} checks (stopped: the certificate file is not well formed)")
        return False, None
    bounds, mismatches = certificate_values(entries)
    record(not mismatches,
           f"(C1) every recorded bound equals E|s_n - p| exactly (Lemma 4)"
           + (f"  [mismatch at {[(n, d) for n, d, _, _ in mismatches]}]" if mismatches else ""))
    record(all(bounds[(n, 2)] == 1 for n in range(2, N_TABLE + 1)),
           "degree 2: B(n,2) = 1 for every n <= 12 (closed-form certificate y_k = -1)")

    ex = exact_seven_three(control)
    record(ex["D43"] == EXPECTED["D43"] and ex["D43_classes"] == EXPECTED["D43_classes"],
           f"D(4,3) = truth tables with fhat([4]) = 0: {ex['D43']} in {ex['D43_classes']} "
           "degree-3 classes")
    record(ex["D53"] == EXPECTED["D53"] and ex["D53_classes"] == EXPECTED["D53_classes"]
           and ex["D63"] == EXPECTED["D63"],
           f"Lemma 6: |D(5,3)| = {ex['D53']} in {ex['D53_classes']} classes, "
           f"|D(6,3)| = {ex['D63']}")
    record(ex["A53"] == EXACT_73 and ex["A63"] == EXACT_73 and ex["A73"] == EXACT_73,
           f"(C2) A(5,3) = {ex['A53']}, A(6,3) = {ex['A63']} (Lemma 7), "
           f"A(7,3) = {ex['A73']} (Lemmas 6, 7)")
    maj = [1 if sum(1 - 2 * ((x >> i) & 1) for i in range(3)) > 0 else -1 for x in range(128)]
    record(degree_and_linear(maj, 7) == (3, EXACT_73),
           "majority of x_1, x_2, x_3 on 7 variables: degree 3, L = 3/2 (attains A(n,3))")

    U = assemble(bounds, ex["A73"], control)
    for n in range(2, N_TABLE + 1):
        row = ", ".join(f"{U[(n, d)]}" for d in range(2, n + 1))
        bad = violations(U, n)
        print(f"     n={n:2d}  U(n,d) for d=2..{n}: {row}"
              + (f"  [U^2 > d at d={[d for d, _ in bad]}]" if bad else ""))
    n_claim = N_TABLE if control == "extend-to-n12" else N_CLAIM
    failing = {n: violations(U, n) for n in range(2, n_claim + 1) if violations(U, n)}
    record(not failing, f"(C3) U(n,d)^2 <= d for every 2 <= d <= n <= {n_claim}"
           + (f"  [fails at {sorted((n, d) for n in failing for d, _ in failing[n])}]"
              if failing else ""))
    ties = [(n, d) for n in range(2, N_CLAIM + 1) for d in range(2, n + 1) if U[(n, d)] ** 2 == d]
    record(not failing and ties == [(11, 4)],
           "equality: U(n,d)^2 < d except at (n,d) = "
           f"{', '.join(map(str, ties)) or 'none'}, so for n <= 10 only dictators attain ratio 1 "
           "(at n = 11 a degree-4 f with sum 2 is not excluded)")
    open12 = violations(U, N_TABLE)
    record(open12 == EXPECTED["open12"],
           f"n = 12: the only unresolved degree is "
           f"{', '.join(f'd={d} with U(12,{d}) = {u}' for d, u in open12) or 'none'} "
           "(first open case: degree 5, L = 9/4)")

    ratio2 = {}
    for n in range(1, N_CLAIM + 1):
        deg, lin = degree_and_linear(pico_table(dictator_mask(n), n), n)
        dictator_ok = deg == 1 and lin == 1
        resolved = n == 1 or not violations(U, n)
        ratio2[n] = "1" if dictator_ok and resolved else "unresolved"
    record(all(v == "1" for v in ratio2.values()),
           f"R_n^2 = 1 for 1 <= n <= {N_CLAIM}: upper bound from (C1)-(C3), attained by the "
           f"dictator x_n (row-192 masks: n=1 -> {dictator_mask(1)}, n=4 -> {dictator_mask(4)})")

    results = {
        "A63": frac_str(ex["A63"]),
        "A73": frac_str(ex["A73"]),
        "B": [[n, d, frac_str(bounds[(n, d)])] for n in range(2, N_TABLE + 1)
              for d in range(2, n + 1)],
        "D53": ex["D53"],
        "D63": ex["D63"],
        "R2": [[n, ratio2[n]] for n in range(1, N_CLAIM + 1)],
        "U": [[n, d, frac_str(U[(n, d)])] for n in range(2, N_TABLE + 1)
              for d in range(2, n + 1)],
        "open12": [[d, frac_str(u)] for d, u in open12],
    }
    _, digest = canonical(results)
    record(digest == EXPECTED_CANONICAL_SHA256,
           f"canonical results equal the independent implementation's (SHA-256)  "
           f"[sha256 {digest}]")
    print(f"{len(checks)} checks")
    return all(checks), results


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--negative-control", choices=sorted(NEGATIVE_CONTROLS))
    args = parser.parse_args(argv)
    start = time.time()
    if args.negative_control:
        print(f"NEGATIVE CONTROL {args.negative_control}: "
              f"{NEGATIVE_CONTROLS[args.negative_control]}")
    ok, _ = run_checks(args.negative_control)
    print(f"runtime {time.time() - start:.1f}s", file=sys.stderr)
    if ok:
        print(f"RESULT: holds -- every nonconstant Boolean f on n <= {N_CLAIM} variables has "
              "sum_i fhat({i}) <= sqrt(deg f), with equality for dictators; "
              "a C >= 1 witness needs n >= 12")
        return 0
    print("RESULT: fails")
    return 1


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
"""Independent second implementation for research/family192_small_n.

Written by a separate Anthropic Claude agent (Claude Code, Opus) from
../PROOF.md, ../certificate.json and TASK.md, without seeing ../check.py,
../test_check.py, ../make_certificate.py or ../output.txt.

This driver runs the C enumeration (f192.c) and does the light parts in
exact rational arithmetic:

  T1  report the exhaustive n <= 5 tables and re-verify the witnesses;
  T2  report D(4,3), D(5,3), D(6,3), A(6,3), A(7,3) and their checks;
  T3  evaluate every certificate on the full cube from the literal e_k
      values computed by f192 (no Krawtchouk formula), then run the
      assembly recursion of PROOF.md;
  T4  build the canonical results object and its SHA-256;
  T5  negative controls (--negative-control NAME);
  T6  exhibit an optimal symmetric odd f for every certificate entry.

Verification logic never uses ``assert``, so ``python3 -O`` behaves the same.
Exit status: 0 when every check holds, 1 when a check fails, 2 on a usage or
runtime error.
"""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
DEFAULT_CERTIFICATE = HERE.parent / "certificate.json"
CONTROLS = (
    "no-granularity",
    "no-exact-d3",
    "extend-to-n12",
    "tamper-certificate",
    "bucket-key-drop",
)
N_MAX = 12          # the certificate range
N_THEOREM = 11      # the claimed range of the theorem
T1_N_MAX = 5        # exhaustive scan range
PY_BRUTE_N_MAX = 3  # pure-Python re-enumeration range (cross-language check)
TAMPER_ENTRY = (11, 5)
# This pins the expected open case of PROOF.md, (C3): at n = 12 only d = 5
# has U(12,d)^2 > d, with U(12,5) = 9/4. A change in this list is reported as
# a failure, not silently accepted.
EXPECTED_OPEN12 = [[5, "9/4"]]


class Checks:
    """Collects named failures; never raises, so it survives python3 -O."""

    def __init__(self) -> None:
        self.passed = 0
        self.failures: list[str] = []

    def require(self, condition: bool, message: str) -> bool:
        if condition:
            self.passed += 1
        else:
            self.failures.append(message)
        return bool(condition)


class InputError(Exception):
    """Malformed input or a failed subprocess (exit status 2)."""


# ---------------------------------------------------------------------------
# Exact helpers
# ---------------------------------------------------------------------------


def fstr(value: Fraction | int) -> str:
    """A fraction in lowest terms: "p" when the denominator is 1, else "p/q"."""
    value = Fraction(value)
    if value.denominator == 1:
        return str(value.numerator)
    return f"{value.numerator}/{value.denominator}"


def parse_fraction(text: object) -> Fraction:
    """Parse a certificate fraction, insisting on the canonical reduced form."""
    if not isinstance(text, str):
        raise InputError(f"expected a fraction string, got {text!r}")
    try:
        value = Fraction(text)
    except (ValueError, ZeroDivisionError) as exc:
        raise InputError(f"not a fraction: {text!r}") from exc
    if fstr(value) != text:
        raise InputError(f"not a canonical reduced fraction: {text!r}")
    return value


def floor_grid(x: Fraction, step: Fraction) -> Fraction:
    """floor_g(x) = g * floor(x / g), exactly."""
    return step * math.floor(Fraction(x) / step)


def popcount(x: int) -> int:
    return bin(x).count("1")


# ---------------------------------------------------------------------------
# Boolean functions in the row-192 convention
# ---------------------------------------------------------------------------


def cube_points(n: int) -> list[tuple[int, ...]]:
    """Point t is the t-th element of itertools.product((-1, 1), repeat=n)."""
    return list(itertools.product((-1, 1), repeat=n))


def table_values(n: int, mask: int) -> list[int]:
    """f(t) = +1 iff bit t of the truth table is set."""
    return [1 if (mask >> t) & 1 else -1 for t in range(2**n)]


def spectrum_direct(n: int, values: list[Fraction | int]) -> dict[tuple[int, ...], Fraction]:
    """fhat(S) = E[f chi_S] for every S, from the definition, on the points
    of cube_points(n); S is a tuple of 0-based coordinates (x_1 is 0)."""
    pts = cube_points(n)
    size = len(pts)
    out: dict[tuple[int, ...], Fraction] = {}
    for k in range(n + 1):
        for S in itertools.combinations(range(n), k):
            acc = 0
            for p, v in zip(pts, values):
                chi = 1
                for i in S:
                    chi *= p[i]
                acc += v * chi
            out[S] = Fraction(acc, size)
    return out


def degree_and_L(n: int, fhat: dict[tuple[int, ...], Fraction]) -> tuple[int, Fraction]:
    degree = max((len(S) for S, c in fhat.items() if c != 0), default=0)
    L = sum((fhat[(i,)] for i in range(n)), Fraction(0))
    return degree, L


def walsh_fast(n: int, ints: list[int]) -> list[int]:
    """W(S) = sum_t f(t) chi_S(t) for integer values. S is a bitmask on the
    bit positions of t (x_i is bit n - i, and a 1 bit means x_i = +1), so
    chi_S(t) = (-1)^|S| (-1)^|S & t|; the butterflies give the second
    factor and the sign is applied at the end."""
    v = list(ints)
    size = 1 << n
    if len(v) != size:
        raise InputError("walsh_fast: wrong table length")
    h = 1
    while h < size:
        for i in range(0, size, 2 * h):
            for j in range(i, i + h):
                a, b = v[j], v[j + h]
                v[j], v[j + h] = a + b, a - b
        h *= 2
    return [-x if popcount(S) & 1 else x for S, x in enumerate(v)]


def dictator_ratio_squared(n: int) -> Fraction:
    """ratio(x_n)^2 = L^2 / deg for the dictator x_n (bit 0 of t)."""
    values = [1 if t & 1 else -1 for t in range(2**n)]
    W = walsh_fast(n, values)
    degree = max(popcount(S) for S, w in enumerate(W) if w != 0)
    L = Fraction(sum(W[1 << b] for b in range(n)), 2**n)
    return L * L / degree


# ---------------------------------------------------------------------------
# Running the C enumeration
# ---------------------------------------------------------------------------


def run_c(binary: str, args: list[str]) -> dict:
    proc = subprocess.run([binary, *args], stdout=subprocess.PIPE, check=False)
    if proc.returncode != 0:
        raise InputError(f"{binary} {' '.join(args)} exited with {proc.returncode}")
    try:
        return json.loads(proc.stdout)
    except json.JSONDecodeError as exc:
        raise InputError(f"{binary} {' '.join(args)}: output is not JSON") from exc


def get_c_data(args: argparse.Namespace) -> dict:
    drop = args.negative_control == "bucket-key-drop"
    if args.load_c_json:
        if drop:
            raise InputError("bucket-key-drop must rerun the C enumeration; do not pass --load-c-json")
        data = json.loads(Path(args.load_c_json).read_text(encoding="utf-8"))
    else:
        if not args.bin:
            raise InputError("pass --bin PATH (the compiled f192) or --load-c-json PATH")
        compute_args = ["compute", "--bucket-key-drop"] if drop else ["compute"]
        data = {"compute": run_c(args.bin, compute_args), "cube": run_c(args.bin, ["cube", str(N_MAX)])}
    if data["compute"].get("bucket_key_drop") is not drop:
        raise InputError("C data does not match the requested control")
    if args.save_c_json:
        Path(args.save_c_json).write_text(json.dumps(data, sort_keys=True), encoding="utf-8")
    return data


# ---------------------------------------------------------------------------
# T1
# ---------------------------------------------------------------------------


def brute_force_table(n: int) -> dict[int, tuple[int, Fraction, int]]:
    """Pure-Python enumeration: degree -> (count, max L, least witness)."""
    stats: dict[int, tuple[int, Fraction, int]] = {}
    for mask in range(2 ** (2**n)):
        degree, L = degree_and_L(n, spectrum_direct(n, table_values(n, mask)))
        count, best, wit = stats.get(degree, (0, None, None))
        if best is None or L > best:
            best, wit = L, mask
        stats[degree] = (count + 1, best, wit)
    return stats


def section_t1(compute: dict, checks: Checks, out: list[str]) -> dict:
    out.append("== T1: every Boolean function on n <= 5 variables (Gray-code scan, exact Walsh spectra)")
    by_n = {entry["n"]: entry for entry in compute["T1"]}
    checks.require(sorted(by_n) == list(range(1, T1_N_MAX + 1)), "T1: scan does not cover n = 1..5")
    A_le: dict[tuple[int, int], Fraction] = {}
    counts_le3: dict[int, int] = {}
    r2max: dict[int, Fraction] = {}
    for n in range(1, T1_N_MAX + 1):
        entry = by_n[n]
        degs = entry["degrees"]
        checks.require([e["d"] for e in degs] == list(range(n + 1)), f"T1 n={n}: degree list malformed")
        total = sum(e["count"] for e in degs)
        checks.require(total == entry["total"] == 2 ** (2**n), f"T1 n={n}: {total} functions, not 2^(2^n)")
        checks.require(degs[0]["count"] == 2, f"T1 n={n}: constants count is not 2")
        checks.require(degs[1]["count"] == 2 * n, f"T1 n={n}: degree-1 count is not 2n (Corollary 3)")
        maxL = {e["d"]: Fraction(e["maxLnum"], 2**n) for e in degs if e["count"] > 0}
        wit = {e["d"]: e["witness"] for e in degs if e["count"] > 0}
        width = max(1, 2**n // 4)
        for e in degs:
            d = e["d"]
            shown = fstr(maxL[d]) if d in maxL else "none"
            out.append(f"T1 n={n} deg={d} count={e['count']} max_L={shown}")
        running = None
        for d in range(1, n + 1):
            if d in maxL:
                running = maxL[d] if running is None else max(running, maxL[d])
            A_le[(n, d)] = running
        counts_le3[n] = sum(e["count"] for e in degs if e["d"] <= 3)

        for label, dmin in (("all degrees", 1), ("degree >= 2", 2)):
            cands = [(maxL[d] ** 2 / d, d) for d in range(dmin, n + 1) if d in maxL and maxL[d] > 0]
            if not cands:
                out.append(f"T1 n={n} max L^2/deg ({label}, L > 0): none")
                continue
            best = max(r for r, _ in cands)
            tied = [d for r, d in cands if r == best]
            mask = min(wit[d] for d in tied)
            d_w = next(d for d in tied if wit[d] == mask)
            degree, L = degree_and_L(n, spectrum_direct(n, table_values(n, mask)))
            checks.require(
                degree == d_w and L == maxL[d_w] and L * L / degree == best,
                f"T1 n={n}: witness {mask:#x} does not re-verify in Python",
            )
            out.append(
                f"T1 n={n} max L^2/deg ({label}, L > 0) = {fstr(best)}; "
                f"witness 0x{mask:0{width}x} (deg {degree}, L {fstr(L)})"
            )
            if dmin == 1:
                r2max[n] = best
        checks.require(r2max.get(n) == 1, f"T1 n={n}: exhaustive R_n^2 is {r2max.get(n)}, not 1")

    for n in range(1, PY_BRUTE_N_MAX + 1):
        brute = brute_force_table(n)
        c_stats = {
            e["d"]: (e["count"], Fraction(e["maxLnum"], 2**n), e["witness"])
            for e in by_n[n]["degrees"]
            if e["count"] > 0
        }
        checks.require(brute == c_stats, f"T1 n={n}: pure-Python enumeration disagrees with the C scan")
    out.append(f"T1 pure-Python re-enumeration for n <= {PY_BRUTE_N_MAX} agrees with the C scan")
    out.append(f"T1 |D(5,3)| = {counts_le3[5]}")
    return {"A_le": A_le, "counts_le3": counts_le3, "r2max": r2max}


# ---------------------------------------------------------------------------
# T2
# ---------------------------------------------------------------------------


def section_t2(compute: dict, t1: dict, checks: Checks, out: list[str]) -> dict:
    out.append("== T2: D(6,3) explicitly; A(6,3); A(7,3) by Lemma 6 alone")
    d43, d53, d63 = compute["D43"], compute["D53"], compute["D63"]
    checks.require(d43["count"] == t1["counts_le3"][4], "T2: D(4,3) collection disagrees with T1 counts")
    checks.require(d53["count"] == t1["counts_le3"][5], "T2: D(5,3) collection disagrees with T1 counts")
    out.append(f"T2 |D(4,3)| = {d43['count']} in {d43['classes']} classes of equal degree-3 coefficients")
    out.append(f"T2 |D(5,3)| = {d53['count']} in {d53['classes']} classes of equal degree-3 coefficients")

    A53 = Fraction(d53["maxLnum"], d53["den"])
    checks.require(A53 == t1["A_le"][(5, 3)], "T2: max L over D(5,3) disagrees with T1")
    out.append(f"T2 A(5,3) = max L over D(5,3) = {fstr(A53)}")

    checks.require(d63["degree_failures"] == 0, f"T2: {d63['degree_failures']} pairs have degree > 3")
    checks.require(d63["grid_failures"] == 0, "T2: a degree-3 coefficient of D(6,3) is off the 1/4 grid")
    checks.require(
        d63["cross_class_degree_le3"] == 0,
        f"T2: {d63['cross_class_degree_le3']} cross-class pairs have degree <= 3",
    )
    out.append(
        f"T2 |D(6,3)| = {d63['count']} ordered pairs within classes; every member has degree <= 3 "
        "by its own 64-point Walsh transform"
    )
    out.append(
        f"T2 completeness probe: {d63['cross_class_samples']} pairs from different classes, "
        f"{d63['cross_class_degree_le3']} of degree <= 3"
    )

    A63 = Fraction(d63["maxLnum"], d63["den"])
    w63 = int(d63["witness"], 16)
    degree, L = degree_and_L(6, spectrum_direct(6, table_values(6, w63)))
    checks.require(degree <= 3 and L == A63, "T2: the A(6,3) witness does not re-verify in Python")
    A63_l7 = Fraction(d53["maxLplusEnum"], d53["den"])
    checks.require(A63 == A63_l7, "T2: A(6,3) disagrees with Lemma 7 (max of L + E over D(5,3))")
    out.append(f"T2 A(6,3) = {fstr(A63)}; witness 0x{w63:016x} (deg {degree}, L {fstr(L)})")
    out.append(f"T2 cross-check, Lemma 7: max (L + E) over D(5,3) = {fstr(A63_l7)}")

    checks.require(
        d63["group_invariant_failures"] == 0,
        f"T2: {d63['group_invariant_failures']} members of D(6,3) differ from their group on some of the "
        "twenty degree-3 coefficients (Lemma 6 hypothesis)",
    )
    checks.require(d63["group_grid_failures"] == 0, "T2: grid failure while re-checking groups")
    A73 = Fraction(d63["A73num"], d63["A73den"])
    out.append(
        f"T2 D(6,3) grouped by {d63['key_coefficients']} degree-3 coefficients: {d63['groups']} groups"
    )
    out.append(f"T2 A(7,3) = max over groups of (max (L - E) + max (L + E))/2 = {fstr(A73)}")

    wit = d63["A73_witness"]
    minus, plus, table = int(wit["minus"], 16), int(wit["plus"], 16), int(wit["table"], 16)
    rebuilt = 0
    for t in range(64):
        rebuilt |= ((minus >> t) & 1) << (2 * t)
        rebuilt |= ((plus >> t) & 1) << (2 * t + 1)
    checks.require(rebuilt == table, "T2: the 7-variable witness is not the join of its restrictions")
    degree7, L7 = degree_and_L(7, spectrum_direct(7, table_values(7, table)))
    checks.require(
        degree7 <= 3 and L7 == A73,
        f"T2: the A(7,3) witness has degree {degree7} and L {fstr(L7)}, not a member of D(7,3) with L = A(7,3)",
    )
    out.append(f"T2 A(7,3) witness on 7 variables: 0x{table:032x} (deg {degree7}, L {fstr(L7)})")
    A73_l7 = Fraction(d63["lemma7_maxLplusEnum"], d63["den"])
    checks.require(A73 == A73_l7, "T2: A(7,3) disagrees with Lemma 7 (max of L + E over D(6,3))")
    out.append(f"T2 cross-check, Lemma 7: max (L + E) over D(6,3) = {fstr(A73_l7)}")
    return {"A63": A63, "A73": A73, "D53": d53["count"], "D63": d63["count"]}


# ---------------------------------------------------------------------------
# T3: certificates on the cube, and the assembly
# ---------------------------------------------------------------------------


def parse_cube(cube: dict, checks: Checks) -> dict[int, list[tuple[int, int, tuple[int, ...]]]]:
    rows_by_n: dict[int, list[tuple[int, int, tuple[int, ...]]]] = {}
    for block in cube["cube"]:
        n = block["n"]
        rows = []
        for row in block["rows"]:
            if len(row) != n + 3:
                raise InputError(f"cube n={n}: malformed row")
            rows.append((row[0], row[1], tuple(row[2:])))
        checks.require(sum(r[0] for r in rows) == 2**n == block["points"], f"cube n={n}: points missing")
        checks.require(all(r[2][0] == 1 for r in rows), f"cube n={n}: e_0 is not 1")
        rows_by_n[n] = rows
    checks.require(sorted(rows_by_n) == list(range(1, N_MAX + 1)), "cube: does not cover n = 1..12")
    return rows_by_n


def odd_indices(n: int, d: int) -> set[int]:
    """The certificate indices PROOF.md (C1) states: the odd k with d < k <= n."""
    return {k for k in range(d + 1, n + 1) if k % 2 == 1}


def mean_abs_residual(n: int, rows, y: dict[int, Fraction]) -> Fraction:
    """E|s_n - sum_k y_k e_k| over the uniform cube, exactly."""
    total = Fraction(0)
    for mult, s, e in rows:
        total += mult * abs(s - sum((yk * e[k] for k, yk in y.items()), Fraction(0)))
    return total / 2**n


def load_certificate(path: Path) -> list[dict]:
    data = json.loads(path.read_text(encoding="utf-8"))
    entries = []
    for raw in data["entries"]:
        n, d = raw["n"], raw["d"]
        if not (isinstance(n, int) and isinstance(d, int)):
            raise InputError("certificate: n and d must be integers")
        y: dict[int, Fraction] = {}
        for pair in raw["y"]:
            if len(pair) != 2 or not isinstance(pair[0], int):
                raise InputError(f"certificate ({n},{d}): malformed y entry {pair!r}")
            k = pair[0]
            if k in y:
                raise InputError(f"certificate ({n},{d}): repeated k = {k}")
            y[k] = parse_fraction(pair[1])
        entries.append({"n": n, "d": d, "y": y, "bound": parse_fraction(raw["bound"])})
    return entries


def section_t3_certificates(
    entries: list[dict], rows_by_n, control: str | None, checks: Checks, out: list[str]
) -> dict[tuple[int, int], Fraction]:
    out.append("== T3: certificates evaluated at every point of the cube (literal e_k, no Krawtchouk formula)")
    expected = {(n, d) for n in range(3, N_MAX + 1) for d in range(2, n)}
    keys = [(e["n"], e["d"]) for e in entries]
    checks.require(len(keys) == len(set(keys)), "certificate: repeated (n, d)")
    checks.require(set(keys) == expected, "certificate: entries do not cover exactly 2 <= d < n <= 12")
    B: dict[tuple[int, int], Fraction] = {}
    all_exact = True
    for entry in sorted(entries, key=lambda e: (e["n"], e["d"])):
        n, d, y, bound = entry["n"], entry["d"], dict(entry["y"]), entry["bound"]
        checks.require(all(d < k <= n for k in y), f"certificate ({n},{d}): some k is not in (d, n]")
        exact = checks.require(
            set(y) == odd_indices(n, d),
            f"certificate ({n},{d}): y indices {sorted(y)} are not the odd k in (d, n], {sorted(odd_indices(n, d))}",
        )
        all_exact = all_exact and exact
        if control == "tamper-certificate" and (n, d) == TAMPER_ENTRY:
            k0 = min(y)
            out.append(f"T3 control tamper-certificate: y_{k0} of ({n},{d}) changed from {fstr(y[k0])}"
                       f" to {fstr(y[k0] + Fraction(1, 10))}")
            y[k0] += Fraction(1, 10)
        value = mean_abs_residual(n, rows_by_n[n], {k: v for k, v in y.items() if d < k <= n})
        ok = checks.require(value == bound, f"certificate ({n},{d}): E|s_n - p| = {fstr(value)}, not {fstr(bound)}")
        ys = ", ".join(f"y{k}={fstr(v)}" for k, v in sorted(y.items())) or "y=0"
        out.append(f"T3 B({n},{d}) = {fstr(bound)}  [{ys}; recomputed {fstr(value)}: {'equal' if ok else 'DIFFERENT'}]")
        B[(n, d)] = bound
    out.append(f"T3 every certificate's y indices are exactly the odd k in (d, n]: {'yes' if all_exact else 'no'}")
    for n in range(1, N_MAX + 1):
        M = mean_abs_residual(n, rows_by_n[n], {})
        closed = Fraction(sum(math.comb(n, w) * abs(n - 2 * w) for w in range(n + 1)), 2**n)
        checks.require(M == closed, f"M_{n}: cube value {fstr(M)} differs from the closed form {fstr(closed)}")
        B[(n, n)] = M
        out.append(f"T3 B({n},{n}) = M_{n} = E|s_{n}| = {fstr(M)}")
    return B


def assemble(B: dict[tuple[int, int], Fraction], X73: Fraction, control: str | None):
    """The recursion of PROOF.md, "Assembly"; returns U and the terms used."""
    U: dict[tuple[int, int], Fraction] = {}
    terms_used: dict[tuple[int, int], dict[str, Fraction]] = {}
    for n in range(1, N_MAX + 1):
        for d in range(1, n + 1):
            if d == 1 or n == 1:
                U[(n, d)] = Fraction(1)
                continue
            terms = {"B": B[(n, d)], "avg": Fraction(n, n - 1) * U[(n - 1, min(d, n - 1))]}
            if (n, d) == (7, 3) and control != "no-exact-d3":
                terms["X"] = X73
            low = min(terms.values())
            if control == "no-granularity":
                U[(n, d)] = low
            else:
                U[(n, d)] = floor_grid(low, Fraction(1, 2 ** (d - 1)))
            terms_used[(n, d)] = terms
    return U, terms_used


def section_assembly(B, t1, t2, control, checks: Checks, out: list[str]):
    out.append("== T3: assembly U(n,d) = floor_{2^(1-d)} min{B(n,d), (n/(n-1)) U(n-1, min(d,n-1)), X(n,d)}")
    if control in ("no-granularity", "no-exact-d3"):
        out.append(f"T3 control {control} active")
    U, terms_used = assemble(B, t2["A73"], control)
    check_upto = N_MAX if control == "extend-to-n12" else N_THEOREM
    for n in range(2, N_MAX + 1):
        for d in range(2, n + 1):
            u = U[(n, d)]
            terms = terms_used[(n, d)]
            shown = ", ".join(f"{name}={fstr(v)}" for name, v in terms.items())
            holds = u * u <= d
            out.append(f"U({n},{d}) = {fstr(u)}  [{shown}]  U^2 <= d: {'yes' if holds else 'no'}")
            if n <= check_upto:
                checks.require(holds, f"(C3): U({n},{d}) = {fstr(u)} has U^2 > {d}")
    for (n, d), a in sorted(t1["A_le"].items()):
        if d >= 2:
            checks.require(a <= B[(n, d)], f"T1 A({n},{d}) = {fstr(a)} exceeds B({n},{d})")
            checks.require(a <= U[(n, d)], f"T1 A({n},{d}) = {fstr(a)} exceeds U({n},{d})")
    checks.require(t2["A63"] <= U[(6, 3)], "A(6,3) exceeds U(6,3)")
    checks.require(t2["A73"] <= U[(7, 3)], "A(7,3) exceeds U(7,3)")
    open12 = [[d, fstr(U[(12, d)])] for d in range(2, N_MAX + 1) if U[(12, d)] ** 2 > d]
    checks.require(open12 == EXPECTED_OPEN12, f"open12 is {open12}, not the pinned {EXPECTED_OPEN12}")
    out.append("T3 open at n = 12 (U(12,d)^2 > d): " + (", ".join(f"d={d} U={u}" for d, u in open12) or "none"))
    R2 = []
    for n in range(1, N_THEOREM + 1):
        bounds_ok = all(U[(n, d)] ** 2 <= d for d in range(2, n + 1))
        dictator = dictator_ratio_squared(n)
        ok = bounds_ok and dictator == 1
        checks.require(ok, f"R_{n}^2 is not shown to be 1")
        R2.append([n, "1" if ok else "fails"])
        out.append(f"R_{n}^2 = {'1' if ok else 'fails'}  (dictator x_{n}: ratio^2 = {fstr(dictator)})")
    return U, open12, R2


# ---------------------------------------------------------------------------
# T6: optimality of the certificates (not needed for soundness)
# ---------------------------------------------------------------------------


def solve_square(A: list[list[Fraction]], b: list[Fraction]) -> list[Fraction] | None:
    """Exact Gaussian elimination; None when A is singular."""
    size = len(A)
    M = [list(row) + [rhs] for row, rhs in zip(A, b)]
    for col in range(size):
        pivot = next((r for r in range(col, size) if M[r][col] != 0), None)
        if pivot is None:
            return None
        M[col], M[pivot] = M[pivot], M[col]
        for r in range(size):
            if r != col and M[r][col] != 0:
                factor = M[r][col] / M[col][col]
                M[r] = [a - factor * c for a, c in zip(M[r], M[col])]
    return [M[r][size] / M[r][r] for r in range(size)]


def independent_rows(rows: list[list[Fraction]]) -> list[list[Fraction]]:
    basis: list[list[Fraction]] = []
    reduced: list[tuple[int, list[Fraction]]] = []
    for row in rows:
        v = list(row)
        for col, b in reduced:
            if v[col] != 0:
                factor = v[col] / b[col]
                v = [x - factor * y for x, y in zip(v, b)]
        col = next((i for i, x in enumerate(v) if x != 0), None)
        if col is not None:
            reduced.append((col, v))
            basis.append(list(row))
    return basis


def t6_entry(n: int, d: int, bound: Fraction, rows, checks: Checks) -> tuple[str, bool]:
    """Find the best odd symmetric f by exact vertex enumeration, verify it on
    the full cube, and return (report, whether L(f) equals bound)."""
    by_w: dict[int, tuple[int, tuple[int, ...]]] = {}
    for mult, s, e in rows:
        w = (n - s) // 2
        if (n - s) % 2 or w in by_w:
            return "skipped (cube rows are not one per weight)", False
        by_w[w] = (mult, e)
    m = (n + 1) // 2  # phi(w) for w < n/2; phi(n - w) = -phi(w); phi(n/2) = 0
    obj = [by_w[w][0] * (n - 2 * w) - by_w[n - w][0] * (n - 2 * (n - w)) for w in range(m)]
    cons = [
        [Fraction(by_w[w][0] * by_w[w][1][k] - by_w[n - w][0] * by_w[n - w][1][k]) for w in range(m)]
        for k in range(d + 1, n + 1)
    ]
    A = independent_rows(cons)
    r = len(A)
    best: tuple[Fraction, list[Fraction]] | None = None
    for free in itertools.combinations(range(m), r):
        rest = [w for w in range(m) if w not in free]
        A_free = [[row[w] for w in free] for row in A]
        for signs in itertools.product((-1, 1), repeat=len(rest)):
            rhs = [-sum((row[w] * s for w, s in zip(rest, signs)), Fraction(0)) for row in A]
            sol = solve_square(A_free, rhs) if r else []
            if sol is None or any(abs(v) > 1 for v in sol):
                continue
            phi = [Fraction(0)] * m
            for w, v in zip(free, sol):
                phi[w] = v
            for w, s in zip(rest, signs):
                phi[w] = Fraction(s)
            value = Fraction(sum(o * p for o, p in zip(obj, phi)), 2**n)
            if best is None or value > best[0]:
                best = (value, phi)
    if best is None:
        return "skipped (no vertex found)", False
    value, phi = best

    def phi_full(w: int) -> Fraction:
        if 2 * w < n:
            return phi[w]
        if 2 * w > n:
            return -phi[n - w]
        return Fraction(0)

    den = math.lcm(*(p.denominator for p in phi))
    ints = []
    for t in range(2**n):
        v = phi_full(n - popcount(t)) * den  # weight = number of -1 coordinates
        ints.append(int(v))
    W = walsh_fast(n, ints)
    in_box = all(abs(v) <= den for v in ints)
    vanishes = all(w == 0 for S, w in enumerate(W) if popcount(S) > d)
    L = Fraction(sum(W[1 << b] for b in range(n)), den * 2**n)
    feasible = in_box and vanishes and L == value
    checks.require(feasible, f"T6 ({n},{d}): the exhibited f does not verify on the cube")
    checks.require(L <= bound, f"T6 ({n},{d}): a feasible f has L = {fstr(L)} > bound (weak duality broken)")
    attained = feasible and L == bound
    verdict = "attains the bound" if attained else f"is BELOW the bound {fstr(bound)}"
    text = (
        f"f verified on {2**n} points (|f| <= 1, fhat = 0 above degree {d}), L(f) = {fstr(L)} {verdict}; "
        f"phi(w=0..{m - 1}) = [{', '.join(fstr(p) for p in phi)}]"
    )
    return text, attained


def section_t6(entries, rows_by_n, checks: Checks, out: list[str]) -> None:
    out.append("== T6: optimality; an odd symmetric f with fhat(S) = 0 for |S| > d and L(f) = bound")
    tight = 0
    for entry in sorted(entries, key=lambda e: (e["n"], e["d"])):
        n, d, bound = entry["n"], entry["d"], entry["bound"]
        text, attained = t6_entry(n, d, bound, rows_by_n[n], checks)
        checks.require(attained, f"T6 ({n},{d}): the bound {fstr(bound)} is not attained")
        tight += attained
        out.append(f"T6 ({n},{d}): {text}")
    out.append(f"T6 {tight} of {len(entries)} certificate bounds are attained (LP-optimal)")


# ---------------------------------------------------------------------------
# T4 and main
# ---------------------------------------------------------------------------


def canonical_object(t2, B, U, R2, open12) -> dict:
    return {
        "A63": fstr(t2["A63"]),
        "A73": fstr(t2["A73"]),
        "B": [[n, d, fstr(B[(n, d)])] for n in range(2, N_MAX + 1) for d in range(2, n + 1)],
        "D53": t2["D53"],
        "D63": t2["D63"],
        "R2": R2,
        "U": [[n, d, fstr(U[(n, d)])] for n in range(2, N_MAX + 1) for d in range(2, n + 1)],
        "open12": open12,
    }


def canonical_bytes(obj: dict) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":")).encode("utf-8")


def parse_args(argv: list[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--bin", help="path to the compiled f192")
    parser.add_argument("--certificate", default=str(DEFAULT_CERTIFICATE))
    parser.add_argument("--negative-control", choices=CONTROLS)
    parser.add_argument("--save-c-json", help="save the C results here (for reuse by controls)")
    parser.add_argument("--load-c-json", help="reuse saved C results instead of running f192")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    control = args.negative_control
    checks = Checks()
    out: list[str] = ["family192_small_n: independent implementation (f192.c + verify.py)"]
    if control:
        out.append(f"negative control: {control}")
    try:
        data = get_c_data(args)
        entries = load_certificate(Path(args.certificate))
        t1 = section_t1(data["compute"], checks, out)
        t2 = section_t2(data["compute"], t1, checks, out)
        rows_by_n = parse_cube(data["cube"], checks)
        B = section_t3_certificates(entries, rows_by_n, control, checks, out)
        U, open12, R2 = section_assembly(B, t1, t2, control, checks, out)
        section_t6(entries, rows_by_n, checks, out)
    except (InputError, KeyError, IndexError, TypeError, ValueError, OSError) as exc:
        print("\n".join(out))
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    obj = canonical_object(t2, B, U, R2, open12)
    blob = canonical_bytes(obj)
    out.append("== T4: canonical results")
    out.append("canonical JSON: " + blob.decode("utf-8"))
    out.append(f"checks passed: {checks.passed}; failed: {len(checks.failures)}")
    for failure in checks.failures:
        out.append(f"FAIL: {failure}")
    out.append(f"canonical SHA-256: {hashlib.sha256(blob).hexdigest()}")
    out.append("RESULT: fails" if checks.failures else "RESULT: holds")
    print("\n".join(out))
    return 1 if checks.failures else 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as exc:  # an unexpected crash must never look like a control's exit 1
        print(f"ERROR: unexpected {type(exc).__name__}: {exc}", file=sys.stderr)
        sys.exit(2)

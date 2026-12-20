#!/usr/bin/env python3
"""Family 192. Verify degree bounds on eighteen signs with exact arithmetic."""

from __future__ import annotations

import argparse
import sys
from dataclasses import dataclass, replace
from enum import Enum
from fractions import Fraction as Q
from math import comb, perm
from pathlib import Path

from bounds import ROOT, Certificate, Degree, N, require
from orbits import match
from paired import probe


class Control(Enum):
    NONE = "none"
    OMIT_PAIR = "omit-pair"
    OMIT_NEIGHBORS = "omit-neighbors"
    NEGATIVE = "negative-multiplier"
    TRIANGLE = "flip-triangle"
    LOOSE = "loose-nine"


@dataclass(frozen=True)
class Estimate:
    degree: Degree
    upper: Q
    rounded: Q
    entries: int


def verify(c: Certificate) -> Estimate:
    grams = match(c)
    tests = probe(c)
    entries = 0
    for r, (g, a) in enumerate(zip(grams, tests, strict=True)):
        # Direct consistency check between the two normalizations.
        dim = comb(N, r) - (comb(N, r - 1) if r else 0)
        sizes = ([1] if r == 0 else []) + [
            (1 << r) * comb(N - 2 * r, k - r) for k in c.degree.levels if k >= r
        ]
        for i, u in enumerate(sizes):
            for j, v in enumerate(sizes):
                require(
                    g[i][j] * perm(N, 2 * r) * u * v == a[i][j] * dim,
                    "different matrix entries",
                )
                entries += 1
    require(c.rounded**2 <= c.degree.value, "degree bound")
    return Estimate(c.degree, c.bound, c.rounded, entries)


def linear(cap: int, denominator: int, weights: dict[int, int]) -> Q:
    """Verify a linear combination of antipodally odd layer averages."""
    totals = [0] * (cap + 1)
    for w, weight in weights.items():
        coefficients = [1]
        for i in range(N):
            sign = -1 if i < w else 1
            coefficients = [
                a + sign * b for a, b in zip([*coefficients, 0], [0, *coefficients])
            ]
        for k in range(1, cap + 1, 2):
            totals[k] += weight * coefficients[k]
    require(totals[1] == N * denominator and not any(totals[3:]), "layer identity")
    return Q(sum(map(abs, weights.values())), denominator)


def other_degrees() -> tuple[tuple[int, int, Q], ...]:
    estimates = (
        (8, 8, linear(8, 128128, {0: -1463, 2: 17901, 5: 19584, 6: 320892})),
        (10, 10, linear(10, 25344, {0: 224, 1: -810, 3: 8041, 6: 49504, 7: 17901})),
        (11, 12, linear(12, 1408, {0: -2, 1: 18, 3: 17, 4: 765, 6: 1547, 7: 1989})),
        (13, N, Q(sum(comb(N, w) * abs(N - 2 * w) for w in range(N + 1)), 1 << N)),
    )
    for degree, _, value in estimates:
        require(value**2 < degree, "linear estimate")
    return estimates


def perturb(c: Certificate, mode: Control) -> Certificate:
    if c.degree is Degree.SIX:
        if mode is Control.OMIT_PAIR:
            return replace(c, weights=replace(c.weights, pair=0))
        if mode is Control.OMIT_NEIGHBORS:
            return replace(c, weights=replace(c.weights, neighbors=0))
        if mode is Control.NEGATIVE:
            return replace(c, weights=replace(c.weights, triple=-c.weights.triple))
    elif mode is Control.TRIANGLE:
        a = c.triangles[0]
        return replace(c, triangles=(replace(a, t=-a.t), *c.triangles[1:]))
    elif mode is Control.LOOSE:
        # Keep positivity, but allow the next value on the odd-maximizer grid.
        return replace(c, upper=(385 * c.scale + 127) // 128)
    return c


def replay(folder: Path = ROOT, mode: Control = Control.NONE) -> tuple[Estimate, ...]:
    return tuple(verify(perturb(d.read(folder), mode)) for d in Degree)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--certificates", type=Path, default=ROOT)
    parser.add_argument(
        "--negative-control",
        type=Control,
        choices=list(Control),
        default=Control.NONE,
        metavar="CONTROL",
    )
    args = parser.parse_args()
    try:
        estimates = replay(args.certificates, args.negative_control)
        others = other_degrees()
    except (ValueError, OSError) as exc:
        print(f"RESULT: rejected ({exc})", file=sys.stderr)
        return 1
    for result in estimates:
        d = result.degree.value
        print(
            f"degree {d}   {result.upper}   grid {result.rounded}   "
            f"{d + 1} positive blocks, {result.entries} entries agree"
        )
    for lo, hi, value in others:
        print(f"degrees {lo}..{hi}   {value}   square below {lo}")
    print("RESULT: through 18 signs, no strict violation in degrees 6 or 8..18.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

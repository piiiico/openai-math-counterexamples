#!/usr/bin/env python3
"""Family 192. Exact bounds for degree seven on 16 to 18 signs. See PROOF.md."""

from __future__ import annotations

import argparse
import sys
from dataclasses import dataclass, replace
from enum import Enum
from fractions import Fraction as Q
from math import comb
from pathlib import Path

from cases import LIMIT, ROOT, Case, Certificate, require
from matching import match
from probes import probe


class Control(Enum):
    NONE = "none"
    OMIT_FOURIER = "omit-fourier"
    OMIT_DIFFERENCE = "omit-difference"
    FLIP_ENDPOINT = "flip-endpoint"
    REVERSE_INEQUALITY = "reverse-inequality"
    LOOSE = "loose-slack"


@dataclass(frozen=True)
class Report:
    linear: Q
    bounds: tuple[tuple[Case, Q], ...]

    def rounded(self, n: int) -> Q:
        # Both 15-sign slices bound the objective in dimension 16.
        peaks = [value for case, value in self.bounds if max(case.n, 16) == n]
        if n == 16:
            peaks.append(self.linear)
        peak = max(peaks)
        return Q(peak // Q(1, 32), 32)


def linear_bound() -> Q:
    """Expand each layer polynomial at all odd levels through seven."""
    weights = {0: -Q(171, 4400), 1: Q(43, 300), 5: Q(2457, 1100), 6: Q(91, 300)}
    for k in (1, 3, 5, 7):
        value = Q()
        for w, y in weights.items():
            p = [1]
            for i in range(16):
                sign = -1 if i < w else 1
                p = [a + sign * b for a, b in zip([*p, 0], [0, *p])]
            value += y * p[k]
        require(value == (comb(16, k) if k == 1 else 0), "linear combination")
    # The layer-zero average is +1 in this case.
    bound = weights[0] + sum(abs(y) for w, y in weights.items() if w)
    require(bound < LIMIT, "linear bound")
    return bound


def perturb(c: Certificate, control: Control) -> Certificate:
    if control is Control.OMIT_FOURIER and c.case is Case.NEGATIVE_PAIR:
        return replace(c, fourier=())
    if control is Control.REVERSE_INEQUALITY and c.case is Case.TWO_SINGLES:
        return replace(
            c,
            conditions=tuple(
                replace(x, value=-x.value) if x.order == 1 else x for x in c.conditions
            ),
        )
    if c.case is Case.SLICE_POSITIVE_PAIRS:
        if control is Control.OMIT_DIFFERENCE:
            return replace(
                c, differences=tuple(x for x in c.differences if x.order != 5)
            )
        if control is Control.FLIP_ENDPOINT:
            return replace(
                c,
                conditions=tuple(
                    replace(x, value=-x.value) if x.order == 15 else x
                    for x in c.conditions
                ),
            )
        if control is Control.LOOSE:
            # The bound becomes strictly too large while positivity is preserved.
            return replace(c, slack=c.slack + c.scale // 1000 + 1)
    return c


def replay(folder: Path = ROOT, control: Control = Control.NONE) -> Report:
    linear = linear_bound()
    bounds = []
    for case in Case:
        c = perturb(case.read(folder), control)
        bound = match(c)
        require(probe(c) == bound, "different bounds in the two calculations")
        require(bound < case.threshold, "upper bound misses the strict threshold")
        bounds.append((case, bound))
    result = Report(linear, tuple(bounds))
    require(result.rounded(16) ** 2 < 7, "square-root comparison")
    return result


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
        result = replay(args.certificates, args.negative_control)
    except (ValueError, OSError) as exc:
        print(f"RESULT: rejected ({exc})", file=sys.stderr)
        return 1
    print(f"positive origin   {result.linear}")
    for case, value in result.bounds:
        print(f"{case.value}   {value}   all 8 blocks positive in both checks")
    for n in (16, 17, 18):
        print(f"RESULT: the written reduction gives A({n},7) <= {result.rounded(n)}.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

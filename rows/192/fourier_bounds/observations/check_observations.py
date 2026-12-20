"""Replay the finite parts of the proof and compute the extremal score laws."""

import argparse
import sys
from dataclasses import replace
from enum import Enum
from fractions import Fraction as Q
from functools import partial
from math import comb

from observations import (
    CheckError,
    Observation,
    Outputs,
    ThirdTest,
    measure,
    report,
    require,
    varied_report,
)
from profiles import EXTREME, INNER, NINE, SPARE, TEN, Vector, degree_five, low_degrees


class Control(str, Enum):
    MOVE_VERTEX = "move-vertex"
    LOW_COST = "low-cost"
    SMALL_BINARY = "small-binary"
    HIGH_MULTIPLIER = "high-multiplier"


Law = tuple[tuple[Q, int], ...]


def score_law(obs: Observation) -> Law:
    counts: dict[Q, int] = {}
    for cell in obs.cells:
        mass, remainder = divmod(32 * cell.count, 1 << obs.dimension)
        require(remainder == 0, "nonintegral cell mass")
        counts[cell.mean] = counts.get(cell.mean, 0) + mass
    return tuple(sorted(counts.items()))


def extremal_law(left: Vector, right: Vector) -> Law:
    """Two exceptional profiles plus the residual monomials."""
    weights: dict[Q, int] = {}
    for q in (left, right):
        m = sum(q)
        mean = Q(sum((5 - 2 * i) * a for i, a in enumerate(q)), m)
        weights[mean] = weights.get(mean, 0) + m
    for i, (x, y) in enumerate(zip(left, right, strict=True)):
        mass = comb(5, i) - x - y
        require(mass >= 0, "incompatible profiles")
        if mass:
            s = Q(5 - 2 * i)
            weights[s] = weights.get(s, 0) + mass
    return tuple(sorted(weights.items()))


def check_witnesses(control: Control | None = None) -> list[str]:
    messages = []
    for n, cut, optimum in ((9, NINE, Q(36, 7)), (10, TEN, Q(11, 2))):
        for outputs in Outputs:

            def rule(x: int, n: int = n, outputs: Outputs = outputs) -> int:
                if control is Control.MOVE_VERTEX and x == 1:
                    return -report(x, n, outputs)
                return report(x, n, outputs)

            obs = measure(n, rule, 4 if control is Control.LOW_COST else 5)
            expected = {
                Outputs.TWO: cut.binary,
                Outputs.THREE: Q(81, 16),
                Outputs.FOUR: optimum,
            }
            require(len(obs.cells) == outputs and obs.cost == 5, "outputs or cost")
            require(obs.variance == expected[outputs], "variance")
            if n == 10 and outputs is Outputs.FOUR:
                require(
                    score_law(obs) == extremal_law(SPARE, SPARE[::-1]), "ten-sign law"
                )
            messages.append(
                f"n={n} outputs={outputs.value} cost={obs.cost} variance={obs.variance}"
            )

    for test, left, right in (
        (ThirdTest.UNANIMOUS, EXTREME, EXTREME[::-1]),
        (ThirdTest.FIXED_PAIR, INNER, EXTREME[::-1]),
        (ThirdTest.FLIPPED, INNER, INNER[::-1]),
    ):
        obs = measure(9, partial(varied_report, test=test), 5)
        law = score_law(obs)
        require(len(law) == test.value and obs.variance == Q(36, 7), "optimal law")
        require(all(c.label == 7 * c.mean for c in obs.cells), "scaled score labels")
        require(law == extremal_law(left, right), "nine-sign law")
        pairs = " ".join(f"{score}({mass})" for score, mass in law)
        messages.append(f"n=9 {test.name.lower()} score(mass/32) {pairs}")
    return messages


def replay(control: Control | None = None) -> list[str]:
    messages = check_witnesses(control)
    nine = (
        replace(NINE, binary=Q(399, 100)) if control is Control.SMALL_BINARY else NINE
    )
    ten = replace(TEN, multiplier=6) if control is Control.HIGH_MULTIPLIER else TEN
    rows = [low_degrees(d) for d in range(1, 5)] + [
        degree_five(9, nine),
        degree_five(10, ten),
    ]
    for row in rows:
        line = f"n={row.dimension} d={row.degree} profiles={row.profiles} positive={row.positive}"
        if row.degree == 5:
            line += f" shortlist={row.short_list} ordered_triples={row.triple_count}"
        messages.append(line)
    return messages


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--negative-control", choices=[c.value for c in Control])
    value = parser.parse_args().negative_control
    try:
        messages = replay(Control(value) if value else None)
    except CheckError as exc:
        print(f"RESULT: rejected ({exc})", file=sys.stderr)
        return 1
    print(*messages, sep="\n")
    print(
        "RESULT: verified the finite variance gains and profile inequalities for Family 192"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

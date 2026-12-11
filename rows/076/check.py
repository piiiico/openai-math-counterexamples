"""Replay balanced.tex lines 117–145. See README.md for source and scope."""

import argparse
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from math import comb


def square_spectrum(coefficients):
    """Convolution of integer Fourier numerators with a common denominator."""
    square = defaultdict(int)
    entries = list(coefficients.items())
    for index, (left, a) in enumerate(entries):
        for j in range(index + 1):
            right, b = entries[j]
            frequency = tuple(x + y for x, y in zip(left, right))
            square[frequency] += a * b * (1 if j == index else 2)
    return square


@lru_cache(maxsize=None)
def moment(depth, power):
    """Integrate powers directly, averaging the newest cosine first."""
    if power == 0:
        return Fraction(1)
    if depth == 0 or power % 2:
        return Fraction(0)
    total = Fraction(0)
    for q in range(0, power + 1, 2):
        # The mean of cos(t)^q is C(q,q/2)/2^q; the step adds another 2^-q.
        factor = Fraction(comb(power, q) * comb(q, q // 2), 4**q)
        mixed = sum((-1)**i * comb(q, i) * moment(depth - 1, power - q + 2*i)
                    for i in range(q + 1))
        total += factor * mixed
    return total


def replay(cosine_denominator=2):
    coefficients = {}
    denominator = 1
    old_energy = Fraction(0)
    for depth in range(1, 6):
        zero = (0,) * (depth - 1)
        square = square_spectrum(coefficients)
        defect = {s: -v for s, v in square.items()}
        defect[zero] = defect.get(zero, 0) + denominator**2
        defect_energy = Fraction(sum(v*v for v in defect.values()), denominator**4)
        scale = 2 * cosine_denominator * denominator
        updated = {s + (0,): scale * v for s, v in coefficients.items()}
        for s, v in defect.items():
            if v:
                for sign in (-1, 1):
                    updated[s + (sign,)] = v
        denominator *= scale
        energy = Fraction(sum(v*v for v in updated.values()), denominator**2)
        if energy != moment(depth, 2):
            raise ValueError(f"depth {depth}: Fourier energy {energy} != integrated {moment(depth, 2)}")
        if energy - old_energy != defect_energy / 8 or defect_energy < (1-old_energy)**2:
            raise ValueError(f"depth {depth}: energy increment or lower bound failed")
        if (0,) * depth in updated:
            raise ValueError(f"depth {depth}: nonzero constant term")
        for s, v in updated.items():
            last = next(x for x in reversed(s) if x)
            if abs(last) != 1 or updated.get(tuple(-x for x in s)) != v:
                raise ValueError(f"depth {depth}: support or conjugate symmetry failed")
        if depth >= 2 and len(updated) < 4:
            raise ValueError(f"depth {depth}: fewer than two sign pairs")
        print(f"depth={depth} frequencies={len(updated)} energy={energy}")
        coefficients, old_energy = updated, energy
    print("RESULT: Fourier support, squared norms and increments agree through depth 5")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--quarter-step", action="store_true",
                        help="negative control: replace the cosine coefficient 1/2 with 1/4")
    args = parser.parse_args()
    try:
        replay(4 if args.quarter_step else 2)
    except ValueError as error:
        parser.exit(1, f"REJECTED: {error}\n")

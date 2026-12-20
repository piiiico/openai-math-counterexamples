"""Behavior of the exact replay on the published inputs and damaged data."""

from __future__ import annotations

import unittest
from dataclasses import replace
from fractions import Fraction

from cases import Case, Invalid
from check16 import Control, replay
from matching import match
from probes import probe


class BoundsTest(unittest.TestCase):
    def test_full_replay_and_strict_rejection(self) -> None:
        result = replay()
        self.assertEqual(result.rounded, Fraction(21, 8))
        self.assertEqual(len(result.bounds), 5)
        for control in Control:
            if control is not Control.NONE:
                with self.subTest(control=control), self.assertRaises(Invalid):
                    replay(control=control)

    def test_intersection_error_invisible_to_layer_averages(self) -> None:
        c = Case.NEGATIVE_PAIR.read()
        corrupt = replace(
            c,
            triangles=tuple(
                replace(t, z=3) if (t.x, t.y, t.z) == (None, 1, 6) else t
                for t in c.triangles
            ),
        )
        # Weight-two mask 3 contains bit zero. Mask 6 does not.
        self.assertEqual(corrupt.upper_bound(), c.upper_bound())
        for check in (match, probe):
            with self.subTest(check=check), self.assertRaises(Invalid):
                check(corrupt)

    def test_slice_needs_both_endpoints(self) -> None:
        c = Case.SLICE_POSITIVE_PAIRS.read()
        missing = replace(c, conditions=tuple(t for t in c.conditions if t.order != 15))
        with self.assertRaises(ValueError):
            match(missing)


if __name__ == "__main__":
    unittest.main()

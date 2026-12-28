"""Behavioral checks for the two exact verifiers and their certificate boundary."""

from __future__ import annotations

import json
import tempfile
import unittest
from dataclasses import replace
from fractions import Fraction
from pathlib import Path

from bounds import ROOT, Degree, Invalid
from check18 import other_degrees, replay, verify
from orbits import match
from paired import probe


class BoundsTest(unittest.TestCase):
    def test_full_replay(self) -> None:
        results = {item.degree: item.rounded for item in replay()}
        self.assertEqual(
            results, {Degree.SIX: Fraction(39, 16), Degree.NINE: Fraction(3)}
        )
        covered = {k for lo, hi, _ in other_degrees() for k in range(lo, hi + 1)}
        self.assertEqual(covered | {d.value for d in results}, {6, *range(8, 19)})

    def test_same_layer_sizes_different_intersection(self) -> None:
        c = Degree.NINE.read()
        # Move both negative coordinates of mask 3 outside the support of mask 15.
        corrupted = replace(
            c,
            triangles=tuple(
                replace(t, y=48) if (t.x, t.y, t.z) == (None, 3, 15) else t
                for t in c.triangles
            ),
        )
        for check in (match, probe):
            with self.subTest(check=check), self.assertRaises(Invalid):
                check(corrupted)

    def test_grid_edge_and_invalid_integer_weights(self) -> None:
        c = Degree.NINE.read()
        loose = replace(c, upper=(385 * c.scale + 127) // 128)
        # Loosening a valid upper bound leaves both matrices positive.
        match(loose)
        probe(loose)
        damaged = (loose, replace(c, weights=Degree.SIX.read().weights))
        for trial in damaged:
            with self.subTest(trial=trial), self.assertRaises(Invalid):
                verify(trial)

    def test_boolean_is_not_an_integer_multiplier(self) -> None:
        name = "degree_6.json"
        data = json.loads((ROOT / name).read_bytes())
        data["integer_weights"]["pair"] = True
        with tempfile.TemporaryDirectory() as path:
            (Path(path) / name).write_text(json.dumps(data))
            with self.assertRaises(Invalid):
                replay(Path(path))


if __name__ == "__main__":
    unittest.main()

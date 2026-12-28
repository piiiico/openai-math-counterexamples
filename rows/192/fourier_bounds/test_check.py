"""Run from the packet directory with python3 -m unittest."""

from __future__ import annotations

import tempfile
import unittest
from dataclasses import replace
from fractions import Fraction
from pathlib import Path

from bounds import Certificate, Invalid, verify
from check import FILES, TARGETS, grid_floor
from expand import verify_expansion


class BoundsTest(unittest.TestCase):
    def test_exact_bound_and_threshold(self) -> None:
        for target in TARGETS:
            with self.subTest(target=target):
                c = target.read(FILES)
                bound = verify_expansion(c)
                self.assertEqual(verify(c), bound)
                self.assertEqual(grid_floor(c.d, bound), target.ceiling)

        # A value exactly on the next step cannot be rounded down.
        self.assertEqual(grid_floor(5, Fraction(9, 4)), Fraction(9, 4))

    def test_wrong_intersection_same_layer_sizes(self) -> None:
        # A radial check would miss this mutation. Both masks have weight 8
        # but the latter includes all three coordinates of the adjacent mask.
        c = Certificate.load(FILES / "n13_d5.json")
        changed = replace(
            c,
            triangles=tuple(
                replace(t, z=255) if (t.x, t.y, t.z) == (None, 7, 2040) else t
                for t in c.triangles
            ),
        )
        for replay in (verify_expansion, verify):
            with self.subTest(replay=replay), self.assertRaises(Invalid):
                replay(changed)

    def test_ambiguous_scale_rejected(self) -> None:
        # A first-key-wins and a last-key-wins reader must see the same proof.
        data = (FILES / "n13_d5.json").read_bytes()
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "cert.json"
            path.write_bytes(b'{"scale":1,' + data[1:])
            with self.assertRaises(Invalid):
                Certificate.load(path)


if __name__ == "__main__":
    unittest.main()

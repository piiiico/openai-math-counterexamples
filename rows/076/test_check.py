import subprocess
import sys
import unittest
from fractions import Fraction
from pathlib import Path

from check import moment, square_spectrum


class BalancedRecursionTests(unittest.TestCase):
    def test_base_and_cosine_moments(self):
        self.assertEqual(moment(0, 0), 1)
        self.assertEqual(moment(0, 2), 0)
        self.assertEqual(moment(1, 3), 0)
        self.assertEqual(moment(1, 4), Fraction(3, 128))

    def test_signed_convolution(self):
        self.assertEqual(square_spectrum({(-1,): -2, (1,): 3}),
                         {(-2,): 4, (0,): -12, (2,): 9})

    def test_replay_and_control(self):
        row = Path(__file__).resolve().parent
        for args, expected in (([], 0), (["--quarter-step"], 1)):
            run = subprocess.run([sys.executable, "-O", str(row / "check.py"), *args],
                                 capture_output=True, text=True)
            self.assertEqual(run.returncode, expected, run.stderr)
            if expected == 0:
                self.assertEqual(run.stdout, (row / "output.txt").read_text())
            else:
                self.assertIn("Fourier energy 1/32 != integrated 1/8", run.stderr)


if __name__ == "__main__":
    unittest.main()

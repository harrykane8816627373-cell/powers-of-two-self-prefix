import json
from fractions import Fraction as F
from unittest import TestCase

from cert import Unresolved
from dual_bounds import ONE
from phase_radius import (GRID, MARGIN, bracket, first_weight, scaled_sine,
                          snapshot, threshold)
from residual_bands import matrix, phases, weight
from study import DATA


class PhaseRadiusTests(TestCase):
    def test_sine_ratio(self):
        for N in (1 << 12, 1 << 22):
            for t in (ONE/256, ONE/120, ONE/100):
                a, b = weight(32*N, t/N), first_weight(t, N)
                self.assertLessEqual(max(a.lo, b.lo), min(a.hi, b.hi))
            edge = threshold(N)
            self.assertTrue((scaled_sine(ONE*edge/GRID, N)-1).positive())
            self.assertTrue((1-scaled_sine(ONE*(edge-1)/GRID, N)).positive())

    def test_separation_is_required(self):
        with self.assertRaises(Unresolved):
            bracket(22, [ONE*5, -ONE*5])

    def test_full_displaced_matrix(self):
        _, ts = phases(22)
        row = json.loads((DATA/"phase_radius.jsonl").read_text(
            encoding="utf-8").splitlines()[0])
        N = 1 << 22
        for key, target in (("hole", False), ("witness", True)):
            b = ONE*(row["sign"]*row[key])/(N*GRID)
            diag, re, im = matrix([t-b for t in ts], 32*N)
            eigen = diag+(re**2+im**2).sqrt()
            self.assertEqual(eigen.positive(), target)
            if target:
                self.assertTrue((MARGIN*eigen-1).positive())

    def test_two_precisions(self):
        saved = (DATA/"phase_radius.jsonl").read_text(encoding="utf-8")
        self.assertEqual(saved, snapshot())
        self.assertEqual(saved, snapshot(True))
        for row in map(json.loads, saved.splitlines()):
            self.assertLess(row["hole"], row["witness"])
            if row["j"] >= 51:
                self.assertLess(row["witness"]**58, GRID**58*2**(row["j"]*19))

    def test_dual_exponents(self):
        x = F(10, 29)
        self.assertEqual((1+x)/2, F(39, 58))
        self.assertEqual(-F(1, 2)+3*x/2+(1-4*x)/22, 0)
        self.assertLess(38*F(3, 8), 15)
        self.assertEqual(4*F(39, 58)-3, -F(9, 29))
        self.assertEqual(2*F(39, 58)-F(3, 2), -F(9, 58))
        self.assertEqual((F(19, 58)+F(3, 10))/2, F(91, 290))

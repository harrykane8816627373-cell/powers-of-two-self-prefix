import unittest
from fractions import Fraction as F

from cert import Logs
from single_height import budget, enclosure, rows, unit_test


class HeightTests(unittest.TestCase):
    def test_balanced_budget(self):
        for j in (10, 20, 30, 60, 120):
            N = 1 << j
            for B in (1, 10, 100, 1 << (j//4)):
                q = budget(N, B)
                self.assertLessEqual(q**6*B**2, N**5)
                self.assertGreater((q+1)**6*B**2, N**5)

    def test_cubic_and_tail_against_direct_logs(self):
        logs = Logs(224)
        for r in rows():
            k, m = r["k"], r["m"]
            exact = (logs.two*k - logs.ten*m - logs.ln(k))*k
            for B in (1, 10):
                direction, heights, poly, tail = enclosure(k, m, logs, B)
                self.assertLessEqual(poly[0], F(exact.lo, logs.S))
                self.assertGreaterEqual(poly[1]+tail, F(exact.hi, logs.S))
                if B == 1:
                    self.assertTrue(-F(1, 2) < heights[0] <= heights[1] < F(1, 2))
                    self.assertEqual(unit_test(poly, tail, k),
                                     "yes" if k == r["floor_Y"] else "no")

    def test_ambiguous_endpoints(self):
        self.assertEqual(unit_test((F(-1, 9), F(0)), F(1, 9), 100), "unknown")
        self.assertEqual(unit_test((F(99, 100), F(1)), F(0), 100), "unknown")
        self.assertEqual(unit_test((F(1), F(1)), F(0), 100), "no")

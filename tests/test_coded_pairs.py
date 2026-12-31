import unittest
from fractions import Fraction as F

from cert import I, Unresolved
from coded_pairs import EXAMPLES, divide, magnitude, neighbor, run


class DirectionPairTests(unittest.TestCase):
    def test_orientation(self):
        for q in (32, 256, 1024):
            for p in range(1, q, 2):
                den, other = neighbor(q, p)
                self.assertTrue(q < den < 2*q)
                self.assertEqual(other*q-p*den, 1)
                for n, m in ((1542, 461), (77075, 23197)):
                    label, second = q*m-p*n, den*m-other*n
                    self.assertEqual((den*label-q*second, other*label-p*second), (n, m))

    def test_signed_division(self):
        for a in (I(-91, -44), I(-37, 2), I(54, 83)):
            z = divide(a, I(71, 79), 256)
            for n in range(a.lo, a.hi+1):
                for d in range(71, 80):
                    self.assertTrue(z.lo <= F(256*n, d) <= z.hi)
                self.assertTrue(magnitude(a).lo <= abs(n) <= magnitude(a).hi)
        with self.assertRaises(Unresolved):
            divide(I(1, 1), I(0, 1), 256)

    def test_multiplicity(self):
        for j, n, m in EXAMPLES[:3]:
            row = run(j, n, m)
            self.assertEqual(row, run(j, n, m, True))
            self.assertEqual(row["last"]-row["first"], 2*(row["count"]-1))
            self.assertLessEqual(abs(row["count"]-row["lead_floor"]), 1)
        self.assertEqual(run(*EXAMPLES[0])["count"], 59239095)
        with self.assertRaises(ValueError):
            run(10, 1543, 461)

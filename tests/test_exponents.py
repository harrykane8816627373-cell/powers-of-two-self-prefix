"""Exact arithmetic checks of parameter choices, not proofs of the estimates."""
from fractions import Fraction as F
from unittest import TestCase


class Parameters(TestCase):
    def test_two_cases(self):
        a, b = F(5, 13), F(4, 13)
        self.assertEqual((1-a)/2, b)
        self.assertEqual((1+3*a)/7, b)
        self.assertEqual((1+3*a-7*b)/6, 0)
        self.assertEqual((6*a-1-5*b)/6, -F(1, 26))
        self.assertEqual(4*b-1, F(3, 13))
        self.assertLess(1-3*F(3, 10)-b, 0)
        self.assertLess(27*a-12, 0)

    def test_cross_line_parameters(self):
        c, a = F(265, 394), F(191, 394)
        self.assertEqual(3*c/2-1, F(7, 788))
        self.assertEqual(3*c/2-1, (4*c+2*a-F(7, 2))/18)
        self.assertEqual(3*c/2-1, (4*c-5*a)/30)
        self.assertLess(F(181, 120)*c-1-F("0.45")/24, 0)
        self.assertLess(9*c/7-1+F("1.8")/14, 0)
        self.assertLess(F("0.02")-20*(F("0.68")-c), 0)
        self.assertLess(F("0.341")-(1-c), F("0.014"))
        self.assertLess((F("1.001")-(1-c)-3*F("0.31"))/6, -F("0.04"))
        for x in (a, F(1, 2)):
            for h in (F("0.66"), F("0.68")):
                r, l, d = h+x-1, h-x, 2*h-1
                delta = (h-2*r-3*d/2)/18
                u = -4*delta-d/2
                self.assertTrue(-F("0.013") <= delta <= -F("0.006"))
                self.assertGreaterEqual(r, F("0.144"))
                self.assertLessEqual(l, F("0.196"))
                self.assertGreaterEqual(u+r, F("0.009"))
                self.assertLess(max(u, -4*delta-r), 0)
                self.assertGreaterEqual(h-2*r-l, F("0.14"))
                self.assertEqual(h-6*delta+u-2*r-d, 8*delta)
                self.assertLessEqual(max(-l, -r, -(h-2*r-l)), 8*delta)

import json
from fractions import Fraction as F
from unittest import TestCase

from frequency_lines import (DIRECTIONS, OFFSETS, certificate, direct,
                             filtered, particular, rows)
from study import DATA


class FrequencyLineTests(TestCase):
    def test_sharp_window(self):
        j = 10
        N = 1 << j
        brute = {(n, n+d)
                 for d in range(N//4, N//4+5) if N < 4*d and 512*d < 129*N
                 for n in range(N//2, 2*N-d)
                 if 25*n*(n+1) < 16*(n+d)*(n+d+1)
                 and 512**2*(n+d)*(n+d+1) < 641**2*n*(n+1)}
        self.assertEqual({(n, l) for n, l, *_ in rows(j)}, brute)

    def test_residue_filter(self):
        _, _, x, y, _ = next(rows(10))
        for r, s in (*DIRECTIONS, (3, -5), (3, -1)):
            p, q = particular(r, s)
            self.assertEqual(s*p-r*q, 1)
            for L in (2, 5, 8):
                for h, entry in zip(OFFSETS, filtered(L, x, y, r, s), strict=True):
                    for a, b in zip(entry, direct(L, x, y, r, s, h), strict=True):
                        self.assertLessEqual(max(a.lo, b.lo), min(a.hi, b.hi))
        for pair in ((1, -1), (1, 0), (0, 1), (2, 4)):
            with self.assertRaises(ValueError):
                particular(*pair)

    def test_integer_charts(self):
        alpha = F(30103, 100000)  # Formal substitution in a rational identity.
        for r, s in (*DIRECTIONS, (3, -5), (3, -1)):
            p0, q0 = particular(r, s)
            for h in (-8, -1, 0, 1, 7):
                p, q = 37*r+h*p0, 37*s+h*q0
                g = F(p, r)
                for i in range(-4, 5):
                    b, A = divmod(i, r)
                    j = 3*i+2
                    d = r*(j-s*b)-s*A
                    v = g*alpha-b-F(A, r)
                    self.assertEqual(p*alpha-i, r*v)
                    self.assertEqual(q*alpha-j, s*v-(d+h*alpha)/r)
                    self.assertEqual(p*j-q*i, d*g+F(h*i, r))
                    self.assertEqual(q*(p*alpha-i)-p*(q*alpha-j), p*j-q*i)

    def test_discriminant(self):
        for r, s in (*DIRECTIONS, (1, -1), (3, -5), (0, 1), (8, -1)):
            for u, X, Y in ((2, 4, 5), (-3, -1, -2), (1, 2, 3)):
                A = F(r+s, u*u)
                C = -(r*X**2+s*Y**2)
                D = 2*u*(r*X**3+s*Y**3)
                delta = (A*D)**2+4*A*C**3
                bracket = r*X**3*(X+2*Y)+s*Y**3*(Y+2*X)
                self.assertEqual(delta, 4*A*r*s*(X-Y)**2*bracket)
        self.assertGreater(F(39, 58)-F(1, 6), F(1, 2))
        self.assertLess(2*F(1, 6), F(39, 58))

    def test_snapshot(self):
        lines = (DATA/"frequency_lines.jsonl").read_text(encoding="utf-8")
        for row in map(json.loads, lines.splitlines()[:2]):
            for refine in (False, True):
                self.assertEqual(certificate(row["j"], refine), row)

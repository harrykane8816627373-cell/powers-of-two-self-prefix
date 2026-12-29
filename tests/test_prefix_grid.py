from collections import Counter
from fractions import Fraction
from math import gcd
from unittest import TestCase


class SingleGridTests(TestCase):
    def test_even_grid_alias(self):
        # Formal coefficients of e(-j/L), using representatives 0,...,L-1.
        # Summing alternating characters over the whole grid yields one
        # complete subgroup sum, zero unless the subgroup has size one.
        for L in range(2, 60, 2):
            for d in range(-2*L, 2*L+1):
                full = Counter((t*(L//2-d)) % L for t in range(L))
                step = gcd(L//2-d, L)
                self.assertEqual(full, Counter({u: step for u in range(0, L, step)}))
                if abs(d)*2 < L:
                    self.assertNotEqual(step, L)
                if d == L//2:
                    self.assertEqual(full, {0: L})

    def test_removed_row_and_diagonal(self):
        # Compare the full real grid coefficients modulo L with the
        # predicted signs before evaluating roots of unity.
        for L in (4, 6, 8, 10, 12):
            for q, p in ((2, 1), (3, 2), (6, 5), (7, 3)):
                unit = next((a, b) for a in range(L) for b in range(L)
                            if (q*b-p*a) % L == 1)
                a, b = unit
                line = {(t*q % L, t*p % L): t for t in range(L)}
                self.assertEqual(len(line), L)
                for cut in (0, L//2):
                    for x in range(L):
                        for y in range(L):
                            # Orthogonality in the row parameter. The -L
                            # row has phases x*w2-y*w1, with w=cut*unit+r*(q,p).
                            step = gcd(x*p-y*q, L)
                            phases = Counter((x*(cut*b+r*p)-y*(cut*a+r*q)) % L
                                             for r in range(L))
                            self.assertEqual(phases, Counter({
                                (cut*(x*b-y*a)+k) % L: step for k in range(0, L, step)}))
                            if (x, y) in line:
                                t = line[x, y]
                                self.assertEqual(phases, {t*cut % L: L})
                                self.assertEqual((q*y-p*x) % L, 0)
                            else:
                                self.assertLess(step, L)

    def test_band_margins(self):
        self.assertGreater(Fraction(51, 20)*Fraction(396, 1000), 1)
        self.assertLess(Fraction(46, 1000)*Fraction(51, 20), Fraction(12, 100))
        self.assertLess(Fraction(12, 100), Fraction(1, 8))
        self.assertLess(Fraction(112, 100)*Fraction(44, 100)*Fraction(9, 100)**2/2,
                        Fraction(21, 10000))

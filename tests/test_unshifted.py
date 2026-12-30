"""Finite algebra checks for the unshifted proof, without floating point."""
import unittest
from fractions import Fraction
from itertools import product

from separation import compare, energy, scan


def weight10(j):
    """Ten times b_j. All comparisons in (2) are made as integers."""
    p = 1
    while p < (1 << (j-2)):
        p *= 10
    return 13 if p < (1 << (j-1)) else 10


def direct(entries, last):
    """Return L, W and norm plus signed mean in the unit sign model."""
    size = 1 << last
    linear = [0] * size
    rational = [0] * size
    radical = [0] * size
    for n, error in entries:
        j = n.bit_length()-1
        sign = 1 if error == 0 else -1
        step = 1 << (last-j)
        cells = radical if j % 2 else rational
        for i in range(n*step-size, (n+1)*step-size):
            linear[i] += sign * (1 << j)
            cells[i] += sign * weight10(j) * (1 << (j//2))
    x = y = 0
    for a, b in zip(rational, radical):
        if compare(a, b) > 0:
            x += a*a+2*b*b
            y += 2*a*b
    positive = sum(max(0, v) for v in linear)
    excess = sum(abs(v) for v in linear)+sum(linear)
    return (Fraction(positive, size),
            (Fraction(x, 100*size), Fraction(y, 100*size)),
            Fraction(excess, size))


class UnshiftedTests(unittest.TestCase):
    def test_two_children(self):
        pairs = [(e, f) for e, f in product(range(2), range(4))
                 if 3*(e-1) == f-2]
        self.assertEqual(pairs, [(1, 2)])
        self.assertEqual(pairs[0][1]//2, pairs[0][0])
        self.assertEqual(1-Fraction(1,2)-sum(Fraction(1,1 << r)
                         for r in range(3,18)), Fraction(1,4)+Fraction(1,1 << 17))

    def test_weight_rule(self):
        boosted = [j for j in range(2, 2001) if weight10(j) == 13]
        self.assertTrue(all(v-u >= 3 for u,v in zip(boosted,boosted[1:])))
        for d in range(1, 600):
            ten = 10**d
            j = ten.bit_length()+1
            self.assertEqual([weight10(t) for t in range(j-2,j+1)], [10,10,13])
        # Enlarging the window by 10 percent assigns two consecutive boosts.
        for j in [11,12]:
            self.assertTrue(9*(1 << (j-2)) <= 10000 <= 11*(1 << (j-1)))
        self.assertEqual((weight10(11),weight10(12)), (13,10))

    def test_margins(self):
        # 200 times the four squared margins including the available lengths.
        for x, y in [(50,0), (369,-260), (150,-100), (228,-160)]:
            self.assertGreater(compare(x-1,y),0)
        # (13/10)^2 (2+sqrt(2))^2 < 20.
        self.assertGreater(compare(2000-169*6, -169*4),0)

    def test_triple(self):
        # Synthetic signs. These integers are not asserted to be near points.
        entries = [(1000,-1), (2001,-1), (4002,0)]
        self.assertEqual(energy(entries, 0, 11), (0,0))
        self.assertEqual(direct(entries,11),
                         (Fraction(1,4), (Fraction(114,100), Fraction(-80,100)),
                          Fraction(1,2)))
        for errors in product([0,1],repeat=3):
            entries = list(zip((1000,2001,4002), errors))
            L, (x,y), excess = direct(entries,11)
            hits = errors.count(0)
            self.assertEqual(2*L, excess)
            self.assertTrue(Fraction(hits,4) <= L <= hits)
            self.assertGreaterEqual(compare(200*x-hits,200*y),0)
            self.assertGreaterEqual(compare(20*hits-x,-y),0)

    def test_finite_window(self):
        for keep in (36,54):
            entries = scan(8,10,32,keep)
            self.assertEqual([n for n,e in entries if e == 0], [1542])
            self.assertEqual(direct(entries,10), (1,(1,0),2))


if __name__ == "__main__":
    unittest.main()

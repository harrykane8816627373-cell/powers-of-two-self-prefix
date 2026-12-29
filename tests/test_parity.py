import unittest
from fractions import Fraction as F
from math import comb

from cert import Logs, Scale, Unresolved
from layers import domain
from parity import Window, component, scan


def direct(s, h, ell):
    """Test the two logarithms separately on every nonzero grid residue."""
    residue = -s.inv*h % s.q
    den = 2*ell
    total = 0
    # Only used for q=10. Enclose the whole right-root window, including 3X+1.
    for r in range(2*s.x//s.q-1, (3*(s.x+1)+1)//s.q+1):
        for j in range(1, den):
            num = den*(residue+s.q*r)+s.q*j
            if not s.g(h, num, den).positive():
                continue
            excess = s.l.ln(num+den, den)*(s.q*den) + s.l.ten*(h*den)-s.L*num
            if excess.positive():
                total += 1 if j % 2 else -1
    return total


class ParityTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.logs = Logs(192)
        cls.first = Scale(cls.logs, 3, 10)
        cls.second = Scale(cls.logs, 59, 196)

    def test_nonzero_samples(self):
        a, b = domain(self.first)
        for h in range(a, b+1):
            w = component(self.first, h)
            for ell in [1, 2, 7]:
                self.assertEqual(w.punctured(ell), direct(self.first, h, ell))

    def test_aggregate_false_positive(self):
        a, b = domain(self.first)
        windows = [component(self.first, h) for h in range(a, b+1)]
        self.assertEqual([w.count(1) for w in windows], [0, 0, 0])
        self.assertEqual([w.punctured(7) for w in windows], [1, 1, 1])
        self.assertEqual(scan(self.first, 7)["first_aggregate_L"], 14)

    def test_hit_delay(self):
        w = component(self.second, -777)
        self.assertEqual(w.count(1), 1)
        self.assertEqual(196*(1+w.floors(1)[0])+(-self.second.inv*(-777)) % 196,
                         113939)
        self.assertEqual(next(2*i for i in range(1, 2206)
                              if w.punctured(i) == 2), 4410)

    def test_floor_difference_and_cubic(self):
        for a in range(-25, 25):
            for length in (1, 10, 20):
                w = Window(a*100, (a+length)*100, 2300)
                for ell in range(1, 12):
                    t = w.punctured(ell)
                    self.assertEqual(t, w.count(2*ell)-2*w.count(ell)+w.count(1))
                    self.assertLessEqual(abs(t-w.count(1)), 1)
                    self.assertEqual(t**3-t, 6*(t == 2))

    def test_unknown_is_not_a_miss(self):
        with self.assertRaises(Unresolved):
            Window(1, 3, 7).punctured(2)
        with self.assertRaises(Unresolved):
            Window(4, 11, 7)
        with self.assertRaises(ValueError):
            Window(1, 2, 7).punctured(0)

    def test_dyadic_misses(self):
        for depth in range(1, 6):
            size = 1 << depth
            # One representative inside each pair of binary cells.
            pairs = (Window(-4*i-2, 4*j+1, 4*size)
                     for i in range(size) for j in range(size) if i+j < size)
            for w in pairs:
                for j in range(depth):
                    l = 1 << j
                    left = (-w.a-1)*l % w.den
                    right = w.b*l % w.den
                    self.assertEqual(w.punctured(l) == 2,
                                     min(left, right) >= w.den//2)
            self.assertEqual(sum(not (i & j) for i in range(size)
                                 for j in range(size)), 3**depth)

    def test_local_interpolation(self):
        for n in range(1, 11):
            for degree in range(2*n+1):
                val = sum((-1)**(j+1)*comb(2*n, n+j) *
                          (j**degree+(-j)**degree) for j in range(1, n+1))
                if degree < 2*n:
                    self.assertEqual(val, comb(2*n, n)*(degree == 0))
                else:
                    self.assertNotEqual(val, 0)

    def test_nearest_and_next_nearest(self):
        # Endpoints have strict brackets in units of 1/(100*L).
        L = 12
        for i in range(5, 400, 10):
            for j in range(5, 400-i, 10):
                w = Window(-i-1, j, 100*L)
                self.assertEqual(w.punctured(L//2) == 2,
                                 100 < min(i, j) and max(i, j) < 200)
                if i+j+2 < 300:
                    self.assertEqual(w.punctured(L//2) == 2, min(i, j) > 100)
        self.assertEqual(Window(-131, 220, 100*L).punctured(L//2), 1)

    def test_fixed_grid_margins(self):
        t = self.logs.ten
        lo, hi = F(self.logs.S, t.hi), F(self.logs.S, t.lo)
        for level, bound in [(70, 1160), (80, 1330), (88, 1469)]:
            self.assertGreater(4*lo*F(level, 1000)/F("1.04"), F(bound, 10000))
        self.assertLess(4*hi*F("1.12")*F(".09")/F("1.005")**2, F(".174"))
        self.assertGreater(lo/F("1.04"), F(".416"))
        self.assertLess(hi/F("1.005"), F(".434"))
        self.assertLess(F(".434")/F(".146"), 3)
        self.assertGreater(F(".416")/F(".175"), 2)
        self.assertLess(F(".434")/F(".115"), 4)

    def test_all_scale_margins(self):
        slope = F(1, 64)+F(32, 8192)
        self.assertLess(slope, F(".020"))
        self.assertLess(5*slope*8, F(".80"))
        self.assertLess(slope*2*64/2**18 + F(2*64, 1000), 1)
        self.assertGreater(5*F(".21"), 1)
        self.assertLess(5*F(".22"), F(3, 2))
        self.assertEqual((F(1, 16)-F(1, 31))/2, F(15, 992))

    def test_covariance_integral(self):
        # Integrate the two centered step functions by their common refinement.
        from math import gcd
        for a in range(1, 16):
            for b in range(1, 16):
                size = 2*a*b
                product = sum((-1)**(j//a+j//b) for j in range(size))
                h = gcd(a, b)
                expected = F(h*h, 4*a*b) if (a*b//(h*h)) % 2 else 0
                self.assertEqual(F(product, 4*size), expected)


if __name__ == "__main__":
    unittest.main()

import json
import unittest
from fractions import Fraction as F
from math import comb

from cert import Unresolved
from sample_bias import DATA, blocks, bracket, decimal_powers, endpoint_ratio, margins, probes


class SampleBiasTests(unittest.TestCase):
    def test_ratio_uses_only_shifted_nodes(self):
        for x in [7, 19, 91]:
            for d in [3, 5, 7]:
                for side in [1, -1]:
                    # Raise the shifted product to L so fractional powers disappear.
                    value = F(1)
                    for l in range(1, d+1):
                        s = x*8+side*l
                        node = F(2**s)/F(s, 8)**8
                        value *= node**((-1)**(l+1)*comb(d,l))
                    self.assertEqual(value, (2**x*F(*endpoint_ratio(x, d=d, side=side)))**8)
                    self.assertEqual(F(*endpoint_ratio(x, d=d, side=side)) < F(1,x), side == 1)
        with self.assertRaises(ValueError):
            endpoint_ratio(5, d=4)

    def test_low_order_misses(self):
        power = (2**1542, 2**1542, 0)
        self.assertEqual(probes(1542, power, q=601)[3:], (0,1))
        self.assertEqual(probes(1542, power, q=801)[3:], (-1,1))
        self.assertEqual(probes(1542, power, q=801, d=5)[3:], (1,1))

    def test_decimal_interval(self):
        for n,(lo,hi,shift) in decimal_powers(4032,36):
            self.assertLessEqual(lo*10**shift,1 << n)
            self.assertGreaterEqual(hi*10**shift,1 << n)
        with self.assertRaises(Unresolved):
            bracket(99,101,0,(1,1))
        with self.assertRaises(Unresolved):
            bracket(199,200,0,(1,1),True)
        self.assertEqual(bracket(200,200,0,(1,1),True), (2,0))

    def test_arc_and_direct(self):
        rows = [json.loads(s) for s in (DATA/"sample_bias.jsonl").read_text().splitlines()]
        self.assertEqual(list(blocks(10,48)),rows[:9])
        for row in rows:
            self.assertEqual(row["arc_ref"],row["arc"])
            self.assertEqual(row["start"]+row["arc"]-row["end"],len(row["hits"]))
            self.assertEqual(row["inner"],row["outer"])
            self.assertEqual(row["unresolved_bins"],0)
        for n in range(4,2049):
            y = 2**n
            m = 0
            while y >= 10*n:
                y //= 10
                m += 1
            left, right, digit, low, high = probes(n, (2**n,2**n,0))
            self.assertEqual((left, left-right, digit), (m, int(y == n), int(y < 2*n)))
            self.assertEqual(low,high)

    def test_savings(self):
        self.assertEqual(list(margins()), [(6,-F(621,124000),-F(2079,496000)),
                                          (4,-F(19,4000),-F(969,28000))])
        self.assertEqual(F(267,400)-F(2,3),F(1,1200))
        self.assertEqual(F(267,400)*F(3,2)-1-F(15,10000),-F(1,4000))

    def test_shifted_stationary_point(self):
        # Parametrize v by v_t to keep both exact rationals.
        for N in [64, 1024, 1048576]:
            for vt in [F(1,2), F(1), F(3,2)]:
                for t in [F(0), F(1,3), F(3,4), F(1)]:
                    h = F(1,N)
                    v = 1/((1-t)/vt+t/(vt+h))
                    self.assertTrue(v-h <= vt <= v)
                    self.assertEqual(vt**2+(h-v)*vt, v*h*(1-t))

    def test_fourier_matrix_orientation(self):
        # Fourth roots of unity are exact here. A rank-one term has eigenvalue d.
        for d in range(2,16):
            for phase in [1, 1j, -1, -1j]:
                z = [phase**(-r) for r in range(d)]
                result = [sum(phase**(l-a)*z[l] for l in range(d)) for a in range(d)]
                self.assertEqual(result, [d*x for x in z])
                self.assertEqual(sum(abs(x)**2 for x in z),d)

    def test_fejer_off_diagonal_norm(self):
        # All coefficients are Gaussian integers of small magnitude.
        for d in range(3,24):
            for atoms in [[(1j,3)], [(1,2),(-1,1),(-1j,4)], [(1,1),(1,2)]]:
                coeff = {r:sum(b*t**r for t,b in atoms) for r in range(1-d,d)}
                square = lambda y: int((y*y.conjugate()).real)
                lhs = sum((d-abs(r))*square(c) for r,c in coeff.items())
                rhs = sum(b*c*square(sum((t*u.conjugate())**s for s in range(d)))
                          for t,b in atoms for u,c in atoms)
                self.assertEqual(lhs,rhs)
                self.assertGreaterEqual(lhs,d*d*sum(b*b for _,b in atoms))
                for R in range(d-1):
                    tail = 2*sum((d-r)*square(coeff[r]) for r in range(R+1,d))
                    self.assertEqual(tail,sum(square(coeff[l-a]) for a in range(d)
                                              for l in range(d) if abs(l-a)>R))
                    self.assertLessEqual(lhs-tail,
                        (2*R+1)*d*len(atoms)*sum(b*b for _,b in atoms))


if __name__ == "__main__":
    unittest.main()

import json
from fractions import Fraction as F
from itertools import product
from unittest import TestCase

from doubling import (DATA, N, S, U, MODULI, crossing_row, fifth_root, grid_rows,
                      parity, ray_row)
from moduli import wedge


def bitpair(index):
    return index & 1, index >> 1


class DoublingTests(TestCase):
    def test_parity_transform_integer_coefficients(self):
        # Compare all coefficients in the formal group ring before taking
        # roots of unity. Multiplication by -1 adds M/2 to an exponent.
        bits = list(product(range(2), repeat=2))
        for M in (4, 6, 8, 10):
            for J, K in product(bits, repeat=2):
                for a, b, c, d in product(range(M), repeat=4):
                    x, y = (a, b), (c, d)
                    v = (a-M//2*J[0], b-M//2*J[1])
                    w = (c-M//2*K[0], d-M//2*K[1])
                    power = (M//2*wedge(J, K)+wedge(bitpair(parity(x)), K)
                             +wedge(J, bitpair(parity(y))))
                    self.assertEqual((wedge(v,w)-wedge(x,y)-M//2*power) % M, 0)

    def test_odd_pairs_differentiate_half_lifts(self):
        pairs = [(1,2), (2,3), (3,1)]
        for i in range(4):
            for amplitude in (-13,0,17):
                vals = []
                for a,b in pairs:
                    v,w = bitpair(a),bitpair(b)
                    self.assertEqual(wedge(v,w) % 2,1)
                    vals.append(amplitude*(-1)**(wedge(bitpair(a ^ b),bitpair(i)) % 2))
                value = max(0,min(vals))-max(0,-max(vals))
                self.assertEqual(value, amplitude if i == 0 else 0)
        for a,b in ((1,2),(2,3),(1,3)):
            self.assertTrue(any(all(wedge(bitpair(k),bitpair(i)) % 2 == 1
                                    for k in (a,b)) for i in range(1,4)))

    def test_finite_grid_snapshot(self):
        data = [json.loads(s) for s in (DATA/"doubling.jsonl").read_text().splitlines()]
        self.assertEqual(list(grid_rows(320)),data[:4])
        self.assertEqual([r["L"] for r in data[:4]],[L for L in MODULI for _ in range(2)])
        for r in data[:4]:
            self.assertTrue(all(part["origin"] == 0 for part in r["grids"]))
            self.assertTrue(r["total"][0] > 0)
            self.assertTrue(any(b < 0 for _,b in r["odd"]))
            self.assertTrue(any(a > 0 for a,_ in r["odd"]))
        for r in data[4:9]:
            self.assertEqual(crossing_row(r["j"],320),r)
        self.assertEqual(len(data),14)
        for r in data[9:]:
            self.assertEqual(ray_row(r["j"],320),r)
            self.assertEqual(r["q"],16 << r["j"])
            self.assertEqual(r["p"] % 2,1)
            self.assertGreaterEqual(sum(r["quarters"][1:3]),2)
            self.assertLessEqual(sum(r["quarters"]),9)
        self.assertTrue(U.lo**5 <= N*S**5 < U.hi**5)
        for k in (1,5,100,10**30):
            self.assertEqual(fifth_root(k**5),k)
            self.assertEqual(fifth_root((k+1)**5-1),k)

    def test_fejer_doubling_and_deletion(self):
        # Rational turns modulo 4 give exact integer Fourier norms.
        def square(r, weights):
            a,b = 0,0
            for t,w in enumerate(weights):
                x,y = ((1,0),(0,1),(-1,0),(0,-1))[t*r % 4]
                a,b = a+x*w,b+y*w
            return a*a+b*b

        def kernel(d, t):
            return F(square(t, [1]*d),d*d)

        def band(d, weights, cut):
            return sum(F(d-abs(r),d*d)*square(r,weights)
                       for r in range(1-d,d) if abs(r)>cut)

        for weights in ([1,1,1,1],[3,0,2,5],[0,4,0,0]):
            for D in (3,4,7,8,16):
                G = band(D,weights,-1)
                G2 = band(2*D,weights,-1)
                self.assertGreaterEqual(G2,sum(x*x for x in weights))
                drop = sum(x*y*kernel(D,i-k)*F(1-(1,0,-1,0)[D*(i-k)%4],2)
                           for i,x in enumerate(weights) for k,y in enumerate(weights))
                self.assertEqual(G-G2,drop)
                for cut in (0,1):
                    returned = sum(F(2*D-3*abs(r),4*D*D)*square(r,weights)
                                   for r in range(-cut,cut+1))
                    self.assertEqual(band(2*D,weights,cut)-band(D,weights,cut),
                                     returned-drop)
        self.assertGreater(band(16,[1,1,1,1],1),band(8,[1,1,1,1],1))

    def test_exponents(self):
        self.assertLess(-F(1,4)+F(7,48),-F(1,12))
        self.assertLess((F(11,6)+F(7,6))/16+F(1,50)-F(5,8),-F(1,12))
        self.assertLess(1+F(1,7)+F(7,48),F(4,3))
        self.assertLess(F(7,8)+F(1,20),F(15,16))
        self.assertLess(F(4,5)+F(1,16),1)
        self.assertLess(1+F(1,4)+2*F(1,32),F(11,8))
        self.assertLess(F(23,16)+F(1,2),2)
        self.assertLess(-1+F(6,100)-4,-F(49,10))
        self.assertEqual(2+2*(4-F(1,2)),9)
        self.assertEqual(2+2*(F(4,5)-F(7,32)),F(253,80))

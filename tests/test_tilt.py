import json
from fractions import Fraction as F
from math import gcd
from unittest import TestCase

from tilt import DATA, LAYERS, ORDER, correction, dyadic, progression


class TiltTests(TestCase):
    def test_integer_moments(self):
        for n in (1,4,29):
            for start, step in ((0,3),(1-n,2),(-13,11)):
                self.assertEqual(progression(n,start,step,18),
                                 [sum((start+step*i)**k for i in range(n))
                                  for k in range(19)])
        with self.assertRaises(ValueError):
            progression(1,0,0,10)

    def test_small_gram_solution_and_direct_check(self):
        # Independent exact four-moment solution for nodes -7,-5,...,7.
        poly,d = correction(8,[1,0,0,0],4)
        self.assertEqual([F(c,d) for c in poly],[F(37,128),0,-F(1,128),0])
        for n in (12,27):
            order = 12
            targets = [sum(x**k for x in (-n,1,4)) for k in range(order)]
            poly,d = correction(n,targets,order)
            values = {x:sum(c*x**k for k,c in enumerate(poly))
                      for x in range(1-n,n,2)}
            for i,target in enumerate(targets):
                self.assertEqual(sum(x**i*a for x,a in values.items()),d*target)
            self.assertEqual(sum(a*a for a in values.values()),
                             d*sum(a*b for a,b in zip(poly,targets)))
        with self.assertRaises(ValueError):
            correction(2,[1,1,1],3)

    def test_divisor_redistribution(self):
        # Finite analogue of E_h(k), with H=10 and Q=4.
        def discarded(h,k):
            return int(h >= 10 and h//gcd(h,k) < 4)

        def lifts(h,k):
            return [(h//d,k//d) for d in range(1,h+1) if gcd(h,k) % d == 0]

        mobius = {1:1}
        for d in range(2,121):
            mobius[d] = -sum(mobius[j] for j in range(1,d) if d%j == 0)

        def share(q,p):
            return sum(mobius[q//l]*discarded(l,r) for l,r in lifts(q,p))

        for h in range(10,121):
            for k in range(-2,h+1):
                self.assertEqual(sum(share(q,p) for q,p in lifts(h,k)),discarded(h,k))
        self.assertEqual(discarded(48,24),1)
        self.assertGreater(sum(discarded(q,p) for q,p in lifts(48,24)),1)
        self.assertLess(share(30,0),0)

    def test_high_order_snapshot(self):
        rows = [json.loads(s) for s in (DATA/"tilt.jsonl").read_text().splitlines()]
        self.assertEqual(rows,[dyadic(j) for j in LAYERS])
        self.assertTrue(all(r["order"] == ORDER and r["max_delta_lt_power_of_two"] < 0
                            for r in rows))
        with self.assertRaises(ValueError):
            dyadic(73)

    def test_three_bumps_and_common_offset(self):
        # Represent a complex value by a+b*z in QQ[z]/(z^2+z+1).
        for a,b in ((2,3),(-9,5),(1,-8),(0,0)):
            # 2 Re((a+b*z)*z^(-j)) for j=0,1,2.
            w = [100+F(v,3) for v in (2*a-b,2*b-a,-a-b)]
            self.assertTrue(min(w)>0)
            self.assertEqual((w[0]-w[2],w[1]-w[2]),(a,b))

    def test_error_exponents(self):
        self.assertGreater(F(5,3)-F(7,5),3-2*F(7,5))
        self.assertLess(F(5,3)+F(1,6),2-F(1,8))
        self.assertEqual(2*F(17,6)-1-F(5,3),3)
        self.assertEqual(9+ORDER*(F(1,6)-F(1,3)),-7)
        self.assertEqual(3+2*(-5+F(2,100)),-F(174,25))
        self.assertLess(-F(174,25),-4)

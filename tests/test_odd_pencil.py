import json
from fractions import Fraction as F
from math import comb
from unittest import TestCase

from cert import Unresolved
from dual_bounds import ONE, ZERO, Ball
from odd_pencil import (CASES, certificate, data, harmonics, inertia, inverse,
                        modulus, multipliers, positive_pivots)
from study import DATA


class OddPencilTests(TestCase):
    def test_six_layers(self):
        records = [json.loads(line) for line in
                   (DATA/"odd_pencil.jsonl").read_text(encoding="utf-8").splitlines()]
        self.assertEqual([x["j"] for x in records], list(CASES))
        for r in records:
            self.assertEqual(sum(r["sizes"]), r["candidates"])
            self.assertEqual(sum(r["counts"]), len(r["hits"]))
            self.assertEqual(any(r["first"]), bool(r["hits"]))
            self.assertEqual(r["B"], modulus(r["j"]))
            for h in (1, 3, 5):
                self.assertEqual(F(h, r["B"]).denominator, r["B"])
        for r in records[:2]:
            for refine in (False, True):
                self.assertEqual(certificate(r["j"], refine), r)
        self.assertEqual(records[3]["hits"], [77075, 113939])
        self.assertEqual(records[4]["first"], [None, 8])

    def test_small_exact_decimal(self):
        for j in (6, 7, 8, 9, 10):
            n = 1 << j
            expected = [k for k in range(n, 2*n) if str(2**k).startswith(str(k))]
            rows, hits = data(j)
            self.assertEqual(hits, expected)
            self.assertEqual([k for k, w, _, _ in rows if w.positive()], expected)

    def test_signed_inverse_and_empty(self):
        self.assertEqual(inertia([], [], 0), [])
        for v in (-9, -1, 2, 11):
            z = inverse(v*ONE)*v
            self.assertTrue(z.lo <= ONE.lo <= z.hi)
        with self.assertRaises(Unresolved):
            inverse(Ball(-1, 1))
        with self.assertRaises(Unresolved):
            positive_pivots([0, 1], [-1, 1], 1)
        with self.assertRaises(ValueError):
            multipliers([1, 2, 2])
        with self.assertRaises(Unresolved):
            harmonics(ONE/8, ONE/4, 128)

    def test_complement_counts(self):
        xs = [1, 4, 5, 8, 12]
        weights = multipliers(xs)
        for i in range(len(xs)-1):
            self.assertEqual(sum((-1)**j*u*x**i
                                 for j, (u, x) in enumerate(zip(weights, xs, strict=True))), 0)
        for values in ((2, -3, -4, -5, -6), (2, 3, 4, -5, -6), (-2, -3, -4, -5, -6)):
            v = [x*ONE/9 for x in values]
            a = [u*w for u, w in zip(weights, v, strict=True)]
            b = [u*inverse(w) for u, w in zip(weights, v, strict=True)]
            count = sum(inertia(xs, a, 3))+sum(inertia(xs, b, 2))
            self.assertEqual(count, sum(y > 0 for y in values))
        # The common middle form can have a null direction. Both tests
        # in (4) are then strictly positive for a symmetric example.
        v = (ONE/3, -ONE/3)
        self.assertEqual(inertia([1, 3], [x+ONE/64 for x in v], 1), [1])
        self.assertEqual(inertia([1, 3], [inverse(x-ONE/64) for x in v], 1), [1])

    def test_planar_costs_and_gap(self):
        t = F(7, 20)
        self.assertEqual(-F(7, 16)+F(5, 4)*t, 0)
        self.assertEqual((1+t)/2, F(27, 40))
        self.assertEqual(F(13, 40)+F(3, 10), F(5, 8))
        self.assertEqual(F(5, 8)+F(1, 400)-2*F(8, 25), -F(1, 80))
        self.assertEqual(F(1, 4)/((1+F(1, 2))*(1+F(1, 4))), F(2, 15))
        self.assertGreater(F(2, 15), F(1, 8))
        for r in (F(1, 4), t, F(3, 8)):
            j = (4*r-1)/8
            self.assertLessEqual(6*j, r)
            self.assertLessEqual(-r+4*j-2*j, -4*j)
        for i in range(1, 5):
            a, s, t = 2, F(i, 20), F(5+i, 3)
            b = (2*t-s)*a
            self.assertEqual(s*b*((4*t-s)*a-b)**2-4*a**3*t**4,
                             -4*a**3*t**2*(s-t)**2)

    def test_odd_grid_at_zero(self):
        # z=0 and u=1/4. All nonzero translates vanish exactly.
        # Four boxes of length 32 give P+256 P'' in the diagonal.
        def coefficient(x):
            if abs(x) >= 64:
                return F(0)
            t = [max(0, x+64-32*i) for i in range(5)]
            return sum((-1)**i*comb(4, i)*(v**3+1536*v)
                       for i, v in enumerate(t))/F(6*32**4)
        u, B = F(1, 4), 2
        for center in (0, 128):
            total = sum(coefficient(u*h/B-center) for h in range(-1535, 1536, 2))
            self.assertEqual(2*u/B*total, 1)

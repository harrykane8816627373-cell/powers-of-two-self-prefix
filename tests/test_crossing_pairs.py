import json
from fractions import Fraction as F
from math import comb, gcd
from unittest import TestCase

from cert import Logs, Unresolved
from crossing_pairs import BOXES, LAYERS, SCALE, DATA, midpoint, profile
from dual_bounds import ONE, turns
from energy_lower import enclose, phase


class CrossingPairTests(TestCase):
    def test_snapshot_and_cosine_signs(self):
        rows = [json.loads(s) for s in (DATA/"crossing_pairs.jsonl").read_text().splitlines()]
        self.assertEqual([(r["j"], r["kind"]) for r in rows],
                         [(j, kind) for j in LAYERS for kind in ("band", "tail")])
        for row in rows:
            self.assertEqual(profile(row["j"], row["kind"], 192), row)
            q, p = row["q"], row["p"]
            self.assertEqual(q & (q-1), 0)
            self.assertEqual(gcd(q,p), 1)
            for label, (a,b) in BOXES.items():
                candidate = row[label]
                k = candidate["step"]
                self.assertTrue(1 <= k <= 256)
                self.assertEqual(gcd(q,p+2*k), 1)
                lo,hi = candidate["gap60"]
                self.assertTrue(a*SCALE < lo <= hi < b*SCALE)
                self.assertLessEqual(hi-lo, 1)
                # Certify opposite signs on the two bands by exact quadrants.
                left, right = F(7,5)*a, F(8,5)*b
                if label == "negative":
                    self.assertTrue(F(1,8) < left < right < F(1,4))
                else:
                    self.assertTrue(F(3,8) < left < right < F(5,8))

    def test_small_midpoint_independent_enclosure(self):
        # Compare the square-root formula with the earlier implicit bounds.
        bits = 240
        logs = Logs(bits)
        for p,q in ((3,10),(59,196),(1,4)):
            delta = enclose(logs.two*q-logs.ten*p,bits)
            x0 = q/delta[1], q/delta[0]
            left,right = phase(logs,bits,q,delta,x0,F(1,2))
            (a,b), (lo,hi), (x,y) = midpoint(logs,q,p)
            self.assertTrue(left <= a <= b <= right)
            self.assertTrue(0 < lo < hi)
            self.assertTrue(x <= x0[0]-1 and y >= x0[1])
        with self.assertRaises(Unresolved):
            midpoint(logs,10,4)
        with self.assertRaises(ValueError):
            profile(60,"band",192)

    def test_endpoint_coefficients_and_remainders(self):
        coefficient = F(1)
        for k in range(10):
            self.assertEqual(coefficient, F(comb(2*k,k),4**k))
            coefficient *= F(2*k+1,2*k+2)
        self.assertEqual(F(2*3,8*4), F(3,16))  # two second-order terms
        self.assertEqual(F(1,2)**2-1, -F(3,4))
        self.assertEqual(9+12*F(2,5)-20, -F(31,5))
        self.assertEqual(1+4*F(2,5)-8, -F(27,5))
        self.assertEqual(12-2*F(2,5), F(56,5))

    def test_two_complete_rays_leading_brackets(self):
        # 2*N*v_* = 23*2^(j-1)/5. The first four layers exhaust the residues.
        for j in range(1,5):
            values = []
            for k in (1,2):
                z = turns(ONE*((23*k*2**(j-1)) % 5)/5)[0]
                values.append(z-(2*z**2-1)/2)
            values.sort(key=lambda a: a.lo)
            self.assertTrue((values[0]+7*ONE/10).hi < 0)
            self.assertTrue((values[1]-7*ONE/10).lo > 0)
            for value, sign in zip(values, (-1,1)):
                expected = (-1+sign*3*(5*ONE).sqrt())/8
                self.assertTrue((value-expected).lo <= 0 <= (value-expected).hi)

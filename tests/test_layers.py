import json
from unittest import TestCase
from cert import Logs, Scale, power_floor
from layers import (ANCHOR, BITS, ERR, UNIT, N, approximations, block_size,
                    domain, scan, anchor)
from study import DATA


class Layers(TestCase):
    def test_extrema_against_unfiltered_search(self):
        for p,q in Logs().lowers(3):
            s = Scale(Logs(), p, q)
            self.assertEqual(scan(s), scan(s, fast=False))

    def test_boundaries(self):
        for p,q in Logs().lowers(9):
            s = Scale(Logs(), p, q)
            a,b = domain(s)
            for h,u,pos in [(a-1,2,True),(a,2,False),(b,3,True),(b+1,3,False)]:
                # Evaluate at both rational bounds for u*X.
                for den in (s.L.lo,s.L.hi):
                    self.assertEqual(s.g(h,u*q*s.l.S,den).positive(),pos)

    def test_interpolation_near_modular_wrap(self):
        s = Scale(Logs(256), 1936274, 6432163)
        size = block_size(s)
        mid = -86796548
        start = mid-size//2
        # Include the actual small minimum and both ends of the block.
        for j,(val,den) in enumerate(approximations(s,start,size)):
            if j not in (0, 1, size//2, size-2, size-1, size//N):
                continue
            h = start+j
            scaled_root = anchor(s,h)
            self.assertFalse(s.g(h,scaled_root,ANCHOR).positive())
            self.assertTrue(s.g(h,scaled_root+1,ANCHOR).positive())
            expected = (-s.inv*h*ANCHOR-scaled_root) % (s.q*ANCHOR)
            modulus = s.q*ANCHOR*den
            diff = (expected*den-val*ANCHOR) % modulus
            self.assertLess((min(diff,modulus-diff)+den)*ERR, ANCHOR*den)

    def test_minima_certificates(self):
        l = Logs(384)
        rows = list(map(json.loads,(DATA/"layers.jsonl").read_text().splitlines()))
        self.assertEqual(len(rows),9)
        for (p,q),r in zip(l.lowers(9),rows):
            s = Scale(l,p,q)
            self.assertEqual((r["p"],r["q"]),(p,q))
            self.assertEqual((r["h_min"],r["h_max"]),domain(s))
            self.assertEqual(r["layers"],r["h_max"]-r["h_min"]+1)
            self.assertEqual(bool(r["below_half"]), r["minimum"]["distance_hi"] <= UNIT//2)
            for point in [r["minimum"],*r["hits"]]:
                h = point["h"]
                self.assertEqual(point, dict(h=h, **s.near(h,1,BITS)))
                self.assertEqual(point["hit"], power_floor(point["k"],point["m"]) == point["k"])
                self.assertEqual(h in r["below_half"], point["distance_hi"] <= UNIT//2)

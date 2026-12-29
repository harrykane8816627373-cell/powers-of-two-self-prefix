import json
from unittest import TestCase

from blocks import scan
from cert import Logs, Scale, power_floor
from crossing import demo
from layers import ANCHOR, anchor, domain
from study import DATA


class Crossing(TestCase):
    def test_crossing_certificates(self):
        saved = [json.loads(line) for line in
                 (DATA/"crossing.jsonl").read_text(encoding="utf-8").splitlines()]
        self.assertEqual(saved, list(demo(1024)))
        for point in saved:
            q, h = point["q"], point["h"]
            s = Scale(Logs(1152), point["p"], q)
            scale = ANCHOR*q
            m, d = point["m8"], point["D"]
            self.assertEqual(h % 8, 0)
            self.assertEqual((m*d) % 8, 0)
            a, b = domain(s)
            self.assertTrue(a <= point["floor_h0"] < h <= b)
            near = s.near(h, 1, 64)
            k = near["k"]
            self.assertEqual((k, near["m"]), (point["k"], point["exp"]))
            val = power_floor(k, near["m"], 340)
            self.assertEqual(val, point["floor_Y"])
            self.assertEqual(len(str(val)), len(str(k)))
            self.assertEqual(next(i for i, (x, y) in enumerate(zip(str(k), str(val)))
                                  if x != y), point["prefix"])
            for offset, positive in [(-8, False), (0, True)]:
                x = h+offset
                f = (-s.inv*x-m*q*x//8-q*point["target"])*ANCHOR-anchor(s, x)
                if positive:
                    self.assertGreater(f, 1)
                    self.assertLess(f, scale)
                else:
                    self.assertLess(f, 0)
            for (left, right), (i, j) in zip(point["runs"], ((1, 2), (6, 7))):
                self.assertTrue(h < left <= right <= b)
                sample = {left, (left+right)//2, right}
                if point["index"] == 9:
                    sample = range(left, right+1)
                for t in sample:
                    r = anchor(s, t)
                    z = ((-8*s.inv-m*q)*t-8*q*point["target"])*ANCHOR-8*r
                    self.assertGreater((z-8)*d, i*scale)
                    self.assertLess(z*d, j*scale)
                    residue = (-s.inv*t*ANCHOR-r) % scale
                    self.assertGreater((residue-1)*8*d, scale)
                    self.assertGreater((scale-residue)*8*d, scale)

            for (left, right), (lo, hi) in zip(point["runs"], point["intervals"]):
                self.assertLessEqual(lo, hi)
                self.assertFalse(s.g(left, lo-1).positive())
                self.assertTrue(s.g(left, lo).positive())
                self.assertFalse(s.g(right, hi).positive())
                self.assertTrue(s.g(right, hi+1).positive())
                if point["index"] in (9, 12):
                    self.assertEqual(scan(hi, lo)["hits"], 0)

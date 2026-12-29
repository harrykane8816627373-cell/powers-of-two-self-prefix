"""Boundary, reprojection and derivative checks for the prefix notes."""
from fractions import Fraction as F
import json
from unittest import TestCase

from blocks import Finder
from cert import power_floor
from prefixes import candidates, decade, tangent
from study import DATA


class PrefixTests(TestCase):
    def test_direct_and_both_signs(self):
        # 2^9999 has 3010 digits. Direct decimal strings do not use log bounds.
        for d in (3, 4):
            N, B = 10**(d-1), 10**(d-2)
            result = decade(d, d-2)
            counts = [0]*(d-1)
            plus = minus = 0
            full = []
            for k in range(N, 10*N):
                digits = str(1 << k)
                for j in range(d-1):
                    counts[j] += digits.startswith(str(k)[:d-j])
                if digits.startswith(str(k)[:2]):
                    if int(digits[:d]) >= k:
                        plus += 1
                    else:
                        minus += 1
                if digits.startswith(str(k)):
                    full.append(k)
            self.assertEqual(counts, result["matches"])
            self.assertEqual((plus, minus), (result["positive"], result["negative"]))
            self.assertEqual(full, result["full"])

    def test_widened_enclosures(self):
        f = Finder(9999)
        for a, b, B in [(100, 999, 10), (1542, 1542, 1), (9800, 9999, 100)]:
            got = set(candidates(f, a, b, B))
            for k in range(a, b+1):
                y = 1 << k
                m = len(str(y))-len(str(k))
                for j in range(m-1, m+2):
                    if (k-B)*10**j < y < (k+B)*10**j:
                        self.assertIn((k, j), got)
                        self.assertEqual(power_floor(k, j), y//10**j)

    def test_decades(self):
        rows = [json.loads(line) for line in (DATA/"prefixes.jsonl").read_text().splitlines()]
        self.assertEqual([r["digits"] for r in rows], [4, 7, 10, 13, 16])
        for row in rows:
            self.assertEqual(row["positive"]+row["negative"], row["matches"][-1])
            self.assertEqual(row["matches"], sorted(row["matches"]))
            self.assertEqual(len(row["full"]), row["matches"][0])
            if row["digits"] <= 10:
                self.assertEqual(decade(row["digits"], row["drop"]), row)
                alt = decade(row["digits"], row["drop"], extra=24, stride=2)
                for name in ("up", "down", "matches", "positive", "negative", "removed", "full"):
                    self.assertEqual(alt[name], row[name])
        self.assertEqual(tangent(Finder(10**10), 10**9), (8651, 28738, -243545))
        self.assertEqual(decade(7, 0)["full"], [1122772])

    def test_fifth_directional_derivative(self):
        for r in [F(0), F(2, 3), F(5)]:
            for s in [F(0), F(-3, 5), F(1), r]:
                # Coefficient of z^5 in (1+rz) log((1+sz)/(1+rz)).
                coeff = (s**5-r**5)/5-r*(s**4-r**4)/4
                factor = (s-r)**2*(4*s**3+3*r*s**2+2*r*r*s+r**3)
                self.assertEqual(120*coeff, 6*factor)
        self.assertEqual(F(3, 2) - F(4, 30), F(41, 30))
        self.assertEqual(F(11, 12)/F(41, 30), F(55, 82))
        self.assertEqual(F(25, 24)/F(31, 20), F(125, 186))
        self.assertLess(F(55, 82), F(125, 186))

    def test_many_slope_example(self):
        from cert import Logs
        from many_slopes import slopes, bracket
        row = json.loads((DATA/"many_slopes.jsonl").read_text())
        l = Logs(960)
        P, Q = list(l.lowers(row["index"]))[-1]
        self.assertEqual(row["Q"], Q)
        directions = list(slopes(l, P, Q, 10**(row["digits"]-1), 10**row["drop"]))
        self.assertEqual(len(directions), row["slopes"])
        self.assertEqual(len(directions)*4, row["checked"])
        best = row["best"]
        scale, = [x for x in directions if (x.p, x.q) == (best["p"], best["q"])]
        k, m = best["k"], best["m"]
        self.assertIn((k, m), list(bracket(scale)))
        y = power_floor(k, m, 320)
        self.assertEqual(y, best["floor_Y"])
        self.assertEqual(str(y)[:77], str(k)[:77])
        self.assertNotEqual(str(y)[:78], str(k)[:78])

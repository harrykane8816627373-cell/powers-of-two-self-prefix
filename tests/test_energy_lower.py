import json
import unittest
from decimal import Decimal, localcontext, ROUND_FLOOR
from fractions import Fraction as F
from itertools import product
from math import gcd

from cert import Unresolved
from energy_lower import DATA, certificate, position, unique_floor


class EnergyLowerTests(unittest.TestCase):
    def test_position_bounds(self):
        for X in [F(23,10), F(103,4), F(10**30,1)]:
            for i in range(17):
                t = F(i,16)
                a,b = position((X,X),t)
                # The stationary equation has a unique positive root.
                def poly(x):
                    return x*x+(1-X)*x-X*(1-t)
                self.assertTrue(poly(a) <= 0 <= poly(b))
                self.assertTrue(X-1 <= a <= b <= X)
        with self.assertRaises(ValueError):
            position((3,4),F(5,4))
        with self.assertRaises(Unresolved):
            unique_floor(F(-5,2),F(-2))

    def test_crossing_snapshot(self):
        rows = [json.loads(s) for s in (DATA/"energy_lower.jsonl").read_text().splitlines()]
        self.assertEqual([row["count"] for row in rows],[5,17,58,201,702])
        for row in rows:
            self.assertEqual(certificate(row["j"],320),row)
            p,q = row["p"],row["q"]
            self.assertEqual(gcd(p,q),1)
            self.assertGreater(min(row["z64"]%64,(-row["z64"])%64),12)
            self.assertEqual(row["count"],row["last"]-row["first"]+1)

    def test_root_formula_independent_decimal(self):
        # Secondary numerical check of the integer certificates, not a proof.
        with localcontext() as ctx:
            ctx.prec = 140
            for j in [66,72,78,84,90]:
                row = certificate(j)
                p,q = row["p"],row["q"]
                ln10 = Decimal(10).ln()
                X = q/(q*Decimal(2).ln()-p*ln10)
                def phase(i):
                    t = Decimal(i)/256
                    x = (X-1+((X-1)**2+4*X*(1-t)).sqrt())/2
                    self.assertLess(abs(64*x-row["z64"]),1)
                    s = q*(x/X-(1-t)*x.ln()-t*(x+1).ln())/ln10
                    return int(s.to_integral_value(rounding=ROUND_FLOOR))
                self.assertEqual(phase(row["t0_256"]),row["last"])
                self.assertEqual(phase(row["t1_256"])+1,row["first"])

    def test_overlap_ratios(self):
        # Exact finite grids with deliberately correlated intercepts.
        for u in range(6,28):
            for v in range(6,28):
                for a,b in [(0,0),(2,3),(7,1)]:
                    left = [F(k*13+a,13*u) for k in range(u)]
                    right = [F(k*13+b,13*v) for k in range(v)]
                    tol = F(1,300)
                    matches = [(i,j) for i,x in enumerate(left)
                               for j,y in enumerate(right) if abs(x-y) <= tol]
                    if len(matches) < 2:
                        continue
                    differences = [(x2-x1,y2-y1) for (x1,y1),(x2,y2)
                                   in zip(matches,matches[1:])]
                    h,k = min(differences)
                    self.assertTrue(1 <= h and h*(len(matches)-1) <= u-1)
                    self.assertLessEqual(abs(F(h*v,u)-k), 2*v*tol)

    def test_subsets_and_cancellation(self):
        # Two opposite inner vectors can have a zero full sum.
        vectors = [(5,2),(-5,-2),(2,3),(1,-3)]
        def norm2(choices):
            return sum(sum(x*f for x,f in zip(component,choices))**2
                       for component in zip(*vectors))
        self.assertEqual(norm2((1,1,0,0)),0)
        all_sums = [norm2(c) for c in product([0,1],repeat=4)]
        diag = sum(x*x+y*y for x,y in vectors)
        self.assertEqual(4*sum(all_sums),len(all_sums)*(diag+norm2((1,1,1,1))))
        self.assertGreaterEqual(4*max(all_sums),diag)

    def test_exponents(self):
        # Powers of N and log N in the largest block.
        for q,u,d in [(F(4,3),F(1,3),2)]:
            self.assertEqual(q+F(3,2)*u-d,-F(1,6))
            self.assertEqual(q+u-d,-F(1,3))
            self.assertEqual(q-2*d,-F(8,3))
            self.assertEqual(q-1-d,-F(5,3))
            self.assertEqual(1+3*u-d,0)
        self.assertEqual(1-2-3,-4)
        self.assertEqual(4-3*2,-2)


if __name__ == "__main__":
    unittest.main()

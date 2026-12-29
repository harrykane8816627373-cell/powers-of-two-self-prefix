import json
from collections import Counter
from itertools import combinations, product
from fractions import Fraction as F
from math import factorial
from unittest import TestCase

from cert import Logs
from study import DATA
from twists import BITS, N, NUMERATORS, Q, counts, lattice_patch, transform, S


def rows():
    return [json.loads(s) for s in (DATA/"twists.jsonl").read_text().splitlines()]


class TwistTests(TestCase):
    def test_grid_points_and_all_profiles(self):
        saved = rows()
        self.assertEqual([r["grid_count"] for r in saved], [116, 117])
        self.assertEqual(len(NUMERATORS), 55)
        logs = Logs(304)
        for row in saved:
            p, q = row["p"], row["q"]
            points, lines, candidates = lattice_patch(p, q, Q)
            self.assertEqual((points, lines, candidates),
                             (row["points"], row["lines"], row["candidates"]))
            self.assertEqual(row["origin"], 0)
            self.assertEqual(row["numerators"], list(NUMERATORS))
            L = logs.two*q-logs.ten*p
            for j, i in points:
                d = (logs.two*j-logs.ten*i-logs.ln(j, Q)*Q)*N
                self.assertTrue(19*Q*logs.ten.hi < 100*d.lo and
                                100*d.hi < 21*Q*logs.ten.lo)
                # t = (j/Q-X)/H. Check its strict bounds by cubing.
                a = q*Q*logs.S
                self.assertTrue((1000*(a-j*L.lo))**3 < (68*Q*L.lo)**3*N**2)
                self.assertTrue((1000*(a-j*L.hi))**3 > (66*Q*L.hi)**3*N**2)
            self.assertEqual(sum(counts(points, Q).values()), len(points)*(len(points)-1)//2)
        self.assertTrue(all(x[0]+y[0] > 0 for x, y in zip(*(r["twists"] for r in saved))))

    def test_negative_complete_twist(self):
        r = rows()[0]
        pts = [r["points"][j] for j in r["selected_indices"]]
        self.assertEqual(r["selected_indices"], [33, 41, 102])
        value = transform(counts(pts, Q), 3, Q, 1, {})
        self.assertEqual(value.packed(BITS), [-1276631, -1276630])
        self.assertLess(value.hi, 0)
        # Independent coarse cosine bounds. pi differs from 3.14159265
        # by less than 10^-8. The reduced angle is in [0,pi].
        total = F(3)
        for (x, y), (a, b) in combinations(pts, 2):
            residue = (x*b-y*a) % Q
            t = 2*F(314159265, 10**8)*min(residue, Q-residue)/Q
            total += 2*sum((-1)**j*t**(2*j)/factorial(2*j) for j in range(15))
        error = 6*(F(1, 10**8)+F(4**30, factorial(30)))
        self.assertLess(total+error, 0)
        self.assertTrue((total-error)/Q**2 <= F(value.lo, S)
                        <= F(value.hi, S) <= (total+error)/Q**2)

    def test_finite_twist_orthogonality(self):
        # Delta functions at two cells. A full sweep over both frequency
        # vectors leaves a constant residue count plus L^2 at the stated phase.
        L = 7
        for num in (1, 3, 5):
            for x, y, a, b in ((3, 4, 1, 2), (4, 0, 4, 0), (0, 1, 1, 0)):
                residues = Counter((-r*x+d*y+s*a-e*b+num*(d*s-r*e)) % L
                                   for d, r, e, s in product(range(L), repeat=4))
                target = (pow(num, -1, L)*(x*b-y*a)) % L
                self.assertEqual([residues[j] for j in range(L)],
                                 [L**3-L+L**2*(j == target) for j in range(L)])

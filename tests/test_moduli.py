import json
from fractions import Fraction
from itertools import combinations, product
from unittest import TestCase

from cert import Logs
from moduli import BITS, N, MODULI, NUMS, TRIPLE_NUMS, wedge
from study import DATA
from twists import lattice_patch


class ModuliTests(TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = [json.loads(s) for s in (DATA/"moduli.jsonl").read_text().splitlines()]
        cls.grids = {(r["p"], r["q"], r["L"]): lattice_patch(r["p"], r["q"], r["L"])[0]
                     for r in cls.rows}

    def test_common_test_and_strict_negativity(self):
        # Interval comparisons on J/L-X suffice since H is common.
        logs = Logs(304)
        offsets = []
        self.assertEqual(len(self.rows), 2*len(MODULI))
        for row in self.rows:
            p, q, L = row["p"], row["q"], row["L"]
            pts = self.grids[p, q, L]
            rate = logs.two*q-logs.ten*p
            self.assertTrue(rate.positive())
            triple = [pts[i] for i in row["selected_indices"]]
            self.assertEqual(triple, row["selected_points"])
            for v in pts:
                t = Fraction(v[0], L)
                offsets.append((t-Fraction(q*logs.S, rate.lo),
                                t-Fraction(q*logs.S, rate.hi), v in triple))
            scores = []
            for a, bounds in zip(TRIPLE_NUMS, row["selected_twists"], strict=True):
                for v, w in combinations(triple, 2):
                    b = pow(a, -1, L)*wedge(v, w)
                    scores.append(min(b % L, -b % L))
                self.assertLess(bounds[1], 0)
            # All three cosines are strictly below -1/2 for each numerator.
            self.assertGreater(3*min(scores), L)
            self.assertEqual(min(scores), row["min_residue"])
        offsets.sort()
        self.assertEqual(sum(selected for _, _, selected in offsets), 24)
        for (_, high, flag), (low, _, other) in zip(offsets, offsets[1:]):
            if flag or other:
                self.assertLess(high, low)

    def test_packets_and_independent_vertical_coordinates(self):
        logs = Logs(304)
        for row in self.rows:
            p, q, L = row["p"], row["q"], row["L"]
            pts = self.grids[p, q, L]
            self.assertEqual(len(pts), row["grid_count"])
            self.assertEqual(row["origin"], 0)
            self.assertEqual(row["numerators"], list(NUMS))
            for pkt in row["packets"]:
                d, r = pkt["lag"]
                self.assertEqual(d*p-r*q, pkt["E"])
                first, second = pkt["values"]
                self.assertEqual(first[0], len(pts))
                if pkt["E"] != 120:
                    self.assertEqual(first, second)
                else:
                    self.assertEqual(second, [0, [0, 0], [0, 0]])
                    self.assertFalse(first[1][0] <= 0 <= first[1][1])
                for a, (kept, real, imag) in zip(NUMS, pkt["values"], strict=True):
                    for x, y in pts:
                        j, i = x-a*d, y-a*r
                        z = (logs.two*j-logs.ten*i-logs.ln(j, L)*L)*N
                        if kept:
                            self.assertTrue(-4*L*logs.ten.lo < z.lo <= z.hi < 4*L*logs.ten.lo)
                        else:
                            self.assertLess(z.hi, -5*L*logs.ten.hi)
                    if (d, r) == (0, 0):
                        self.assertTrue(real[0]*L*L <= kept << BITS <= real[1]*L*L)
                        self.assertTrue(imag[0] <= 0 <= imag[1])

    def test_lag_orthogonality_and_projection(self):
        # For each pair of point masses the sum over k vanishes unless
        # v-w=a*lag. Check by counting the exponents in the finite group.
        L, m = 6, 3
        cells = list(product(range(L), repeat=2))
        for a in (1, 5):
            for v, w in (((1, 5), (4, 1)), ((0, 2), (0, 2))):
                target = tuple((x-y)*pow(a, -1, L) % L for x, y in zip(v, w))
                for ell in cells:
                    hist = [0]*L
                    for k in cells:
                        j = (ell[0]+k[0], ell[1]+k[1])
                        hist[(-wedge(v, j)+wedge(w, k)+a*wedge(j, k)) % L] += 1
                    if ell == target:
                        self.assertEqual(hist[pow(a, -1, L)*wedge(v, w) % L], L*L)
                        self.assertEqual(tuple(a*x % m for x in ell),
                                         tuple((x-y) % m for x, y in zip(v, w)))
                    else:
                        # Equal counts in every coset of a nontrivial subgroup.
                        self.assertTrue(any(hist == hist[t:]+hist[:t] for t in range(1, L)))

    def test_coprime_modulus_identity(self):
        for L, M, a, b in ((5, 7, 3, 4), (4, 5, 3, 1), (5, 6, 1, 1)):
            d = a*M-b*L
            for v1, w1 in product(product(range(L), repeat=2), repeat=2):
                for v2, w2 in (((2, 3), (1, 4)), ((0, 1), (3, 0))):
                    v = tuple(M*x+L*y for x, y in zip(v1, v2))
                    w = tuple(M*x+L*y for x, y in zip(w1, w2))
                    z = M*pow(a, -1, L)*wedge(v1, w1)-L*pow(b, -1, M)*wedge(v2, w2)
                    self.assertEqual((pow(d, -1, L*M)*wedge(v, w)-z) % (L*M), 0)

    def test_two_nested_moduli(self):
        # Compare the two rational transforms to the single-grid formula.
        # Store signed coefficients at each exponent modulo 2L, before
        # evaluating cosines, so no floating-point tolerance is needed.
        for L in (6, 8, 10):
            cells = list(product(range(L), repeat=2))
            joint = [0]*(2*L)
            separate = [0]*(2*L)
            first = {v: v[0]-2*v[1]+3 for v in cells}
            second = {(v, s): s*v[1]-v[0]+s for v in cells for s in (1, 2)}
            for s, weight in ((1, -1), (2, 4)):
                m = L//s
                for x, y, a, b in product(range(m), repeat=4):
                    v, w = (s*x, s*y), (s*a, s*b)
                    z = 2*s*(x*b-y*a) % (2*L)
                    separate[z] += weight*(L//m)**2*first[v]*second[w, s]
            for v, w in product(cells, repeat=2):
                h = wedge(v, w)
                joint[2*h % (2*L)] -= first[v]*second[w, 1]
                if not any(t % 2 for t in v+w):
                    joint[h % (2*L)] += 16*first[v]*second[w, 2]
                    self.assertEqual(wedge((v[0]+L, v[1]), w) % (2*L), h % (2*L))
            self.assertEqual(joint, separate)
        # After taking the real part the odd terms vanish. The two
        # dilation factors give 1, 0, -1/4 at degrees 0, 2, 4.
        self.assertEqual([(4*Fraction(1, 2)**j-1)/3 for j in (0, 2, 4)],
                         [1, 0, Fraction(-1, 4)])

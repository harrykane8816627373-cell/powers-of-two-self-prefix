import json
from fractions import Fraction as F
from unittest import TestCase

from cert import Unresolved
from single_cells import certificate, recover, residue_tables, scale, switch
from study import DATA


class SingleCellTests(TestCase):
    def test_scales(self):
        for j in (10, 12, 14, 16, 51):
            a = scale(j)
            self.assertTrue(a**10000 <= 1 << (7499*j) < (a+1)**10000)

    def test_divisors_both_signs(self):
        row = {-21: 7, -12: 3, 0: 11, 6: 4, 11: 5, 16: 9}
        for Q in range(1, 26):
            full, other = switch(row, Q, 21)
            direct = sum(v for b, v in row.items()
                         for q in range(Q, 2*Q) if b % q == 0)
            self.assertEqual(full, direct)
            self.assertEqual(other, direct-Q*row[0])
        with self.assertRaises(ValueError):
            switch(row, 4, 20)

    def test_exact_lifting(self):
        row = {-19: 7, -11: 750, 0: 16, 12: 65789, 19: 4}
        inputs = residue_tables(row, range(8, 16))
        self.assertEqual(recover(inputs, 19), row)
        with self.assertRaises(Unresolved):
            recover({8: inputs[8]}, 19)
        inputs[15][1] += 1
        with self.assertRaises(ArithmeticError):
            recover(inputs, 19)

    def test_saved_layers(self):
        lines = (DATA/"single_cells.jsonl").read_text(encoding="utf-8")
        rows = list(map(json.loads, lines.splitlines()))
        for row in rows:
            q = row["Q"]
            diff = [a-b for a, b in zip(row["large"], row["switched"], strict=True)]
            self.assertEqual(diff, [q*len(row["selected"]), 0])
            if row["rebuilt"] is not None:
                self.assertEqual(row["rebuilt"], [len(row["selected"]), 0])
        for j, row in zip((10, 12), rows[:2], strict=True):
            for refined in (False, True):
                self.assertEqual(certificate(j, refined), row)
        self.assertEqual(rows[0]["selected"], [1542])
        self.assertEqual(rows[-1]["selected"], [77075])

    def test_lattice_costs(self):
        for r, a, saving in ((3, F(49, 200), F(3, 400)),
                             (7, F(31, 250), F(1, 4500))):
            shifts = [a-2**(i-1)*saving for i in range(1, r+1)]
            self.assertTrue(all(x-2**i*saving > 4*saving
                                for i, x in enumerate(shifts, 1)))
            self.assertEqual(max(2*x+2**i*saving
                                 for i, x in enumerate(shifts, 1)), 2*a)
            self.assertGreater(1-sum(shifts), 2**r*saving)
            self.assertGreater(1-sum(shifts), F(r-1, 1000))
            self.assertLess(1-sum(shifts)-2*a+(2**(r+1)-2)*saving,
                            -2**r*saving)
            self.assertGreater((3*2**r-2)*F(1, 4), r)
        q = F(7499, 10000)
        self.assertEqual(F(3, 2)-2*q-F(1, 4500), -F(1, 45000))
        self.assertLess(F(1, 2)+2*F(31, 250)+F(1, 1000)-q, -F(1, 45000))

    def test_odd_moduli_after_omissions(self):
        row = {-60: 9, -4: 1, 0: 5, 30: 514, 64: 3}
        # A finite rank check separate from the asymptotic claim.
        tables = residue_tables(row, [25, 27, 31, 35, 39, 41, 43])
        self.assertEqual(recover(tables, 64), row)

    def test_matrix_cutoffs(self):
        q, small, den = F(19, 20), F(1, 10), F(1, 20)
        target = -F(1, 60)
        self.assertEqual(F(5, 6)+2*(1-q)-q, target)
        self.assertEqual(small+F(5, 6)-q, target)
        self.assertEqual(2*den+F(5, 6)-q, target)
        self.assertLess(small+1+(small+1-q)-2*q, target)
        self.assertLess(1-2*F(2, 3), target)
        self.assertLess(1-q, F(1, 12))
        # The fourfold box convolution and its second derivative at zero.
        from math import comb
        p = sum((-1)**k*comb(4, k)*(64-32*k)**3 for k in range(2))
        ddp = sum((-1)**k*comb(4, k)*(64-32*k) for k in range(2))
        self.assertEqual(F(p, 6*32**4)+256*F(ddp, 32**4), F(1, 192))

    def test_direction_resultant(self):
        # Both cubics have x-degree at most 6. Their Sylvester determinant
        # has degree at most 36, so 37 exact evaluations certify the identity.
        from itertools import permutations

        def determinant(rows):
            from math import prod
            total = 0
            for cols in permutations(range(6)):
                term = prod(row[i] for row, i in zip(rows, cols, strict=True))
                if term:
                    sign = sum(b < a for j, a in enumerate(cols)
                               for b in cols[j+1:])
                    total += (-1)**sign*term
            return total

        for x in range(37):
            g, h = x*(1+x), 2*x+1
            a, b, da, db = 4*h, 1+6*g, 8, 6*h
            # P = (a-b*t)^2 + 4*g*(h*t-3)^3, descending coefficients.
            p = [4*g*h**3, b*b-36*g*h*h, 108*g*h-2*a*b, a*a-108*g]
            dx = [4*h**4+24*g*h*h, 2*b*db-36*h**3-144*g*h,
                  108*(h*h+2*g)-2*(da*b+a*db), 2*a*da-108*h]
            dt = [0, 3*p[0], 2*p[1], p[2]]
            d = [t-g*s for t, s in zip(dt, dx, strict=True)]
            rows = [[0]*i+v+[0]*(2-i) for v in (p, d) for i in range(3)]
            last = (3888*x**8+15552*x**7+22464*x**6+12960*x**5
                    +1248*x**4-960*x**3-32*x**2+16*x+1)
            self.assertEqual(determinant(rows), -64*g*g*h*h*(2*g-1)**3*last)
        self.assertEqual(2*F(3, 40)+F(1, 100)-F(1, 6), -F(1, 150))

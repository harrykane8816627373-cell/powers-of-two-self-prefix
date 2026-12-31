import json
from fractions import Fraction as F
from unittest import TestCase

from absolute_heads import ratio
from cell_moments import (CASES, Entry, bucket, certificate, groups,
                          modulus, score, solve, table)
from cert import Logs
from dual_bounds import ONE, ZERO, turns
from residual_bands import coefficient, phases, reconstruct, weight
from study import DATA


class CellMomentTests(TestCase):
    def test_odd_multipliers(self):
        for R in (16, 32, 64):
            for T in (4, 8, 16):
                for b in range(-R//2, R//2):
                    c = b+R//3
                    collisions = sum(bucket(b, a, R, T) == bucket(c, a, R, T)
                                     for a in range(1, R, 2))
                    self.assertLessEqual(collisions*T, R)
                for d in range(1, R):
                    close = sum(min(a*d % R, -a*d % R) < R//T
                                for a in range(1, R, 2))
                    self.assertLessEqual(close*T, R)

    def test_score_and_true_pairs(self):
        left = [Entry(i, 0, b, ZERO) for i, b in enumerate((-7, -4, 0, 4, 6, 9))]
        right = [Entry(i, 0, b, ZERO) for i, b in enumerate((-9, -4, 0, 3, 5, 6))]
        T, R = 4, modulus(10)
        for a in range(1, R, 2):
            cost = 0
            for n, pairs in groups(left, right, T, R, a):
                for l in right:
                    for e in (0, 1):
                        if n.b == l.b+e:
                            self.assertIn((l, e), pairs)
                for l, e in pairs:
                    if abs(n.b) >= T:
                        cost += ((1 << 80)+n.b**2-1)//n.b**2
                    else:
                        self.assertEqual(n.b, l.b+e)
            self.assertEqual(cost, score(left, right, T, R, a))

    def test_known_layer_and_rotation(self):
        j, Z, T = 18, 32768, 2048
        N = 1 << j
        logs = Logs(224)
        left = list(table(logs, N, Z, 24*N//25, 21*N//20, True))
        right = list(table(logs, N, Z, 121*N//100, 131*N//100, True))
        pairs, extra, _ = solve(logs, N, Z, T, left, right, None, True)
        _, times = phases(j)
        signed = [(t-(t+ONE/2).floor())*N for t in times]
        expected = sorted(z.packed(45) for z in signed if (Z**2-z**2).positive())
        self.assertTrue(expected)
        self.assertFalse(extra)
        self.assertEqual(sorted(z.packed(45) for z in pairs.values()), expected)

    def test_certificate(self):
        saved = (DATA/"cell_moments.jsonl").read_text(encoding="utf-8")
        old = (DATA/"residual_labels.jsonl").read_text(encoding="utf-8")
        for row, prior in zip(map(json.loads, saved.splitlines()),
                              map(json.loads, old.splitlines()), strict=True):
            for key in ("j", "Z", "left", "right", "near", "angles"):
                self.assertEqual(row[key], prior[key])
            self.assertEqual(row["pairs"], len(prior["pairs"]))
            for trial in row["trials"]:
                self.assertLessEqual(trial["lower"][1], row["near"][0])
                self.assertGreaterEqual(trial["lower"][1]+trial["loss"][1],
                                        row["near"][0])
        for refine in (False, True):
            self.assertEqual(certificate(*CASES[0], refine), json.loads(saved.splitlines()[0]))

    def test_polynomial_buckets(self):
        for p in (3, 5):
            def key(x, t):
                return (x % p+(x//p % p)*t+(x//(p*p))*t*t) % p
            for x in range(p**3):
                for y in range(x):
                    self.assertLessEqual(sum(key(x, t) == key(y, t)
                                             for t in range(p)), 2)

    def test_budget(self):
        a = F(19, 58)
        self.assertEqual(1-2*a/3, F(68, 87))
        self.assertEqual(4*a/5, F(38, 145))
        self.assertEqual(2*a/3, F(19, 87))
        self.assertLess(F(1, 6), 2*a/3)
        self.assertGreater(2*a/3, a/2)
        self.assertEqual(3*F(1, 25)+(F(3, 40)+F(1, 400)+F(2, 25)-F(1, 2))/2,
                         -F(41, 800))
        self.assertGreater(F(3, 80), F(1, 100)+F(1, 40))

    def test_nonzero_multiple(self):
        j, d = 36, 17189948964
        N = 1 << j
        for bits, digits in ((224, 52), (320, 64)):
            logs = Logs(bits)
            n, m, p, top, den, residual, _ = reconstruct(logs, d, digits)
            self.assertEqual((n, p), (68705982789, 5174690262))
            self.assertTrue(N < 4*d and 50*d < 13*N)
            theta = logs.two*d-logs.ten*p
            self.assertTrue((theta-logs.ln(5, 4)).positive())
            self.assertTrue((logs.ln(63, 50)-theta).positive())
            s = ratio(top, den)
            self.assertTrue((3*s-1).positive() and (2-3*s).positive())
            xi = ratio(residual, logs.ten)
            m += (xi+ONE/2).floor()
            y = xi-(xi+ONE/2).floor()
            l = n+d
            E = ratio(logs.ln(l, N)*(n-j)-logs.ln(n, N)*(l-j), logs.ten)
            J = ratio(logs.ln(n+1, n)*(l-j)-logs.ln(l+1, l)*(n-j), logs.ten)
            r = (n-j)*p+E.floor()-d*m
            self.assertEqual(r, 3871899676)
            self.assertEqual(r % 4, 0)
            real = E-E.floor()-s*J
            gap = y*d-r-real
            self.assertTrue(gap.lo <= 0 <= gap.hi)
            self.assertEqual((real*N/d).packed(40), [3238095493, 3238095494])
            self.assertEqual(y.packed(40), [247656274271, 247656274272])

    def test_strip_normalizations(self):
        # The midpoint rule is exact on the sampled Fourier polynomial.
        N, L, samples = 64, 4, 37
        x, y = ONE*7/19, ONE*5/23
        modes = range(-2, 3)

        def g(z):
            return sum((turns(p*z)[0] for p in modes), ZERO)/N

        for shift in (0, 4*L):
            single, double = [ZERO, ZERO], [ZERO, ZERO]
            for p in modes:
                for k in range(shift-2*L+1, shift+2*L):
                    q = k-p
                    for i, phase in enumerate(turns(p*x+q*y)):
                        term = phase*coefficient(L, k-shift)/(4*N*L**4)
                        single[i] += term
                        if q in modes:
                            double[i] += term
            integrals = [ZERO, ZERO]
            for j in range(samples):
                t = ONE*(2*j+1)/(2*samples)
                factor = N*g(x-t)*g(y-t)*weight(L, t)/samples
                for i, phase in enumerate(turns(shift*t)):
                    integrals[i] += factor*phase
            for i, phase in enumerate(turns(shift*y)):
                direct = g(x-y)*weight(L, y)*phase
                for a, b in ((single[i], direct), (double[i], integrals[i])):
                    self.assertLessEqual(max(a.lo, b.lo), min(a.hi, b.hi))

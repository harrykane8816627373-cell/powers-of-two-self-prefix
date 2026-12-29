import json
from fractions import Fraction
from math import gcd
from unittest import TestCase

from cert import I, Logs
from blocks import cube_root
from dual_bounds import Ball, LN2, LN10, ONE, ZERO, S, log_ratio
from rays import BITS, E, N, profile, ray_kernel
from study import DATA


class RayTests(TestCase):
    def test_signed_determinants_and_phase_linearization(self):
        p, q, n = 930099, 3089722, 767
        A = pow(p, -1, q)
        B = (A*p-1)//q
        a, b = n*q+E*A, n*p+E*B
        low = cube_root(N*N*S**3)
        H = Ball(low, low+1)

        def phase(d, r):
            if d < 0:
                return -phase(-d, -r)
            return d*(1-log_ratio(d, LN2*d-LN10*r))/LN10

        for g in (1, 2, 5):
            for b1 in (1, -1, 7, -7):
                for shift in (2, -2*g-1):
                    F = E*shift+(-b1*pow(n, -1, E)) % E
                    m, rem = divmod(b1+n*F, E)
                    self.assertEqual(rem, 0)
                    k, s = m*q+F*A, m*p+F*B
                    j, r = k+g*a, s+g*b
                    self.assertEqual(j*s-r*k, g*b1)
                    self.assertEqual(Fraction(a*F+q*b1, E), k)
                    for d, t in ((j, r), (k, s)):
                        self.assertEqual((d*p-t*q)*a-E*d, -q*b1)
                        self.assertGreater(d*(d*p-t*q), 0)
                        omega = H*abs(d*p-t*q)/abs(d)
                        self.assertTrue((1000*omega-15).positive() and (46-1000*omega).positive())
                    err = phase(j, r)-phase(k, s)-g*phase(a, b)
                    # |F0''| < 3 and (3/2)*1.12**2 < 2 on the patch.
                    bound = 2*b1**2*N**2*(ONE/abs(j)+ONE/abs(k))/(a*a)
                    self.assertLess(max(abs(err.lo), abs(err.hi)), bound.lo)

    def test_slice_and_phase(self):
        rows = [json.loads(line) for line in (DATA/"rays.jsonl").read_text().splitlines()]
        self.assertEqual(len(rows), 96)
        self.assertEqual({(r["p"], r["n"]) for r in rows},
                         {(p, n) for p in (930099, 951405) for n in range(761, 856, 2)})
        self.assertEqual(sum(r["first"][0] > 0 for r in rows), 47)
        self.assertEqual(sum(r["full"][0] > 0 for r in rows), 33)
        self.assertEqual(sum(r["first"][0]*r["full"][0] < 0 for r in rows), 14)
        l = Logs(320)
        for r in rows:
            p, q, a, b = (r[key] for key in ("p", "q", "a", "b"))
            self.assertEqual((a*p-b*q, gcd(a, b)), (E, 1))
            self.assertTrue(26**3*N**2 < (25*q)**3 < 28**3*N**2)
            L = l.two*a-l.ten*b
            logx = I(l.ln(a*l.S, L.hi).lo, l.ln(a*l.S, L.lo).hi)
            h = ((I(l.S, l.S)-logx)*(a << BITS)).floor_ratio(l.ten)
            self.assertEqual(h % (1 << BITS), r["frac_sigma"][0])
            for key in ("first", "full"):
                self.assertGreater(r[key][0]*r[key][1], 0)
            self.assertTrue(-9*(1 << BITS) < r["t"][0]*100 < r["t"][1]*100 < -4*(1 << BITS))

    def test_sign_flip_and_refinement(self):
        r = profile(930099, 3089722, 767)
        self.assertEqual(r["a"], 2446464870)
        self.assertGreater(r["first"][0], 0)
        self.assertLess(r["full"][1], 0)
        a, b = r["full"]
        x, y = profile(930099, 3089722, 767, 256)["full"]
        self.assertTrue(a <= x <= y <= b)
        with self.assertRaises(ValueError):
            profile(930099, 3089722, 768)

    def test_periodicity_and_sinc_zero(self):
        for t in (ZERO, ONE/3, -ONE/5):
            first, full, _ = ray_kernel(25*ONE, t, 16)
            self.assertTrue(first.lo <= 0 <= first.hi)
            self.assertTrue(full.lo <= 0 <= full.hi)
        a = ray_kernel(ONE/2, ONE/7, 48)[1]
        b = ray_kernel(ONE/2, ONE/7+1234567, 48)[1]
        self.assertEqual(a.packed(30), b.packed(30))
        self.assertLess(a.hi-a.lo, S//100)

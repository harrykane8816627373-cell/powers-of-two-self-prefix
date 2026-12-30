import json
from unittest import TestCase

from cert import Logs
from dual_bounds import ONE
from residual_bands import phases
from residual_labels import angle_count, certificate, endpoints, floor_sum, window
from study import DATA


class LabelTests(TestCase):
    def test_signed_floor_sum(self):
        for modulus in range(1, 13):
            for a in range(-8, 13):
                for b in range(-12, 14, 3):
                    for n in (0, 1, 7, 28):
                        self.assertEqual(floor_sum(n, modulus, a, b),
                                         sum((a*i+b)//modulus for i in range(n)))

    def test_endpoints_against_direct_logs(self):
        N = 1 << 17
        low, high = N-1550, N+2018
        logs = Logs(256)
        for Z in (1, 72, 1024):
            direct = []
            for n in range(low, high+1):
                f = logs.two*n-logs.ln(n)
                m = (f*2+logs.ten).floor_ratio(logs.ten*2)
                y = (f-logs.ten*m)*N
                if (logs.ten*(Z+1)+y).positive() and (logs.ten*(Z+1)-y).positive():
                    direct.append((n, m))
            for parts in (1, 2):
                actual = endpoints(Logs(192), N, Z, low, high, parts)
                self.assertEqual(sorted((n, m) for n, m, y in actual), direct)

    def test_difference_cross_check(self):
        j, Z = 22, 1 << 11
        angles, t = phases(j)
        self.assertEqual(angle_count(Logs(192), 1 << j), angles)
        selected = [x for x in t if (ONE*Z**2-((x-(x+ONE/2).floor())*(1 << j))**2).positive()]
        self.assertEqual(len(selected), len(window(j, Z)[2]))
        # A smaller layer with a wider strip includes at least one actual pair.
        j, Z = 18, 1 << 15
        angles, t = phases(j)
        self.assertEqual(angle_count(Logs(192), 1 << j), angles)
        expected = sorted(x.packed(48) for x in t
                          if (ONE*Z**2-((x-(x+ONE/2).floor())*(1 << j))**2).positive())
        actual = sorted(x.packed(48) for x in window(j, Z)[2].values())
        self.assertTrue(expected)
        self.assertEqual(expected, actual)

    def test_margin_arithmetic(self):
        # Discriminant check for the cubic at F=4, after clearing denominators.
        a, b, c, d = -29160, 14641, -2178, 81
        disc = b*b*c*c-4*a*c**3-4*b**3*d-27*a*a*d*d+18*a*b*c*d
        self.assertEqual(disc, 7737780960)
        for v in range(1, 51):
            self.assertEqual(2*(1+6*v)**3-27*v*(1+4*v)**2, 2+9*v)

    def test_finite_bounds(self):
        rows = [json.loads(line) for line in
                (DATA/"residual_labels.jsonl").read_text(encoding="utf-8").splitlines()]
        self.assertEqual(rows[0], certificate(22, 2048))
        self.assertEqual(rows[-1]["j"], 51)
        self.assertEqual(len(rows[-1]["pairs"]), 2)
        for row in rows:
            self.assertEqual(angle_count(Logs(384), 1 << row["j"]), row["angles"])
            self.assertLessEqual(row["full"][0], row["near"][0])
            self.assertLessEqual(row["near"][1], row["full"][1])
        self.assertLess(rows[-1]["full"][1], 0)

from fractions import Fraction as F
import json
from unittest import TestCase

from absolute_heads import (certificate, contains, differences, enclose,
                            head_places, ratio, snapshot)
from cert import Logs
from residual_bands import reconstruct
from study import DATA


def determinant(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum((-1)**i*x*determinant([row[:i]+row[i+1:] for row in rows[1:]])
               for i, x in enumerate(rows[0]) if x)


class HeadTests(TestCase):
    def test_precision_budget(self):
        for j in range(8, 701):
            self.assertGreaterEqual(10**(2*head_places(j)), j*j << (3*j))

    def test_head_encloses_both_signed_log_residuals(self):
        j, logs = 18, Logs(256)
        sides = set()
        for d in differences(logs, j):
            n, base, p, top, bot, residual, _ = reconstruct(logs, d, 46)
            carry = (residual*2+logs.ten).floor_ratio(logs.ten*2)
            s, z, raw = enclose(logs, j, n, n+d, base+carry, p)
            exact_z = ratio((residual-logs.ten*carry)*(1 << j), logs.ten)
            self.assertTrue(contains(s, ratio(top, bot)))
            self.assertTrue(contains(z, exact_z))
            self.assertGreater(raw.lo, exact_z.hi)
            sides.add(carry)
        self.assertEqual(sides, {0, 1})

    def test_projection_resultant(self):
        # At x=r=1, use F'' and its two derivatives from F'=-F(1+F).
        c0, c1, c2 = 6, -26, 150
        p = [-2*c0, -2*(c0+c1), -c0*c0]
        px = [-6*c0, -6*(c0+c1)-2*c1, -6*c0*c0]
        py = [-2*c1, -2*(c1+c2), -2*c0*c1]
        jac = [a*c0+2*b for a, b in zip([0]+px, py+[0])]
        self.assertEqual(jac, [104, -712, 1656, -1296])
        rows = [[0]*i+q+[0]*(5-len(q)-i)
                for q in (p, jac) for i in range(6-len(q))]
        self.assertEqual(determinant(rows), -6303744)

    def test_exponent_inequalities(self):
        # The three shifts all have size at most R**(1/100).
        self.assertLessEqual(F(-31, 100)+3*F(1, 100), F(-28, 100))
        self.assertGreater(F(1, 100)/8, F(1, 1000))
        for eps in (F(1, 100), F(1, 1000)):
            e, z = F(5, 6)-eps, F(5, 6)-eps/3
            self.assertLess(max(e-2*z, F(5, 6)-1-z, F(2, 3)-2*z), -F(5, 6))

    def test_default_and_refined(self):
        saved = (DATA/"absolute_heads.jsonl").read_text(encoding="utf-8")
        self.assertEqual(snapshot(), saved)
        self.assertEqual(snapshot(True), saved)

    def test_large_differences(self):
        saved = (DATA/"absolute_heads_large.jsonl").read_text(encoding="utf-8")
        samples = [json.loads(line) for line in saved.splitlines()]
        self.assertEqual([row["window"]["j"] for row in samples], [55, 61])
        for row in samples:
            win = row["window"]
            for refine in (False, True):
                heads = certificate(win["j"], win["Z"], win["pairs"], refine)
                self.assertEqual(row["heads"], heads)
                self.assertEqual(win["near"], heads["eigen"])
            self.assertLess(win["full"][1], 0)
            self.assertEqual(win["full"][1], win["near"][1])

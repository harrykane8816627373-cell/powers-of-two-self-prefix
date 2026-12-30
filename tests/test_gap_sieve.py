import json
from unittest import TestCase

from cert import Logs, Unresolved, power_floor
from gap_sieve import BASE, LIMIT, SECOND, START, audit, margin, slopes, strip
from study import DATA


class GapTests(TestCase):
    def test_small_strip_against_independent_enumeration(self):
        # The strip is narrower than ln(10). Direct integer powers give p.
        logs = Logs(256)
        for start, limit, modulus in [(400, 300, 10), (5000, 1000, 196)]:
            direct = set()
            for d in range(1, limit+1):
                p = len(str(1 << d))-1
                value = logs.ln(1 << d, 10**p)*start
                if value.hi < (d+1)*logs.S:
                    direct.add((d, p))
                else:
                    self.assertGreaterEqual(value.lo, (d+1)*logs.S)
            self.assertTrue(any(d % modulus == 0 for d, p in direct))
            for base in [(3, 10), (59, 196)]:
                found = [(d, p) for d, p, _ in slopes(logs, start, limit, base)]
                self.assertEqual(sorted(found), sorted(direct))
        with self.assertRaises(ValueError):
            strip(logs, 500, 100, (6, 20))
        with self.assertRaises(Unresolved):
            next(slopes(Logs(112)))

    def test_strip_and_margin(self):
        logs = Logs(512)
        self.assertEqual(strip(logs, START, LIMIT, BASE), (-88, 746))
        self.assertEqual(strip(logs, START, LIMIT, SECOND), (-1396, 166))
        row = json.loads((DATA/"gap_sieve.jsonl").read_text(encoding="utf-8"))
        self.assertEqual((row["slopes"], row["unresolved"]), (171300, []))
        bound, d, p = row["min_margin_d_p"]
        interval = logs.two*d-logs.ten*p
        self.assertGreater(interval.lo, 0)
        self.assertLess(interval.hi*START, (d+1)*logs.S)
        self.assertEqual(margin(logs, START, d, interval), bound)
        self.assertGreater(bound, 1)
        a = audit(384, BASE, limit=10**16)
        self.assertEqual(a, audit(512, SECOND, limit=10**16))
        self.assertEqual(a["min_gap_candidate"], row["min_gap_candidate"])
        self.assertTrue(a["slopes"])
        self.assertEqual(a["unresolved"], [])

    def test_actual_hits_can_fail_the_floor_test(self):
        logs = Logs(256)
        n, k = 77075, 113939
        self.assertEqual(power_floor(n, 23197), n)
        self.assertEqual(power_floor(k, 34294), k)
        d = k-n
        p = (logs.two*d).floor_ratio(logs.ten)
        self.assertEqual(p, 34294-23197)
        self.assertGreater((logs.two*d-logs.ten*p-logs.ln(k, n)).lo, 0)

    def test_vertical_support_on_known_sample(self):
        logs = Logs(512)
        rows = [json.loads(s) for s in (DATA/"isolation.jsonl").read_text().splitlines()]
        points = [(6, 1), (10, 2), (1542, 461)] + [(r["k"], r["m"]) for r in rows]
        self.assertEqual(len(points), 36)
        for n, p in points:
            self.assertEqual(power_floor(n, p, 220), n)
            gap = logs.two*n-logs.ten*p-logs.ln(n)
            length = logs.ln(n+1, n)
            self.assertGreater(gap.lo, 0)
            self.assertLess(gap.hi, length.lo)
            for j in (n.bit_length()-1, n.bit_length()):
                # min(t,1-t) <= 2^(-j/100), so the vertical weight is zero.
                upper = min(gap.hi, length.hi-gap.lo)
                self.assertLess((upper**100) << j, length.lo**100)

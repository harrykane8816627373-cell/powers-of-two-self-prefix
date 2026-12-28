import json
from decimal import Decimal, localcontext
from random import Random
from unittest import TestCase
from cert import Logs, I, Scale, Unresolved, power_floor
from study import DATA, roots


class Bounds(TestCase):
    def test_log_enclosures(self):
        rng = Random(913)
        with localcontext() as ctx:
            ctx.prec = 110
            for bits in (48, 97, 211):
                l = Logs(bits)
                for _ in range(60):
                    a, b = rng.randrange(1, 10**55), rng.randrange(1, 10**35)
                    for x, y in [(a, b), (b, a)]:
                        z = l.ln(x, y)
                        v = (Decimal(x)/y).ln()*l.S
                        self.assertLessEqual(z.lo, v)
                        self.assertGreaterEqual(z.hi, v)

    def test_ambiguity(self):
        with self.assertRaises(Unresolved):
            I(-1, 0).positive()
        with self.assertRaises(Unresolved):
            I(-5, -2).floor_ratio(I(3, 4))
        with self.assertRaises(Unresolved):
            list(Logs(24).lowers(10))
        with self.assertRaises(ValueError):
            Scale(Logs(), 1, 3)

    def test_power_bounds(self):
        for k in range(1, 4100, 13):
            m = max(0, len(str(2**k))-9)
            self.assertEqual(power_floor(k, m), (2**k)//10**m)
        self.assertEqual(power_floor(12569761, 3783868), 12569768)
        with self.assertRaises(Unresolved):
            power_floor(500, 147, 2)

    def test_cf(self):
        self.assertEqual(list(Logs().lowers(5)),
                         [(3,10), (59,196), (643,2136), (8651,28738), (21306,70777)])


class Experiment(TestCase):
    def test_right_branch_against_bigints(self):
        for p, q in [(0,1), (1,4), (3,10), (2,7)]:
            s = Scale(Logs(), p, q)
            a, b = s.x+1, 3200
            direct = []
            for k in range(a, b+1):
                y = str(1 << k)
                if y.startswith(str(k)):
                    m = len(y)-len(str(k))
                    direct.append((k, m, q*m-p*k))
            self.assertEqual(s.scan_right(a, b)[2], direct)
            with self.assertRaises(ValueError):
                s.scan_right(s.x, b)

    def test_roots(self):
        for row in roots(5, 192, 26):
            p, q, h = row["p"], row["q"], row["h"]
            k, m, side = row["k"], row["m"], row["side"]
            self.assertEqual(p*k+h, q*m)
            self.assertLessEqual(row["distance_hi"] - row["distance_lo"], 1)
            self.assertGreaterEqual(row["distance_lo"], 0)
            self.assertLessEqual(row["distance_hi"], q*2**26)
            s = Scale(Logs(256), p, q)
            for key, sign in [("distance_lo", True), ("distance_hi", False)]:
                t = k*2**26-side*row[key]
                self.assertEqual(s.g(h, t, 2**26).positive(), sign)

    def test_known_hits(self):
        for p, q, h, k in [(59,196,-813,77075), (97879,325147,-3676889,2111259099790)]:
            scale = Scale(Logs(), p, q)
            row = scale.near(h, 1)
            self.assertEqual(row["k"], k)
            self.assertTrue(row["hit"])
            self.assertEqual(power_floor(k,row["m"]), k)
            self.assertEqual(scale.scan_right(k,k)[2], [(k,row["m"],h)])

    def test_stored_claims(self):
        for text in (DATA/"roots.jsonl").read_text().splitlines():
            r = json.loads(text)
            self.assertEqual(power_floor(r["k"], r["m"], 240), r["floor_Y"])
            self.assertEqual(r["hit"], r["floor_Y"] == r["k"])
        for text in (DATA/"bands.jsonl").read_text().splitlines():
            r = json.loads(text)
            for hit in r["hits"]:
                self.assertTrue(r["first"] <= hit["k"] <= r["last"])
                self.assertEqual(power_floor(hit["k"], hit["m"]), hit["k"])

import json
from math import gcd
from random import Random
from unittest import TestCase

from blocks import (START, LIMIT, Finder, Line, cube_root, slope, negative_interval,
                    subtract, scan)
from cert import Logs, I, power_floor
from pairs import audit, offsets
from study import DATA


def expand(result):
    return [(r["k"]+i*r["q"], r["m"]+i*r["p"])
            for r in result["runs"] for i in range(r["count"])]


class BlockTests(TestCase):
    @classmethod
    def setUpClass(cls):
        cls.f = Finder(10**40)

    def test_cube_and_slope(self):
        rng = Random(199)
        for t in range(1, 110):
            u = 1 << t
            for k in (u**3-1, u**3, u**3+1, rng.randrange(1, u**3)):
                v = cube_root(k)
                self.assertLessEqual(v**3, k)
                self.assertLess(k, (v+1)**3)
                cap = 2*v*v
                num, den = rng.randrange(u**3), u**3
                p, q = slope(num, den, cap)
                self.assertEqual(gcd(p, q), 1)
                self.assertTrue(1 <= q <= cap)
                self.assertLessEqual(cap*abs(q*num-p*den), den)

    def test_log_reduction(self):
        rng = Random(218)
        f = self.f
        ref = Logs(f.bits+96)
        for e in range(1, 135):
            for k in (2**e, 2**e-1, 2**e+rng.randrange(2**e)):
                lo, width = f.log_bounds(k)
                z = ref.ln(k)
                self.assertLessEqual(lo << 96, z.hi)
                self.assertGreaterEqual((lo+width) << 96, z.lo)

    def test_nested_intervals(self):
        for n in range(1, 12):
            for a in range(n):
                for b in range(a, n):
                    for t in (a, b):
                        self.assertEqual(negative_interval(n, t, lambda i: a <= i <= b),
                                         (a, b))
                    for u in range(a, b+1):
                        for v in range(u, b+1):
                            runs = subtract((a, b), (u, v))
                            self.assertEqual([i for r, s in runs for i in range(r, s+1)],
                                             [i for i in range(a, b+1) if not u <= i <= v])
        self.assertEqual(subtract(None, None), [])
        self.assertEqual(subtract((0, 7), None), [(0, 7)])
        with self.assertRaises(ArithmeticError):
            subtract((2, 4), (1, 3))

    def test_small_direct(self):
        direct = []
        for k in range(1, 10501):
            digits = str(1 << k)
            if digits.startswith(str(k)):
                direct.append((k, len(digits)-len(str(k))))
        self.assertEqual(direct, [(6, 1), (10, 2), (1542, 461)])
        self.assertEqual(expand(scan(10500)), direct)
        self.assertEqual(expand(scan(10**8, START)),
                         [(77075, 23197), (113939, 34294), (1122772, 337982)])
        self.assertEqual(expand(scan(77075, 77075)), [(77075, 23197)])
        self.assertEqual(expand(scan(77074, 77074)), [])

    def test_two_crossings_can_miss(self):
        f = self.f
        first = f.select(40384, 41539)
        self.assertEqual(first, Line(59, 196, -827, 40493, 6))
        ks = [first.first+i*first.q for i in range(first.n)]
        self.assertEqual([power_floor(k, (first.p*k+first.h)//first.q)-k for k in ks],
                         [21, 1, -19, -37, -55, -73])
        self.assertEqual(f.runs(first), [])
        line = f.select(21964059450, 21971899449)
        self.assertEqual(line, Line(528003, 1753988, -17377635, 21965240081, 4))
        self.assertEqual([f.interval(line, e) for e in (0, 1)], [(1, 2), (1, 2)])
        self.assertEqual(f.runs(line), [])
        ks = [line.first+i*line.q for i in range(line.n)]
        self.assertEqual([power_floor(k, (line.p*k+line.h)//line.q)-k for k in ks],
                         [134, -30, -54, 63])

    def test_valleys_against_every_sign(self):
        f = self.f
        ref = Logs(256)
        rng = Random(3431)
        for p, q in [(59, 196), (643, 2136), (3, 10), (4, 13)]:
            L = ref.two*q-ref.ten*p
            center = q*ref.S//L.lo if L.lo > 0 else 10**5
            for _ in range(15):
                k0 = max(START, center-rng.randrange(160)*q)
                m0 = (ref.two*k0-ref.ln(k0)).floor_ratio(ref.ten)+rng.randrange(-1, 3)
                line = Line(p, q, q*m0-p*k0, k0, rng.randrange(1, 200))
                for e in (0, 1):
                    indices = []
                    for i in range(line.n):
                        k, m = k0+q*i, m0+p*i
                        if not (ref.two*k-ref.ten*m-ref.ln(k+e)).positive():
                            indices.append(i)
                    self.assertEqual(f.interval(line, e),
                                     (indices[0], indices[-1]) if indices else None)

    def test_snapshot_independent_powers_and_reblocking(self):
        row = json.loads((DATA/"blocks.jsonl").read_text())
        self.assertEqual((row["start"], row["limit"], row["hits"]), (1, LIMIT, 17))
        self.assertEqual(len(expand(row)), row["hits"])
        for k, m in expand(row):
            self.assertEqual(power_floor(k, m, 180), k)
            if k >= START:
                # Use a different precision, left endpoint and final truncation.
                a = k-cube_root(k)**2//3
                b = k+cube_root(k)**2//4
                line = self.f.select(a, b)
                self.assertIsNotNone(line)
                self.assertEqual(line.p*k+line.h, line.q*m)
                i, r = divmod(k-line.first, line.q)
                self.assertEqual(r, 0)
                self.assertTrue(any(l <= i <= u for l, u in self.f.runs(line)))

    def test_isolated_known_examples(self):
        # Separate windows around known examples. No coverage between windows.
        for k in (58173967188123041539, 6005715989107241330968, 17950946810149013955464):
            r = scan(k+10**13, k-10**13)
            self.assertEqual([j for j, m in expand(r)], [k])

    def test_pair_conditions(self):
        l = Logs(256)
        # q=1, X=1000 gives s=c-3, far from the next integer.
        below, above, ten = offsets(l, I(l.S//1000, l.S//1000+1), 1)
        self.assertTrue((above*6-ten).positive())
        self.assertFalse((below*2-ten).positive())
        # q=1, X=3000 gives s=c-log10(3000), just below -3.
        below, above, ten = offsets(l, I(l.S//3000, l.S//3000+1), 1)
        self.assertFalse((above*6-ten).positive())
        self.assertTrue((below*2-ten).positive())
        self.assertEqual(audit(3)["pair_checked"], 0)
        quick = audit(400)
        self.assertEqual(quick["passed_size"], [98, 176])
        self.assertEqual(quick["gap_survivors"], [])
        row = json.loads((DATA/"pairs.jsonl").read_text())
        self.assertEqual((row["N_power"], row["checked"], row["pair_checked"]),
                         (2000, 985, 984))
        self.assertEqual(row["gap_survivors"], [])
        self.assertEqual(row["passed_both"], [])

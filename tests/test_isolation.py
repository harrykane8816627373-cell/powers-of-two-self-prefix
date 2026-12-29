from fractions import Fraction as F
import json
from random import Random
from unittest import TestCase

from blocks import START, Finder, cube_root
from cert import Logs, power_floor
from isolation import UNIT, original_block, phase_arcs, true_block
from study import DATA


class Isolation(TestCase):
    def test_jump_and_shared_boundaries(self):
        a = START
        for _ in range(15000):
            b = a+cube_root(a)**2-1
            self.assertEqual(original_block(a), (a, b))
            self.assertEqual(original_block(b), (a, b))
            a = b+1
        rng = Random(231)
        for digits in (15, 25, 60, 144):
            for _ in range(10):
                k = rng.randrange(10**digits, 10**(digits+1))
                a, b = original_block(k)
                self.assertTrue(a <= k <= b)
                self.assertEqual(b+1-a, cube_root(a)**2)
                self.assertEqual(original_block(a-1)[1], a-1)
                self.assertEqual(original_block(b+1)[0], b+1)

    def test_profiles_by_independent_powers(self):
        rows = list(map(json.loads, (DATA/"isolation.jsonl").read_text().splitlines()))
        self.assertEqual([r["index"] for r in rows], list(range(4, 37)))
        self.assertEqual(sum(r["n"] == 1 for r in rows), 23)
        self.assertEqual(sum(r["J0"] is None for r in rows), 27)
        for r in rows:
            self.assertEqual(true_block(r["k"], 512)["position_lo_40"], r["position_lo_40"])
            self.assertEqual(original_block(r["k"]), (r["a"], r["b"]))
            self.assertTrue(0 <= r["first"]-r["a"] < r["q"])
            self.assertEqual((r["b"]-r["first"])//r["q"]+1, r["n"])
            errors = []
            for i in range(r["n"]):
                k = r["first"]+i*r["q"]
                m, rem = divmod(k*r["p"]+r["h"], r["q"])
                self.assertEqual(rem, 0)
                errors.append(power_floor(k, m, 160)-k)
            self.assertEqual([i for i, v in enumerate(errors) if not v], [r["i"]])
            for e in (0, 1):
                indices = [i for i, v in enumerate(errors) if v < e]
                self.assertEqual(r["J"+str(e)], [min(indices), max(indices)] if indices else None)

    def test_phase_endpoints_and_central_gap(self):
        r = json.loads((DATA/"arcs.jsonl").read_text())
        l = Logs(320)
        arcs = r["arcs"]
        self.assertEqual(len(arcs), 26)
        f = Finder(10*r["N"])
        pad = (r["radius"]*f.S+r["N"]-1)//r["N"]
        seen = set()
        singletons = 0
        for z in arcs:
            k, m = z["k"], z["m"]
            a, b = original_block(k)
            self.assertTrue(r["N"] <= a <= k <= b < 10*r["N"])
            self.assertNotIn(a, seen)
            seen.add(a)
            line = f.select(a, b, pad=pad)
            self.assertEqual(line.q*m-line.p*k, line.h)
            singletons += line.n == 1
            if k in (1257941445848606, 1007211144026567):
                self.assertEqual(line.n, 1)
                for e in (0, 1):
                    self.assertEqual(f.interval(line, e),
                                     None if k == 1257941445848606 else (0, 0))
            x = z["endpoints_lo_40"]
            self.assertLess(x[0], x[1])
            for e in (0, 1):
                t = (l.ln(k+e)+l.ten*m-l.two*k)*(UNIT*r["N"])
                self.assertEqual(t.lo//l.S, x[e])
                self.assertEqual(t.hi//l.S, x[e])
            self.assertTrue(x[0] > 0 or x[1] < -1)
        self.assertEqual(singletons, 14)
        self.assertEqual(sum(z["endpoints_lo_40"][1] < 0 for z in arcs), 11)
        self.assertEqual(max(z["endpoints_lo_40"][1] for z in arcs
                             if z["endpoints_lo_40"][1] < 0), -464190217095)
        self.assertEqual(min(z["endpoints_lo_40"][0] for z in arcs
                             if z["endpoints_lo_40"][0] > 0), 22376674691)

    def test_padding_and_direct(self):
        f = Finder(10000)
        with self.assertRaises(ValueError):
            f.select(5000, 5100, pad=f.S)
        N = 10**9
        arcs = phase_arcs(N, 1)["arcs"]
        self.assertTrue(arcs)
        # Independent check of a subinterval and of all listed witnesses.
        l = Logs(192)
        expected = set()
        sample = range(2455890700, 2455891900)
        for k in sample:
            m = (l.two*k-l.ln(k)).floor_ratio(l.ten)
            for j in (m, m+1):
                left = (l.ln(k)+l.ten*j-l.two*k)*N
                right = (l.ln(k+1)+l.ten*j-l.two*k)*N
                if left.hi <= l.S and right.lo > -l.S:
                    expected.add((k, j))
        self.assertIn((2455891300, 739296938), expected)
        self.assertEqual(expected, {(z["k"], z["m"]) for z in arcs
                                    if z["k"] in sample})
        for z in arcs:
            self.assertEqual(power_floor(z["k"], z["m"])-z["k"], z["error_floor"])

    def test_exponents(self):
        a, b, r = F(27, 73), F(22, 73), F(49, 73)
        self.assertEqual(1+3*a-7*b, 0)
        self.assertEqual(12-8*a-30*b, 0)
        self.assertLess(13*(1-a-2*b)-F(1, 2), 0)
        self.assertLess(6*a-1-5*b, 0)
        self.assertEqual(a+b, r)
        self.assertGreater(r, F(2, 3))
        self.assertLess(a+4*r/3-1, b)
        self.assertLess((5*a+r)/2-1, b)
        self.assertEqual(4*b-1, F(15, 73))
        self.assertLess(2-4*a-2*b, 0)

import json
from unittest import TestCase

from cert import Logs, Scale, power_floor
from layers import domain
from study import DATA
from windows import count, first_point


class Windows(TestCase):
    def test_integer_powers_and_translated_boundary(self):
        log = Logs(256)
        for p, q in log.lowers(2):
            s = Scale(log, p, q)
            row = count(s)
            a, b = domain(s)
            actual = [0]*len(row["counts"])
            for h in range(a, b+1):
                k, m = first_point(s, h)
                point = s.near(h, 1)
                self.assertEqual((k, m), (point["k"], point["m"]))
                self.assertLess(1 << (k-q), (k-q)*10**(m-p))
                self.assertGreaterEqual(1 << k, k*10**m)
                for i in range(len(actual)):
                    width = 1 << i
                    inside = (1 << k) < (k+width)*10**m
                    # q log(Y/(k+B)) = g(h,k+B) - L B, in scaled units.
                    self.assertEqual(inside, not (s.g(h, k+width)-s.L*width).positive())
                    actual[i] += inside
            self.assertEqual(actual, row["counts"])

    def test_filter_matches_direct(self):
        log = Logs()
        for p, q in log.lowers(3):
            s = Scale(log, p, q)
            fast, full = count(s), count(s, direct=True)
            self.assertLessEqual(fast.pop("checked"), full.pop("checked"))
            self.assertEqual(fast, full)

    def test_snapshots_against_layers_and_powers(self):
        def read(name):
            return [json.loads(line) for line in
                    (DATA/name).read_text(encoding="utf-8").splitlines()]
        rows, layers = read("windows.jsonl"), read("layers.jsonl")
        self.assertEqual(len(rows), len(layers))
        self.assertEqual(sum(r["layers"] for r in rows), 66122695)
        for r, old in zip(rows, layers):
            for key in ("p", "q", "layers", "floor_X"):
                self.assertEqual(r[key], old[key])
            self.assertEqual(r["hits"], [h["k"] for h in old["hits"]])
            self.assertEqual(len(r["hits"]), r["counts"][0])
            self.assertEqual(r["counts"], sorted(r["counts"]))
            self.assertEqual(r["cap"], 1 << (len(r["counts"])-1))
            self.assertLessEqual(r["cap"]**416, r["floor_X"]**131)
            self.assertLess(r["floor_X"]**131, (2*r["cap"])**416)
            if r["minimum"] is not None:
                point = r["minimum"]
                error = power_floor(point["k"], point["m"], 180)-point["k"]
                self.assertEqual(error, point["error_floor"])
                self.assertEqual(error.bit_length(),
                                 next(i for i, n in enumerate(r["counts"]) if n))

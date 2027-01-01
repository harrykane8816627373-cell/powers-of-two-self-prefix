import json
import unittest

from cert import Logs, Scale
from root_series import CASES, certify, search
from study import DATA


class RootSeriesTests(unittest.TestCase):
    def test_nearest_on_both_sides(self):
        for d in (8, 9, 10, 11, 20, 24):
            row = search(d, 3*d//4+1)
            scale = Scale(Logs(384), row["p"], row["q"])
            h = row["h"]
            self.assertEqual(h, scale.h0()+row["offset"])
            k = row["k"]
            self.assertEqual(row["m"]*scale.q-scale.p*k, h)
            self.assertTrue(scale.g(h, k).positive())
            self.assertFalse(scale.g(h, k-row["side"]*scale.q).positive())
            self.assertGreater(4*row["common"], 3*d)

    def test_exact_inputs_and_carry(self):
        self.assertEqual(certify(4, 4, 1542, 461)["floor_Y"], 1542)
        for k in range(1000, 2000, 7):
            power = 1 << k
            m = len(str(power))-4
            y = power//10**m
            self.assertEqual(bool(certify(4, 1, k, m)), k <= y < 2000)
        with self.assertRaises(ValueError):
            search(8, 9)

    def test_all_recorded_widths(self):
        rows = [json.loads(line) for line in
                (DATA/"root_series.jsonl").read_text(encoding="utf-8").splitlines()]
        self.assertEqual([r["d"] for r in rows], [*range(4, 201), 500, 1000])
        for r in rows:
            d = r["d"]
            self.assertGreater(4*r["common"], 3*d)
            self.assertEqual(len(str(r["k"])), d)
            self.assertLessEqual(r["k"], r["floor_Y"])
            self.assertEqual(str(r["k"])[:r["common"]], str(r["floor_Y"])[:r["common"]])
            if d in CASES:
                self.assertEqual((r["wanted"], r["offset"]), CASES[d])

import unittest
from fractions import Fraction as F
from math import factorial

from cert import Logs, Scale
from grid_overlap import exponents, lag_count, links, neighbours, phase_sample, tables, window
from prefix_bound import pair


class OverlapTests(unittest.TestCase):
    def test_signed_windows_by_powers(self):
        for d, left, right in ((1, 0, 1), (2, -3, 1), (3, 0, 3), (4, -1, 2)):
            expected = []
            for k in range(64*d, 128*d):
                raw = (d**d) << k
                for m in range(k+1):
                    if (k+d*left)**d*10**m <= raw < (k+d*right)**d*10**m:
                        expected.append((k, m))
            self.assertEqual(list(window(64, d, left, right)), expected)

    def test_grid_bins(self):
        self.assertEqual(tables(14, 28, 93)["hits"], [])
        self.assertEqual(tables(16, 59, 196)["hits"], [[77075, 23197], [113939, 34294]])
        with self.assertRaises(ValueError):
            tables(14, 59, 196)

    def test_lags_by_join(self):
        N, B = 1 << 16, 8
        left = list(window(N, 2, -B, 1))
        right = list(window(N, 3, 0, B))
        for p, q in ((323, 1073), (382, 1269), (264, 877)):
            scale = Scale(Logs(), p, q)
            for j in (-2, -1, 1, 2):
                expected = sum((2*r-3*k, 2*s-3*m) == (q*j, p*j)
                               for k, m in left for r, s in right)
                self.assertEqual(lag_count(N, B, scale, j), expected)
            with self.assertRaises(ValueError):
                lag_count(N, B, scale, 0)

    def test_adjacent_interior_by_powers(self):
        scale = Scale(Logs(), 3, 10)
        pairs = list(neighbours(scale, 24))
        self.assertEqual(len(pairs), 65)
        for first, second in pairs:
            for k, m, d in (first, second):
                raw = (10*d)**d << k
                self.assertLess((10*k+d)**d*10**m, raw)
                self.assertLess(raw, (10*k+9*d)**d*10**m)
                self.assertEqual(10*m-3*k, d*scale.h0())
            k, m, d = first
            r, s, e = second
            self.assertEqual((d*r-e*k, d*s-e*m), (10, 3))

    def test_same_nonzero_pairs(self):
        row = phase_sample()
        self.assertEqual([pair[0] for pair in row["common"]], [-1, 1, -12])
        self.assertEqual(row["hits"], [[], [[351794, 105895]]])
        self.assertEqual((249997 << 351794)//(250000*10**105895), 351794)
        self.assertNotEqual((1 << 351794)//10**105895, 351794)

    def test_nonparallel_links(self):
        joined = links()["joined"]
        self.assertEqual([row[:2] for row in joined], tables(16, 59, 196)["hits"])
        self.assertEqual(sum(a*b for _, _, a, b in joined), 10)

    def test_exponent_endpoints_and_sieve(self):
        rows = list(exponents())
        self.assertEqual(len(rows), 50)
        self.assertEqual(max(r[3] for r in rows), -F(971, 64800000))
        self.assertEqual(max(r[4] for r in rows), 0)
        self.assertEqual(pair("ABAABAAAB"), (F(19, 162), F(347, 486)))
        self.assertEqual(F(11, 72)-F(3819, 25000), F(1, 56250))
        self.assertLess(F(4096*4**65, factorial(65)), F(1, 1000))


if __name__ == "__main__":
    unittest.main()

import unittest
from grid_overlap import window
from primitive_links import differences, layer, wide_table


class PrimitiveLinksTests(unittest.TestCase):
    def test_all_integer_windows(self):
        for n in (16, 18):
            N = 1 << n
            _, _, B, rows = wide_table(n)
            self.assertEqual([r[:2] for r in rows], list(window(N, 1, -B, B)))
            for i, (a, b) in enumerate(((-B, 1), (0, B), (-3*B//4, -B//2),
                                        (B//2, 3*B//4)), 2):
                self.assertEqual([r[:2] for r in rows if r[i]],
                                 list(window(N, 1, a, b)))

    def test_signed_half_open_windows(self):
        ends = [(k, 3*k) for k in range(10, 20)]
        self.assertEqual(differences(14, 42, ends, 1, 10, 2), [(2, 6), (3, 9)])
        self.assertEqual(differences(15, 45, ends, 1, 10, 2), [(-3, -9), (-2, -6)])

    def test_small_layer_may_miss(self):
        row = layer(20)
        self.assertEqual(row["primitive_edges"], [2, 2])
        self.assertEqual(row["centers"][0]["k"], 1122772)
        self.assertEqual(row["centers"][0]["primitive"], [1, 0])

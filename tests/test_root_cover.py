from itertools import combinations_with_replacement
from unittest import TestCase

from cert import Logs, Scale
from root_cover import RADIUS, UNIT, centers, largest_gap, minimum, width_for


class CoverTests(TestCase):
    def test_small_circles_with_ties(self):
        for m in range(1, 8):
            for xs in combinations_with_replacement(range(m), 4):
                gap = max(min((y-x) % m or m for y in xs) for x in xs)
                self.assertEqual(largest_gap(xs, m), gap)
                for width in range(m+1):
                    brute = min(sum((x-t) % m < width for x in xs) for t in range(m))
                    self.assertEqual(minimum(xs, m, width), brute)

    def test_direct_against_interpolation(self):
        logs = Logs(280)
        for p, q in logs.lowers(3):
            s = Scale(logs, p, q)
            for x, y in zip(centers(s), centers(s, True), strict=True):
                self.assertLess(min((x-y) % (q*UNIT), (y-x) % (q*UNIT)), RADIUS+2)

    def test_width_boundaries(self):
        for n in (1, 2, 17, 380, 10**20):
            self.assertEqual(width_for(n**10), n**3)
            self.assertEqual(width_for(n**10-1), n**3-1)

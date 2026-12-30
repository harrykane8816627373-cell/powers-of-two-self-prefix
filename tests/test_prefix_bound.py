from fractions import Fraction as F
from unittest import TestCase

from prefix_bound import A0, B0, D0, DEN, HALF, ROUTES, SMALL, many_rows, terms


# Hard-coded as printed in the note. Traverse from the other end,
# propagating all outer powers before producing each remainder.
SHIFTS = (
    (3332851, 611598, 1223196, 640530, 685934, 206536, 413072, 48964, 97928, 195856),
    (1818322, 1824552, 620046, 1240092, 96092, 192184, 384368, 67816, 135632, 72368, 144736),
)


def forward(word, t, m, shifts):
    p, r = F(0), F(1)
    steps = iter(shifts)
    for op in word:
        if op == "B":
            yield p-r*t/2
            p, m = p+r*(t/2-m), t-m
        else:
            h = next(steps)
            yield p-r*h/2
            yield p+r*(h-m)
            t, r = t+h-m, r/2
    yield p


class PrefixBoundTests(TestCase):
    def test_all_terms_in_both_orders(self):
        summary = [(28, 11, F(-14021, 128)), (29, 12, F(-1977, 64))]
        for route, nums, expected in zip(ROUTES, SHIFTS, summary, strict=True):
            shifts = tuple(F(n, DEN) for n in nums)
            self.assertEqual(shifts, route.shifts())
            rows = list(route.certificate())
            for a, index in ((route.left, 1), (route.right, 2)):
                if route.word == SMALL:
                    t, m, z = 1-B0, a, a-B0
                else:
                    t, m, z = 2*(1-a-B0), 1-2*a, 1-a-2*B0
                self.assertEqual([r[index] for r in rows],
                                 [p+z for p in forward(route.word, t, m, shifts)])
            scores = [max(lo, hi)*DEN for _, lo, hi in rows]
            self.assertEqual(max(scores), 0)
            self.assertEqual((len(rows), scores.count(0), max(t for t in scores if t < 0)),
                             expected)
            self.assertTrue(all(-HALF <= t.x < 3 for t, _, _ in rows))
            for i, op in enumerate(route.word):
                if op == "A":
                    self.assertTrue(all(t.x > -1 for t in terms(route.word[i+1:])))

    def test_cutoffs_and_multiplicity(self):
        self.assertLess(B0, F(3, 10))
        self.assertGreater(2*B0+D0-1, F(1, 5))
        self.assertGreater(A0+B0, F(2, 3))
        self.assertLess(1-2*A0, B0)
        self.assertLess(2*B0, D0)
        self.assertLess(D0, 1-A0)
        self.assertGreater(A0, F(4, 11))
        self.assertLess(1+3*F(4, 11)-7*B0, 0)
        self.assertLess(6*F(4, 11)-1-5*B0, 0)
        for r, left, right in ((8, D0-HALF, F(11, 100)), (6, F(11, 100), 2*D0-1)):
            for length in (left, right):
                self.assertLess(max(many_rows(r, length)), -F(1, 13000))

    def test_opposite_crossings(self):
        # Left failure forces distance B-b(u)+b(u+D) below B/2.
        # Right failure forces the corresponding quantity with reversed residues.
        for B in (10, 100):
            for D in range(1, B+1):
                left = min(B-u+(u+D) % B for u in range(B))
                right = min(B-(v+D) % B+v for v in range(B))
                self.assertGreaterEqual(left+right, B)
                self.assertEqual((left-D) % B, 0)
                self.assertEqual((right+D) % B, 0)

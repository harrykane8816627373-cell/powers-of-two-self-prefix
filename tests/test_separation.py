import json
import unittest
from itertools import product

from cert import Unresolved
from separation import DATA, audit, compare, coverage, energy, scan


def direct_scan(first, last, width):
    found = []
    for n in range(1 << first, 1 << (last+1)):
        y = 1 << n
        den = 10**max(0,len(str(y))-len(str(n))-1)
        while y >= (n-width)*den*10:
            den *= 10
        if (n-width)*den <= y < (n+width)*den:
            found.append((n, y//den-n))
    return found


def direct_cells(entries, t, last):
    """Literal integral in the basis 1, sqrt(2), including negative coordinates."""
    buckets = {}
    for n, err in entries:
        j = n.bit_length()-1
        step = 1 << (last-j)
        for x in range((n-t)*step, (n+1-t)*step):
            buckets.setdefault(x, []).append((n,j,1 if not err else -1))
    hits = dict.fromkeys([n for n,_ in entries],0)
    u = v = 0
    for items in buckets.values():
        a = b = 0
        for n,j,sign in items:
            hits[n] += (len(items)-1)*(1 << j)
            if j % 2:
                b += sign*(1 << (j//2))
            else:
                a += sign*(1 << (j//2))
        if compare(a,b) > 0:
            u += a*a+2*b*b
            v += 2*a*b
    return (u,v), hits


class SeparationTests(unittest.TestCase):
    def test_boundary_scan(self):
        expected = direct_scan(8,10,32)
        self.assertEqual(scan(8,10,32),expected)
        self.assertEqual(scan(8,10,32,49),expected)
        self.assertIn((1093,-32),expected)
        self.assertNotIn((1093,-32),scan(8,10,31))
        with self.assertRaises(Unresolved):
            scan(8,10,32,4)
        with self.assertRaises(ValueError):
            scan(8,10,128)

    def test_integral_and_overlaps(self):
        entries = scan(8,10,32)
        for t in [0,1,12,13,19,257,513,1024,4096]:
            value, areas = direct_cells(entries,t,10)
            self.assertEqual(energy(entries,t,10),value)
            self.assertEqual(coverage(entries,t,10),areas)
        row = json.loads((DATA/"separation.jsonl").read_text(encoding="utf-8").splitlines()[0])
        self.assertEqual(audit(8,10,32,48),row)

    def test_complete_cancellation(self):
        entries = scan(8,10,32)
        self.assertEqual([n for n,e in entries if e == 0],[1542])
        self.assertEqual([t for t in range(64) if energy(entries,t,10) == (0,0)],[12])
        self.assertEqual(energy(entries,0,10),(1024,0))
        self.assertEqual(energy(entries,13,10),(1536,-1024))
        self.assertEqual([(n,e) for n,e in entries if
                          (1542-12)//(1 << (11-n.bit_length()))+12 == n],
                         [(394,9),(777,17),(1542,0)])

    def test_exact_sign(self):
        for a,b in product(range(-40,41),repeat=2):
            self.assertEqual(compare(a,b),-compare(-a,-b))
            if a > 0 and b < 0:
                self.assertEqual(compare(a,b), 1 if a*a > 2*b*b else -1)
            if a >= 0 and b >= 0:
                self.assertEqual(compare(a,b), int(bool(a or b)))

    def test_track_ranges(self):
        for J in range(1,13):
            sets = []
            for t in (0,J+3):
                from fractions import Fraction
                ratios = set()
                for r in range(1,J+1):
                    a = 1 << r
                    for e in range(a):
                        w = -t+Fraction(e-r,a-1)
                        self.assertTrue(-t-1 <= w < -t+1)
                        ratios.update([w,w-r])
                sets.append(ratios)
            self.assertTrue(sets[0].isdisjoint(sets[1]))

    def test_shift_multiplicities(self):
        from collections import Counter
        for r in range(1,8):
            a = 2**r
            ancestors = Counter((12345-t)//a+t for t in range(61,123))
            children = Counter(a*12345-(a-1)*t+e
                               for t in range(61,123) for e in range(a))
            self.assertLessEqual(max(ancestors.values()),2)
            self.assertLessEqual(max(children.values()),2)
        for i in range(4,10):
            for h in range(i+1,15):
                a,A = 2**i, 2**h
                self.assertLess(3*21*(A-1),160*(A-a))


if __name__ == "__main__":
    unittest.main()

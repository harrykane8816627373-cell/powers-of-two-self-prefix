import unittest

from cert import Logs
from suffix_cover import base_mask, histogram, log_table, put, rotate


class SuffixCoverTests(unittest.TestCase):
    def test_log_bounds(self):
        logs = Logs()
        for start in (1000, 1000000, 1999999):
            table = list(log_table(start, start+2100, logs))
            self.assertEqual(len(table), 2101)
            for j in (0, 1, 975, 976, 977, 1952, 2100):
                x, y = logs.ln(start+j), table[j]
                self.assertLessEqual(y.lo, x.hi)
                self.assertLessEqual(x.lo, y.hi)

    def test_cyclic_runs(self):
        for start in range(-32, 33):
            for length in range(1, 16):
                data = bytearray(2)
                put(data, start, start+length, 16)
                expected = sum(1 << (k % 16) for k in range(start, start+length))
                self.assertEqual(int.from_bytes(data, "little"), expected)
                self.assertEqual(rotate(expected, start, 16), (1 << length)-1)

    def test_all_cells_by_integer_powers(self):
        # For exponent k, test [i/H,(i+1)/H) against log10(n)..log10(n+1).
        # Raising to H avoids any use of real logarithms.
        H, B = 128, 5
        base = base_mask(10, B, 20, H, Logs())
        ranges = {n: [(n**H*shift, (n+1)**H*shift)
                      for shift in (10**(m*H) for m in range(33))]
                  for n in range(10, 20)}
        counts = []
        for i in range(H):
            def covered(j):
                for n in range(10, 20):
                    power = (10**i) << ((n*B+j)*H)
                    for low, high in ranges[n]:
                        if low <= power and power*10 <= high:
                            return True
                return False
            self.assertEqual(int(covered(0)), (base >> i) & 1)
            counts.append(sum(covered(j) for j in range(B)))
        result = histogram(base, H, B, Logs())
        self.assertLessEqual(result["minimum"][0], min(counts))
        self.assertLessEqual(result["maximum"][0], max(counts))
        self.assertLessEqual(result["phase_zero"], counts[0])

    def test_bitplanes(self):
        for base in (0, 0xffff, 0xd39b, 0xa133):
            H = 16
            got = histogram(base, H, 10, Logs())
            counts = [(base >> x) & 1 for x in range(H)]
            for j in range(1, 10):
                shift = len(str(1 << (j*H)))-1
                for x in range(H):
                    idx = (x+shift) % H
                    counts[x] += (base >> idx) & (base >> ((idx+1) % H)) & 1
            self.assertEqual(got["phase_zero"], counts[0])
            for key, f in (("minimum", min), ("maximum", max)):
                extreme = f(counts)
                self.assertEqual(got[key], (extreme, counts.count(extreme)))

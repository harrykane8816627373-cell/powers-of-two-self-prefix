import unittest
from fractions import Fraction as F
from math import ceil

from coded_rays import L, certificate, decode, error_bounds, shift_counts, sign_value


class CodedRaysTests(unittest.TestCase):
    def test_all_sign_counts(self):
        for j in (6, 7, 8):
            N = 1 << j
            for count in range(N+1):
                for first in range(count+1):
                    z = first*sign_value(0, N)+(count-first)*sign_value(N-1, N)
                    self.assertEqual(decode(z, N), count)
                    self.assertEqual(bool(z), bool(count))

    def test_direct_power_scan(self):
        for j in (8, 10, 12):
            N, m, scale = 1 << j, 0, 1
            expected = []
            for n in range(N, 2*N):
                power = 1 << n
                while 10*scale*n <= power:
                    scale *= 10
                    m += 1
                if n*scale <= power < (n+1)*scale:
                    expected.append([n, m, (power*(2*N)*N**L//scale) % (2*N)])
            self.assertEqual(certificate(j)["hits"], expected)
            self.assertEqual(certificate(j, True), certificate(j))

    def test_strong_cancellation(self):
        row = certificate(16)
        N = 1 << 16
        self.assertEqual([hit[0] for hit in row["hits"]], [77075, 113939])
        for n, m, digit in row["hits"]:
            self.assertEqual((1 << n)*(2*N)*N**L//10**m % (2*N), digit)
        self.assertEqual([row["signed"], row["decoded"], row["min_abs_shift"]], [2]*3)

    def test_all_cuts_and_support(self):
        N, M = 64, 3
        B = 8*N

        def direct(cells):
            sums = []
            for r in range(1, 4*N+1):
                total = 0
                for cell in cells:
                    u = F(2*cell+1-2*r, 2*B)
                    if 0 <= u < M-1:
                        total += 2*N*(u % 1 < F(N-1, 2*N))-(N-1)
                sums.append(total)
            return sum(map(bool, sums)), min(map(abs, sums))

        for cell in (0, 1, 4*N-1, 4*N, B-1, B, B+4*(N-1),
                     2*B-1, 2*B, 2*B+1, 2*B+4*N, 3*B-1):
            for cells in ([cell], [cell, B+7, 2*B+31]):
                self.assertEqual(shift_counts(cells, N, M), direct(cells))
        self.assertEqual(shift_counts([0, B*M-1], N, M), (0, 0))

    def test_interpolated_kernel_coefficients(self):
        for x in (F(11, 10), F(23, 4), F(1000, 37)):
            n = x//1
            weight = (1/x-F(1, n+1))/(F(1, n)-F(1, n+1))
            self.assertTrue(0 < weight < 1)
            for k in range(-n-2, n+3):
                def coeff(order):
                    return max(0, 1-F(abs(k), order))
                self.assertEqual(coeff(x), weight*coeff(n)+(1-weight)*coeff(n+1))

    def test_error_ceiling(self):
        for j in (10, 11, 12, 16, 20, 22, 31):
            self.assertLess(max(error_bounds(j)), 10**8)
        N = 1024
        common = (F(256*N**6*(N**3+1)**2, N**L)
                  + F(6*256**8, N**10) + F(2400, N**2*32))
        self.assertEqual(error_bounds(10), [ceil(10**12*(common+x))
                         for x in (F(10, N**24), F(512, N**4))])

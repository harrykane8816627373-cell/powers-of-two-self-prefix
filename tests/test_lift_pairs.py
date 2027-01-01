import unittest
from fractions import Fraction as F

from cert import Logs
from lift_pairs import certify, exponents, grid, layer, mantissa, minimum, second_record


def multiply(A, B):
    return [[sum(a*b for a, b in zip(row, column, strict=True))
             for column in zip(*B, strict=True)] for row in A]


class LiftTests(unittest.TestCase):
    def test_exact_powers(self):
        for d in range(1, 6):
            baseline = []
            for k in range(64*d, 128*d):
                y = d**d << k
                for m in range(k+1):
                    if k**d*10**m <= y < (k+d)**d*10**m:
                        baseline.append((k, m))
                        u = 1 << 80
                        z = mantissa(k, m, d, u)
                        self.assertLessEqual(z.lo**d*10**m, u**d << k)
                        self.assertGreater(z.hi**d*10**m, u**d << k)
            self.assertEqual(list(grid(64, d)), baseline)

    def test_full_coefficients(self):
        shifts, rows = exponents(F(0))
        self.assertEqual(shifts, (F(1, 24), F(1, 72), F(1, 36)))
        self.assertEqual([v for _, v, _ in rows],
                         [0, -F(13, 144), -F(11, 288), 0, -F(1, 32),
                          0, -F(1, 96), -F(1, 288), 0])
        shifts, rows = exponents(F(1, 24))
        self.assertEqual(shifts, (F(1, 54), F(1, 36), F(1, 18)))
        self.assertEqual(max(r[1] for r in rows), -F(7, 864))
        for i in range(25):
            self.assertTrue(all(v <= 0 and c <= -1
                                for _, v, c in exponents(F(i, 576))[1]))

    def test_nonempty_disjoint(self):
        self.assertEqual(layer(6), dict(j=6, grid2=1, grid3=3, shared=[]))
        self.assertEqual(layer(11, True), dict(j=11, grid2=1, grid3=2, shared=[]))

    def test_shared_label(self):
        for bits in (256, 448):
            A = certify(Logs(bits), 1024, 2)
            B = certify(Logs(bits), 1024, 3)
            keys = A.keys() & B.keys()
            self.assertEqual(len(keys), 1)
            first = next(iter(keys))
            self.assertEqual(A[first][:2], (3084, 922))
            self.assertEqual(B[first][:2], (4626, 1383))
            self.assertEqual(first[0]*461-first[1]*1542, first[2])

    def test_all_even_determinants(self):
        logs, N = Logs(256), 64
        (record, (k, m, _)), = certify(logs, N, 2).items()
        y = minimum(logs, N, record)
        for d in range(2, N+1, 2):
            other = second_record(record, k*d//2, m*d//2, d)
            self.assertTrue(record[0] < other[0] <= 10*N**8)
            gap = y-minimum(logs, N, other)
            bound = max(abs(gap.lo), abs(gap.hi))*record[0]*other[0]*N**2
            self.assertLess(bound, 1000*d*logs.S)

    def test_smith_certificate(self):
        # Independent exact Smith certificate for the N=64 denominator-two point.
        ((q, p, h), (k, m, (r, s, l))), = certify(Logs(256), 64, 2).items()
        self.assertEqual((k, m), (233, 66))
        A = [[-p, q], [-s, r]]
        U = [[-419776155, 87332284], [-1114793711, 231927135]]
        V = [[-3, -7], [-1, -2]]
        for mat in (U, V):
            self.assertEqual(mat[0][0]*mat[1][1]-mat[0][1]*mat[1][0], -1)
        self.assertEqual(multiply(multiply(U, A), V), [[1, 0], [0, 2]])
        self.assertEqual(multiply(U, [[h], [l]])[1][0] % 2, 1)

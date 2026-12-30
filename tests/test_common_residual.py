"""Finite checks for the reconstructed difference, with no floating point."""
from unittest import TestCase

from cert import I, Logs, Unresolved, power_floor


def reconstruct(logs, d, digits):
    p = (logs.two*d).floor_ratio(logs.ten)
    if p <= digits:
        raise ValueError("use a large difference")
    unit = 10**digits
    base = power_floor(d, p-digits, 2*digits+40)-unit
    if base <= 0:
        raise Unresolved("denominator too small")
    # d*unit/(base+1) <= x_d <= d*unit/base
    n = (d*unit)//(base+1)
    if n != (d*unit)//base:
        raise Unresolved("ambiguous floor of the reconstructed position")
    step = logs.two*d-logs.ten*p
    top = logs.ln(n+d, n)-step
    left, right = logs.ln(n+1, n), logs.ln(n+d+1, n+d)
    bottom = left-right
    # Independently verify n < x_d < n+1 by logarithms.
    if top.lo <= 0 or (bottom-top).lo <= 0:
        raise Unresolved("ambiguous interpolation")
    shift = I(top.lo*left.lo//bottom.hi, (top.hi*left.hi+bottom.lo-1)//bottom.lo)
    xi = logs.two*n-logs.ln(n)-shift
    m = xi.floor_ratio(logs.ten)
    residual = xi-logs.ten*m
    other = logs.two*(n+d)-logs.ten*(m+p)-logs.ln(n+d)
    check = I(top.lo*right.lo//bottom.hi, (top.hi*right.hi+bottom.lo-1)//bottom.lo)
    common = other-check
    if common.hi < residual.lo or common.lo > residual.hi:
        raise ArithmeticError("disjoint enclosures for the common residual")
    return n, m, p, top, bottom, residual, right


def sample(logs, j, digits):
    N = 1 << j
    low, high = logs.ln(5, 4), logs.ln(63, 50)
    scale = 1 << ((j+11)//12)
    angles = middle = band = narrow = 0
    for d in range(N//4+1, N//4+1+(1 << 16)):
        p = (logs.two*d).floor_ratio(logs.ten)
        u = logs.two*d-logs.ten*p
        if not (u-low).positive() or not (high-u).positive():
            continue
        angles += 1
        n, m, p, top, bottom, residual, right = reconstruct(logs, d, digits)
        if 2*n*n < N*N or (n+d)**2 > 2*N*N:
            raise ArithmeticError("outside the horizontal core")
        if not (top*4-bottom).positive() or not (bottom*3-top*4).positive():
            continue
        middle += 1
        if (right-residual*8).positive() or (right-(logs.ten-residual)*8).positive():
            narrow += 1
        if (residual*(2*scale)-logs.ten).positive() and (logs.ten-residual*scale).positive():
            band += 1
            if power_floor(n, m, 110) == n or power_floor(n+d, m+p, 110) == n+d:
                raise ArithmeticError("a band endpoint passed the prefix test")
    return angles, middle, band, narrow


class ResidualTests(TestCase):
    def test_two_precisions(self):
        logs = Logs(384)
        levels = [(q*q).bit_length()-1 for p, q in logs.lowers(8)][3:8]
        self.assertEqual(levels, [29, 32, 36, 45, 51])
        for j, expected in zip(levels, EXPECTED, strict=True):
            self.assertEqual(sample(logs, j, 46), expected)
            self.assertEqual(sample(Logs(512), j, 64), expected)

    def test_existing_pair_as_a_positive_control(self):
        logs = Logs(512)
        d = 11945230821041772624496
        n, m, p, top, bottom, residual, right = reconstruct(logs, d, 96)
        self.assertEqual(n, 6005715989107241330968)
        self.assertGreater((top*4-bottom).lo, 0)
        self.assertGreater((bottom*3-top*4).lo, 0)
        self.assertGreater((right-(logs.ten-residual)*8).lo, 0)
        self.assertEqual(power_floor(n, m+1, 220), n)
        self.assertEqual(power_floor(n+d, m+p+1, 220), n+d)


EXPECTED = [
    (227, 103, 7, 0),
    (227, 117, 10, 0),
    (227, 108, 3, 0),
    (226, 90, 3, 0),
    (227, 123, 1, 0),
]

"""Rational tangent to the right-root phase. Certify crossings and empty runs."""
import argparse
from fractions import Fraction
from math import gcd

from cert import I, Logs, Scale, Unresolved, power_floor
from layers import ANCHOR, anchor, domain
from study import DATA, serialize
from windows import first_point


def tangent(s):
    """Return m, floor(h0) for phi'(h0) = m/8, and M = -8*inv - m*q."""
    l, q = s.l, s.q
    m = -((s.L*(8*s.inv*11) + l.ten*(8*21)).floor_ratio(s.L*(11*q)))
    M = -8*s.inv-m*q
    # At the chosen slope, r(h0) = M*q/(M*L - 8*ln(10)).
    den = s.L*M - l.ten*8
    if not den.positive():
        raise Unresolved("tangent denominator")
    z = M*q*l.S**2
    lo, hi = z//den.hi, z//den.lo+1
    # r(h0) is in [lo,hi] / S. Make both endpoints strict.
    if not ((s.L*(10*lo)-I(21*q*l.S**2, 21*q*l.S**2)).positive()
            and (I(29*q*l.S**2, 29*q*l.S**2)-s.L*(10*hi)).positive()):
        raise Unresolved("tangent outside the proposed interval")
    linear = I(s.L.lo*lo, s.L.hi*hi)
    log_r = I(l.ln(lo, l.S).lo, l.ln(hi, l.S).hi)
    h0 = (linear-log_r*(q*l.S)).floor_ratio(l.ten*l.S)
    return m, h0, M


def crossing(s):
    m, floor_h0, M = tangent(s)
    q = s.q
    D = 8//gcd(8, m)
    a, b = domain(s)
    start = (floor_h0//8+1)*8
    if not a <= start < b:
        raise Unresolved("no increasing range")
    # F(h) = phi(h)-m*h/8 = (M*h - 8*r(h))/(8*q).
    top = M*start*ANCHOR-8*anchor(s, start)
    target = top//(8*q*ANCHOR)+1
    if (top-8)//(8*q*ANCHOR) != target-1:
        raise Unresolved("ambiguous crossing level")

    def above(h, value):
        # F(h) > value iff r(h) < (M*h-8*q*value)/8.
        v = (M*h-8*q*value)/8
        x, y = v.numerator, v.denominator
        if x <= (s.x+1)*y:
            return False  # r(h) >= 2X > floor(X)+1
        return s.g(h, x, y).positive()

    def search(value, step):
        lo, hi = start//step, b//step
        if above(lo*step, value) or not above(hi*step, value):
            raise Unresolved("target not bracketed")
        while hi-lo > 1:
            mid = (hi+lo)//2
            if above(mid*step, value):
                hi = mid
            else:
                lo = mid
        return hi*step

    h = search(Fraction(target), 8)
    k, exp = first_point(s, h)
    if k != M*h//8-q*target:
        raise Unresolved("overshot an integer")
    y = power_floor(k, exp, 2*len(str(k))+48)
    drop = 0
    while k//10**drop != y//10**drop:
        drop += 1
    if q <= 16*D or s.x < 2*q:
        raise Unresolved("insufficient separation for the integer interval")
    runs, intervals = [], []
    for i, j in [(1, 2), (6, 7)]:
        low = target+Fraction(i, 8*D)
        high = target+Fraction(j, 8*D)
        left, right = search(low, 1), search(high, 1)-1
        if right-left+1 < D or not above(left, low) or above(right, high):
            raise Unresolved("short or ambiguous run")
        runs.append([left, right])
        # G(k) in [left,right]. Verify signs directly, including the endpoints.
        lo = anchor(s, left)//ANCHOR+1
        hi = anchor(s, right)//ANCHOR
        if lo > hi or not s.g(left, lo).positive() or s.g(right, hi).positive():
            raise Unresolved("failed conversion to integer indices")
        intervals.append([lo, hi])
    return dict(p=s.p, q=q, m8=m, D=D, floor_h0=floor_h0, target=target, h=h,
                k=k, exp=exp, floor_Y=y, prefix=len(str(k))-drop, runs=runs, intervals=intervals)


def demo(bits):
    logs = Logs(bits)
    for index, (p, q) in enumerate(logs.lowers(56), 1):
        if index in (9, 12, 32, 56):
            yield dict(index=index, **crossing(Scale(logs, p, q)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bits", type=int, default=896)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    data = serialize(list(demo(args.bits)))
    if args.check and data != (DATA/"crossing.jsonl").read_text(encoding="utf-8"):
        raise SystemExit("snapshot mismatch")
    print(data, end="")

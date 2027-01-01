"""Inspect the nearest tangent height and the cubic test at known integer points."""
import argparse
import json
from fractions import Fraction as F
from math import gcd

from blocks import slope
from cert import Logs, Unresolved, power_floor
from study import DATA, serialize


def budget(N, B=1):
    if not 1 <= B <= N:
        raise ValueError("require 1 <= B <= N")
    target = N**5//(B*B)
    lo, hi = 0, 1 << ((target.bit_length()+5)//6)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**6 <= target:
            lo = mid
        else:
            hi = mid
    return lo


def enclosure(k, m, logs, B=1):
    """No hit assumption. Return bounds on h-sigma, P and its positive remainder."""
    N = 1 << (k.bit_length()-1)
    Q = budget(N, B)
    S = logs.S
    a = logs.two*k
    den = logs.ten*k
    p, q = slope(a.lo-S, den.hi, Q)
    L = logs.two*q - logs.ten*p
    if not (1 <= q <= Q and gcd(p, q) == 1 and L.lo > 0 and
            max(abs(L.lo*k-q*S), abs(L.hi*k-q*S))*Q <= den.lo):
        raise Unresolved("no certified direction from this proposal")
    h = q*m-p*k
    lx_lo = logs.ln(q*S, L.hi).lo
    lx_hi = logs.ln(q*S, L.lo).hi
    shift = logs.ten*h
    delta = (F(shift.lo, q*S) - 1 + F(lx_lo, S),
             F(shift.hi, q*S) - 1 + F(lx_hi, S))
    heights = [x*q*S/y for x in delta for y in (logs.ten.lo, logs.ten.hi)]
    z = (F(L.lo*k, q*S)-1, F(L.hi*k, q*S)-1)
    r = max(map(abs, z))
    if r >= 1:
        raise Unresolved("outside the logarithmic expansion")
    values = [x*x/2-x**3/3 for x in z]
    if z[0] <= 0 <= z[1]:
        values.append(F(0))
    poly = (k*(min(values)-delta[1]), k*(max(values)-delta[0]))
    tail = k*r**4/(4*(1-r))
    return (Q, p, q, h), (min(heights), max(heights)), poly, tail


def unit_test(poly, tail, k):
    """Compare k log(Y/k) with zero and k log(1+1/k), without equality guesses."""
    low, high = poly[0], poly[1]+tail
    if low >= 0 and high < 1-F(1, 2*k):
        return "yes"
    if high < 0 or low >= 1:
        return "no"
    return "unknown"


def row(k, m, logs):
    (Q, p, q, h), height, poly, tail = enclosure(k, m, logs)
    test = unit_test(poly, tail, k)
    y = power_floor(k, m, 96)
    if test != "unknown" and (test == "yes") != (k == y):
        raise ArithmeticError("power and cubic checks disagree")

    def outward(pair):
        return [pair[0]*10**9//1, -((-pair[1])*10**9//1)]

    return dict(k=k, m=m, Q=Q, p=p, q=q, h=h, height=outward(height),
                cubic=outward(poly), tail=-((-tail)*10**9//1),
                test=test, floor_Y=y)


def rows(refine=False):
    logs = Logs(320 if refine else 192)
    source = json.loads((DATA/"blocks.jsonl").read_text(encoding="utf-8"))
    for run in source["runs"]:
        if run["k"] >= 10**6:
            for i in range(run["count"]):
                yield row(run["k"]+i*run["q"], run["m"]+i*run["p"], logs)
    # Two post-selected controls in the first layer, one on each side.
    for k, m in ((2013993, 606266), (1563496, 470653)):
        yield row(k, m, logs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--refine", action="store_true")
    args = parser.parse_args()
    data = serialize(rows(args.refine))
    if args.check:
        if data != (DATA/"single_height.jsonl").read_text(encoding="utf-8"):
            raise SystemExit("height snapshot differs")
        print("Tangent heights and cubic tests verified")
    else:
        print(data, end="")


if __name__ == "__main__":
    main()

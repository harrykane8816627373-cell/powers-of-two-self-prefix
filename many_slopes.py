"""Certified multi-slope construction of long common prefixes (not a decade scan)."""
import argparse
from math import gcd, isqrt

from cert import I, Logs, Scale, Unresolved, power_floor
from study import DATA, serialize


def slopes(logs, P, Q, N, B):
    """Enumerate the primitive directions in the sector of the construction."""
    if not N <= Q*Q < 10*N or gcd(P, Q) != 1:
        raise ValueError("need a lower convergent on this scale")
    R = (-pow(P, -1, Q)) % Q
    S = (P*R+1)//Q
    if not ((logs.two*Q-logs.ten*P).positive()
            and (logs.ten*S-logs.two*R).positive()):
        raise ValueError("reversed basis")
    # The identity QS-PR=1 and opposite
    # signs imply |R alpha-S| < 1/Q and |Q alpha-P| < 1/R. Also certify
    # the stronger bound for the first vector to use the symmetric box.
    if not (logs.ten-(logs.two*Q-logs.ten*P)*Q).positive():
        raise ValueError("first approximation too weak")
    cap = B*B//128
    bound = 5*cap//isqrt(N)+1
    for i in range(-bound, bound+1):
        for j in range(-bound, bound+1):
            q = i*Q+j*R
            if q > cap or 256*q < B*B or gcd(i, j) != 1:
                continue
            p = i*P+j*S
            L = logs.two*q-logs.ten*p
            # 5N/4 < q/(q ln 2 - p ln 10) < 7N/4.
            four = I(4*q*logs.S, 4*q*logs.S)
            if (four-L*(5*N)).positive() and (L*(7*N)-four).positive():
                yield Scale(logs, p, q)


def bracket(scale):
    """Return both pairs of consecutive terms bracketing the two roots."""
    q, x, h = scale.q, scale.x, scale.h0()
    radius = 4*x//isqrt(q)
    left, right = scale.between(h, x-radius, x+radius)
    middle = scale.between(h, x, x+q)[0]
    if not left < middle < right or scale.g(h, middle).positive():
        raise Unresolved("middle not inside")
    for side, far in [(-1, left), (1, right)]:
        if not scale.g(h, far).positive():
            raise Unresolved("outside not certified")
        k = scale.outer(h, middle, far)
        if scale.g(h, k-side*q).positive():
            raise Unresolved("inside not certified")
        for point in (k, k-side*q):
            m, rem = divmod(scale.p*point+h, q)
            if rem:
                raise ArithmeticError("bad residue")
            yield point, m


def construct(index=56, bits=896):
    if index < 1:
        raise ValueError("index must be positive")
    logs = Logs(bits)
    P, Q = list(logs.lowers(index))[-1]
    d = len(str(Q*Q))
    if d < 25 or d % 4 != 1:
        raise ValueError("demo requires d >= 25 and d = 1 modulo 4")
    N, s = 10**(d-1), (d-1)//4+2
    B = 10**s
    seen, best = set(), None
    count = passed = 0
    for scale in slopes(logs, P, Q, N, B):
        count += 1
        good = []
        for k, m in bracket(scale):
            y = power_floor(k, m, 2*d+40)
            if not N <= k < 10*N or k in seen:
                raise ArithmeticError("range or disjointness")
            seen.add(k)
            if k//B != y//B:
                continue
            passed += 1
            good.append(k)
            drop = 0
            while k//10**drop != y//10**drop:
                drop += 1
            if best is None or (drop, k) < (best["drop"], best["k"]):
                best = dict(drop=drop, k=k, m=m, floor_Y=y, p=scale.p, q=scale.q)
        if not good:
            raise ArithmeticError("no match on this slope")
    if not count:
        raise ArithmeticError("empty sector")
    return dict(index=index, digits=d, drop=s, Q=Q, slopes=count,
                checked=len(seen), matched=passed, best=best)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--index", type=int, default=56)
    parser.add_argument("--bits", type=int, default=896)
    args = parser.parse_args()
    if args.check and args.index != 56:
        parser.error("snapshot uses index 56")
    data = serialize([construct(args.index, args.bits)])
    if args.check and data != (DATA/"many_slopes.jsonl").read_text(encoding="utf-8"):
        raise SystemExit("snapshot differs")
    print(data, end="")

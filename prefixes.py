"""Count full and shortened matches on a complete decimal decade (integer bounds)."""
import argparse
from math import isqrt

from blocks import Finder, cube_root, slope
from cert import I, Unresolved, power_floor
from study import DATA, serialize


def tangent(f, N):
    """Choose a short vector and, when relevant, the nearest tangent layer."""
    p, q = slope(f.alpha, f.S, isqrt(N))
    l = f.l
    L = l.two*q-l.ten*p
    if max(abs(L.lo), abs(L.hi))*isqrt(N) > 2*l.ten.lo:
        raise Unresolved("short vector")
    if not L.positive():
        return p, q, None
    # X=q/(q ln 2-p ln 10). Use the extended interval [N/2,20N].
    one = I(f.S, f.S)
    if (L*N-one*(2*q)).positive() or (one*q-L*(20*N)).positive():
        return p, q, None
    logx = I(l.ln(q*l.S, L.hi).lo, l.ln(q*l.S, L.lo).hi)
    s = (one-logx)*q
    return p, q, (s*2+l.ten).floor_ratio(l.ten*2)


def candidates(f, a, b, width):
    """Enclose all pairs in the block with |2^k/10^m-k| < width."""
    if not (1 <= width < a and a <= b <= f.limit):
        raise ValueError("bad block")
    mid = (a+b+1)//2
    D = max(mid-a, b-mid)
    p, q = slope(f.alpha-f.c//mid, f.S, 2*cube_root(a)**2)
    L = q*f.two-p*f.ten
    dL = q*f.dt+p*f.dd
    log, error = f.log_bounds(mid)
    center = mid*L-q*log
    err = mid*dL+q*error
    lin = D*(abs(mid*L-q*f.S)+mid*dL)//mid+1
    bend = q*D*D*f.S//(2*a*a)+1
    pad = q*width*f.S//(a-width)+1
    low = center-err-lin-pad
    high = center+err+lin+bend+pad
    h0 = -((-low)//(f.ten if low < 0 else f.ten+f.dd))
    h1 = high//(f.ten if high >= 0 else f.ten+f.dd)
    if h0 > h1:
        return
    inv = pow(p, -1, q)
    for h in range(h0, h1+1):
        first = a+(-h*inv-a) % q
        for k in range(first, b+1, q):
            m = (p*k+h)//q
            if m >= 0:
                yield k, m


def decade(digits, drop, *, extra=0, stride=1):
    """Counts at all precisions through drop. No assumption about decimal carries."""
    if digits < 3 or not 0 <= drop <= digits-2 or stride < 1:
        raise ValueError("require digits >= 3, 0 <= drop <= digits-2, stride >= 1")
    N = 10**(digits-1)
    B = 10**drop
    f = Finder(10*N-1, extra)
    p, q, special = tangent(f, N)
    units = [10**j for j in range(drop+1)]
    matches, removed = [0]*(drop+1), [0]*(drop+1)
    full = []
    negative = positive = up = down = blocks = checked = 0
    a = N
    while a < 10*N:
        b = min(10*N, a+max(1, cube_root(a)**2//stride))-1
        blocks += 1
        for k, m in candidates(f, a, b, B):
            checked += 1
            y = power_floor(k, m, max(80, 2*digits+32)+extra)
            if not k-B <= y < k+B:
                continue
            if y >= k:
                up += 1
            else:
                down += 1
            if k//B != y//B:
                continue
            if y >= k:
                positive += 1
            else:
                negative += 1
            if y == k:
                full.append(k)
            for j, unit in enumerate(units):
                if k//unit == y//unit:
                    matches[j] += 1
                    if q*m-p*k == special:
                        removed[j] += 1
        a = b+1
    return dict(digits=digits, drop=drop, p=p, q=q, special=special,
                blocks=blocks, checked=checked, up=up, down=down,
                positive=positive, negative=negative, matches=matches,
                removed=removed, full=sorted(full))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--digits", type=int)
    parser.add_argument("--drop", type=int)
    parser.add_argument("--stride", type=int, default=1)
    parser.add_argument("--extra", type=int, default=0)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.check and (args.digits is not None or args.drop is not None
                       or args.extra or args.stride != 1):
        parser.error("use default parameters to check the snapshot")
    if args.drop is not None and args.digits is None:
        parser.error("--drop requires --digits")
    ds = [args.digits] if args.digits is not None else range(4, 17, 3)
    rows = [decade(d, (d-1)//3 if args.drop is None else args.drop,
                   extra=args.extra, stride=args.stride) for d in ds]
    data = serialize(rows)
    if args.check and data != (DATA/"prefixes.jsonl").read_text(encoding="utf-8"):
        raise SystemExit("snapshot differs")
    print(data, end="")


if __name__ == "__main__":
    main()

"""Integer enclosures for the two alternating endpoint probes and the fixed arc."""
import argparse
from fractions import Fraction as F
from math import comb

from cert import Unresolved
from study import DATA, serialize


def endpoint_ratio(x, q=1, L=8, d=3, side=1):
    """10**A / 2**n as a ratio of integers. Here x = n + endpoint."""
    if not (q > 0 and L % 2 == 0 and 3 <= d < L and d % 2 == 1
            and side in (-1, 1) and x*L > d*q):
        raise ValueError("bad grid or nonpositive node")
    step = side*q
    a = L*x
    if d == 3:
        return L*(a+2*step)**3, (a+step)**3*(a+3*step)
    num, den = L, 1
    for l in range(1, d+1):
        value = (a+l*step)**comb(d, l)
        if l % 2:
            den *= value
        else:
            num *= value
    return num, den


def bracket(lo, hi, shift, ratio, arc=False):
    """Enclose floor(log10(value)) and optionally its comparison with log10(2)."""
    a, b = ratio
    lo, hi = lo*a, hi*a
    m = len(str(lo))-len(str(b))
    lo *= 10**max(-m, 0)
    hi *= 10**max(-m, 0)
    b *= 10**max(m, 0)
    if lo < b:
        m -= 1
        lo, hi = 10*lo, 10*hi
    if not b <= lo <= hi < 10*b:
        raise Unresolved("power of ten inside the enclosure")
    if arc and lo < 2*b <= hi:
        raise Unresolved("fixed arc endpoint inside the enclosure")
    return m+shift, int(hi < 2*b) if arc else None


def decimal_powers(stop, keep):
    if keep < 4:
        raise ValueError("insufficient precision")
    cap, lo, hi, shift = 10**keep, 1, 1, 0
    for n in range(1, stop+1):
        lo *= 2
        hi *= 2
        if hi >= cap:
            shift += 1
            lo, hi = lo//10, (hi+9)//10
        yield n, (lo, hi, shift)


def probes(n, power, q=1, L=8, d=3):
    def sample(endpoint, side, arc=False):
        ratio = endpoint_ratio(n+endpoint, q, L, d, side)
        return bracket(*power, ratio, arc)
    left, digit = sample(0, 1, True)
    right, _ = sample(1, 1)
    left_high, _ = sample(0, -1)
    right_high, _ = sample(1, -1)
    return left, right, digit, left-right_high, left_high-right


def blocks(last=16, keep=36):
    """Arc counts on (A,B], two-sided endpoint sums on [A,B)."""
    if last < 2:
        raise ValueError("no dyadic blocks")
    first = 4
    for n, power in decimal_powers(1 << (last+1), keep):
        if n < 4:
            continue
        left, right, digit, low, high = probes(n, power)
        ref, ref_digit = bracket(*power, (1,n), True)
        ref_end, _ = bracket(*power, (1,n+1))
        exact = ref-ref_end
        if not low <= exact <= high:
            raise ArithmeticError("endpoint bracketing failed")
        if n > first:
            arc += digit
            arc_ref += ref_digit
            if prev_right != left-digit:
                raise ArithmeticError("adjacent probe identity failed")
        if n == 2*first:
            if start-left+arc != total or start_ref-ref+arc_ref != len(hits):
                raise ArithmeticError("non-telescoping arc counts")
            yield dict(A=first, B=n, start=start, end=left, arc=arc, arc_ref=arc_ref,
                       inner=inner, outer=outer, forward=total, hits=hits,
                       unresolved_bins=uncertain)
            first = n
        if n == first:
            start, start_ref = left, ref
            arc = arc_ref = total = inner = outer = uncertain = 0
            hits = []
        if exact:
            hits.append(n)
        inner += low
        outer += high
        total += left-right
        uncertain += int(low != high)
        prev_right = right


def margins():
    """Exact extrema for both nontrivial terms of (7), in powers of N."""
    for r, lo, hi in [(6,164,185), (4,185,337)]:
        candidates = []
        for x in (F(lo,1000), F(hi,1000)):
            for a in (F(133,200), F(267,400)):
                candidates.append(((a+F(6,1000)-r*x)/(2**r-2),
                    (F(12,1000)+r*x-a)/(2**r-2)-x/2**(r-2)))
        yield r, max(p[0] for p in candidates), max(p[1] for p in candidates)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--keep", type=int, default=36)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--check", action="store_true")
    group.add_argument("--write", action="store_true")
    args = parser.parse_args()
    for r, left, right in margins():
        if max(left,right) >= -F(4,1000):
            raise ArithmeticError("lost the power saving")
        print(f"r={r}: {left}, {right}")
    rows = list(blocks(keep=args.keep))
    result = serialize(rows)
    path = DATA/"sample_bias.jsonl"
    if args.check and result != path.read_text(encoding="utf-8"):
        raise SystemExit("snapshot differs")
    if args.write:
        path.write_text(result, encoding="utf-8", newline="\n")
    for q, d in [(601,3), (801,3), (801,5)]:
        _, _, _, low, high = probes(1542, (1 << 1542,)*2+(0,), q=q, d=d)
        print(f"1542, q={q}, d={d}: [{low},{high}]")
    print(f"{len(rows)} windows, hits {[n for row in rows for n in row['hits']]}")


if __name__ == "__main__":
    main()

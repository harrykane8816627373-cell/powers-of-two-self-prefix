"""Certified circular gaps and minimum arc occupancies in P1's right-root windows."""
import argparse
from cert import Logs, Scale
from layers import ANCHOR, ERR, N, anchor, approximations, block_size, domain
from study import DATA, serialize

UNIT = 1 << 20
RADIUS = UNIT//ERR+1
SCALES = 7


def centers(s, direct=False):
    """One circle coordinate per layer, in units 2^-20, distance < RADIUS."""
    pos, last = domain(s)
    block = 0 if direct else block_size(s)
    while block and last-pos+1 >= N:
        count = min(block, (last-pos+1)//N*N)
        for num, den in approximations(s, pos, count):
            yield num*UNIT//den
        pos += count
    for h in range(pos, last+1):
        num = (-s.inv*h*ANCHOR-anchor(s, h)) % (s.q*ANCHOR)
        yield num*UNIT//ANCHOR


def largest_gap(xs, period):
    """Input is sorted and nonempty. Include the wraparound gap."""
    return max(xs[0]+period-xs[-1],
               max((xs[i]-xs[i-1] for i in range(1, len(xs))), default=0))


def minimum(xs, period, width):
    """Fewest points in any half-open circular arc of the given width."""
    if width >= period:
        return len(xs)
    if width <= 0:
        return 0
    n = len(xs)
    j, best = 0, n
    for i, x in enumerate(xs):
        j = max(j, i+1)
        # Arc beginning immediately after x includes a point at x + width.
        while j < i+n and (xs[j] if j < n else xs[j-n]+period) <= x+width:
            j += 1
        best = min(best, j-i-1)
    return best


def width_for(floor_x):
    target = floor_x**3
    lo, hi = 0, 1 << ((target.bit_length()+9)//10)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**10 <= target:
            lo = mid
        else:
            hi = mid
    return lo


def profile(s, direct=False):
    xs = sorted(centers(s, direct))
    first, last = domain(s)
    period = s.q*UNIT
    if len(xs) != last-first+1 or not xs or xs[0] < 0 or xs[-1] >= period:
        raise ArithmeticError("wrong domain or reduction")
    gap, width = largest_gap(xs, period), width_for(s.x)
    return dict(p=s.p, q=s.q, h_first=first, h_last=last, layers=len(xs),
                gap_unit=UNIT, gap_lo=max(0, gap-2*RADIUS), gap_hi=min(period, gap+2*RADIUS),
                width=width, min_lo=minimum(xs, period, width*UNIT-2*RADIUS),
                min_hi=minimum(xs, period, width*UNIT+2*RADIUS))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bits", type=int, default=256)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--write", action="store_true")
    modes.add_argument("--check", action="store_true")
    args = parser.parse_args()
    logs = Logs(args.bits)
    data = serialize([profile(Scale(logs, p, q)) for p, q in logs.lowers(SCALES)])
    path = DATA/"root_cover.jsonl"
    if args.write:
        path.write_text(data, encoding="utf-8", newline="\n")
    elif args.check and data != path.read_text(encoding="utf-8"):
        raise SystemExit("snapshot differs")
    print(data, end="")


if __name__ == "__main__":
    main()

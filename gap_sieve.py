"""Certify a finite gap exclusion for all large self-prefix hits."""
import argparse
from math import gcd

from cert import Logs, Unresolved
from pairs import offsets
from study import DATA, serialize


START = 1 << 100
LIMIT = 10**18
BASE = (655911705514964, 2178891522315645)
SECOND = (146681411491721, 487265101832082)


def strip(logs, start, limit, base):
    """Bounds on k = a*d - q*p for the open strip 0 < L < (d+1)/start."""
    a, q = base
    if min(start, limit, q) <= 0 or gcd(a, q) != 1:
        raise ValueError("positive bounds and a reduced base required")
    step = logs.two*q - logs.ten*a
    if not step.positive():
        raise ValueError("base must be below log10(2)")
    return -(limit*step.hi//logs.ten.lo), q*(limit+1)*logs.S//(start*logs.ten.lo)


def slopes(logs, start=START, limit=LIMIT, base=BASE):
    a, q = base
    lo, hi = strip(logs, start, limit, base)
    inv = pow(a, -1, q)
    for k in range(lo, hi+1):
        # First strictly positive representative, including residue zero.
        for d in range((k*inv-1) % q + 1, limit+1, q):
            p = (a*d-k)//q
            interval = logs.two*d - logs.ten*p
            if interval.hi <= 0 or interval.lo*start >= (d+1)*logs.S:
                continue
            if interval.lo <= 0 or interval.hi*start >= (d+1)*logs.S:
                raise Unresolved("slope touches a strip endpoint")
            yield d, p, interval


def margin(logs, start, d, interval):
    """Lower bound for d*dist(s,Z) divided by the exclusion threshold."""
    if d < 4 or 4*(d+1) > start:
        raise ValueError("outside the Taylor bound")
    below, above, ten = offsets(logs, interval, d)
    num = (start + d*(d+1))**2 + d*d*start
    return min(below.lo, above.lo)*start**2//(ten.hi*num)


def audit(bits=384, base=BASE, start=START, limit=LIMIT):
    logs = Logs(bits)
    count = 0
    smallest = worst = None
    pending = []
    for d, p, interval in slopes(logs, start, limit, base):
        count += 1
        smallest = d if smallest is None else min(smallest, d)
        bound = margin(logs, start, d, interval)
        row = (bound, d, p)
        worst = row if worst is None else min(worst, row)
        if bound <= 1:
            pending.append((d, p))
    return dict(start=start, max_gap=limit, slopes=count, min_gap_candidate=smallest,
                min_margin_d_p=worst, unresolved=sorted(pending))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bits", type=int, default=384)
    parser.add_argument("--second", action="store_true", help="change the lattice basis")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.bits < 192:
        parser.error("use at least 192 bits")
    result = audit(args.bits, SECOND if args.second else BASE)
    data = serialize([result])
    print(data, end="")
    if args.check and data != (DATA/"gap_sieve.jsonl").read_text(encoding="utf-8"):
        raise SystemExit("Snapshot differs")
    if result["unresolved"]:
        raise SystemExit("Unresolved candidates remain")


if __name__ == "__main__":
    main()

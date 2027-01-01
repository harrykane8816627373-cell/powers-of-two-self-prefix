"""Cubic root proposals with independent positive-side power certificates."""
from argparse import ArgumentParser
from math import isqrt

from cert import Logs, Scale, power_floor
from prefix_coset import tangent
from study import DATA, serialize


def proposals(sc, count, B, first=0):
    """Shortlist only. A missing proposal never certifies a negative result."""
    logs, q, p = sc.l, sc.q, sc.p
    S = logs.S
    start = sc.h0()
    lx = logs.ln(q*S, sc.L.hi).lo
    x = sc.x
    for offset in range(first, first+count):
        h = start+offset
        delta = lx - S + (logs.ten*h).lo//q
        if delta <= 0:
            raise ArithmeticError("positive delta required")
        w = isqrt(2*delta*S)
        center = x+(2*x*delta)//(3*S)
        gap = x*(w+w*delta//(18*S))//S
        a = -sc.inv*h % q
        for side in (-1, 1):
            root = center + side*gap
            distance = (side*(a-root)) % q
            k = root + side*distance
            # Screen using the first derivative, with slack for rounding.
            if k <= 0 or (k % B + distance*w//S >= B+2):
                continue
            m, rem = divmod(p*k+h, q)
            if rem or m < 0:
                raise ArithmeticError("bad layer")
            yield offset, side, k, m


def certify(d, wanted, k, m, refine=False):
    if not 1 <= wanted <= d or not 10**(d-1) <= k < 10**d:
        return None
    B = 10**(d-wanted)
    y = power_floor(k, m, 2*d + (80 if refine else 40))
    if not k <= y < k+B-k % B:
        return None
    common = next((i for i, (s, t) in enumerate(zip(str(k), str(y)))
                   if s != t), d)
    return dict(k=k, m=m, floor_Y=y, common=common)


def search(d, wanted, count=100000, refine=False, first=0):
    if not (8 <= d <= 1000 and 1 <= wanted <= d and count >= 1 and first >= 0):
        raise ValueError("require 8 <= d <= 1000, 1 <= wanted <= d and count > 0")
    logs = Logs(8*d + (224 if refine else 96))
    N = 10**(d-1)
    q, p = tangent(logs, 5*N//4, 7*N//4, 1, 1)
    sc = Scale(logs, p, q)
    B = 10**(d-wanted)
    for offset, side, k, m in proposals(sc, count, B, first):
        witness = certify(d, wanted, k, m, refine)
        if witness:
            # Independently check the two strict logarithmic comparisons.
            end = k + B-k % B
            ylog = logs.two*k - logs.ten*m
            if not ((ylog-logs.ln(k)).positive() and
                    (logs.ln(end)-ylog).positive()):
                raise ArithmeticError("inconsistent certificate")
            return dict(d=d, wanted=wanted, p=p, q=q, h=q*m-p*k,
                        offset=offset, side=side, **witness)
    raise LookupError("no witness from this shortlist")


# Offsets were found by search. A replay needs only one layer per record.
CASES = {20: (17, 1502), 40: (32, 23), 80: (62, 1119), 100: (77, 77562),
         200: (152, 1558), 500: (377, 47129), 1000: (752, 68976)}


def examples(refine=False):
    for d, k, m in ((4, 1542, 461), (5, 77075, 23197),
                    (6, 113939, 34294), (7, 1122772, 337982)):
        row = certify(d, d, k, m, refine)
        if row is None:
            raise ArithmeticError("known hit disagrees")
        yield dict(d=d, wanted=d, **row)
    for d in (*range(8, 201), 500, 1000):
        if d in CASES:
            wanted, first = CASES[d]
            yield search(d, wanted, 1, refine, first)
        else:
            yield search(d, 3*d//4+1, 100000, refine)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=int, nargs=2, metavar=("DIGITS", "WANTED"))
    parser.add_argument("--count", type=int, default=100000)
    parser.add_argument("--refine", action="store_true")
    out = parser.add_mutually_exclusive_group()
    out.add_argument("--check", action="store_true")
    out.add_argument("--detail", action="store_true")
    out.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if (args.check or args.write) and (args.case or args.count != 100000):
        parser.error("snapshots require the default cases")
    if args.write and args.refine:
        parser.error("write only at default precision")
    if not args.case and args.count != 100000:
        parser.error("--count requires --case")
    records = ([search(*args.case, args.count, args.refine)] if args.case
               else list(examples(args.refine)))
    if args.detail:
        for row in records:
            print(row["d"], row["wanted"], row.get("offset"), row.get("side"),
                  row["common"])
        return
    data = serialize(records)
    dest = DATA / "root_series.jsonl"
    if args.write:
        dest.write_text(data, encoding="utf-8", newline="\n")
    elif args.check:
        if data != dest.read_text(encoding="utf-8"):
            raise SystemExit("root series differs")
        print(f"{len(records)} positive-side certificates verified")
    else:
        print(data, end="")


if __name__ == "__main__":
    main()

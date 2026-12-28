"""Reproduce the committed experiments. No network or third-party packages."""
import argparse
import json
from pathlib import Path
from cert import Logs, Scale, power_floor

DATA = Path(__file__).resolve().parent / "data"


def exact(k, m, hit):
    y = power_floor(k, m, 220)
    if (k == y) != hit:
        raise RuntimeError(f"independent power check disagrees for {k}")
    return y


def roots(count=32, bits=768, distance_bits=40):
    logs = Logs(bits)
    for p, q in logs.lowers(count):
        scale = Scale(logs, p, q)
        h = scale.h0()
        for side in (-1, 1):
            row = scale.near(h, side, distance_bits)
            if row is None:
                raise RuntimeError("no candidate on this branch")
            k, m = row["k"], row["m"]
            y = exact(k, m, row["hit"])
            yield dict(p=p, q=q, floor_X=scale.x, h=h, side=side,
                       distance_bits=distance_bits, **row, floor_Y=y)


def scan(scale, a, b):
    lo, hi, hits = scale.scan_right(a, b)
    for k, m, h in hits:
        exact(k, m, True)
    return dict(p=scale.p, q=scale.q, floor_X=scale.x, first=a, last=b,
                h_min=lo, h_max=hi, hits=[dict(k=k, m=m, h=h) for k, m, h in hits])


def bands():
    logs = Logs(128)
    for p, q in logs.lowers(6):
        s = Scale(logs, p, q)
        if q <= 70777:
            yield scan(s, s.x+1, 2*s.x)
        if q in (10, 196, 325147):
            yield scan(s, 2*s.x+1, 5*s.x//2)


def serialize(rows):
    return "".join(json.dumps(r, separators=(",", ":")) + "\n" for r in rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["roots", "bands", "scan"])
    parser.add_argument("--count", type=int, default=32)
    parser.add_argument("--bits", type=int)
    parser.add_argument("--range", nargs=4, type=int, metavar=("P", "Q", "A", "B"))
    out = parser.add_mutually_exclusive_group()
    out.add_argument("--write", action="store_true", help="replace the selected snapshot")
    out.add_argument("--check", action="store_true", help="compare with snapshot")
    args = parser.parse_args()
    if args.mode == "scan":
        if not args.range or args.write or args.check:
            parser.error("scan takes --range P Q A B and writes to stdout")
        p, q, a, b = args.range
        print(serialize([scan(Scale(Logs(args.bits or 192), p, q), a, b)]), end="")
        return
    if args.range or (args.mode == "bands" and (args.bits or args.count != 32)):
        parser.error("use --range with scan, --bits or --count with roots or --bits with scan")
    if args.write and (args.count != 32 or args.bits is not None):
        parser.error("write snapshots only with default settings")
    rows = list(roots(args.count, args.bits or 768) if args.mode == "roots" else bands())
    data = serialize(rows)
    dest = DATA / (args.mode + ".jsonl")
    if args.write:
        dest.parent.mkdir(exist_ok=True)
        dest.write_text(data, encoding="utf-8", newline="\n")
    elif args.check:
        if data != dest.read_text(encoding="utf-8"):
            raise SystemExit("Snapshot differs")
    else:
        print(data, end="")
        return
    print(f"{len(rows)} rows: {dest.name}")


if __name__ == "__main__":
    main()

"""Reproduce the integer cube sieve. Requires a C++17 compiler with __int128."""
import argparse
import json
import os
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import blocks
from cert import Logs, power_floor
from study import DATA, serialize

HERE = Path(__file__).resolve().parent
START = 64
STOP = 1_000_000_000
SCALE = 1 << 128


def constants():
    l = Logs(384)
    alpha = (l.two * (SCALE**2)).floor_ratio(l.ten)
    yield from divmod(alpha, SCALE)
    c = SCALE*l.S//l.ten.hi
    if c != SCALE*l.S//l.ten.lo:
        raise ArithmeticError("ambiguous reciprocal")
    yield c
    for i in range(256):
        yield (l.ln(256+i, 256) * SCALE).floor_ratio(l.ten)
        yield 256*SCALE//(256+i) if i else 0
    for j in range(1, 16):
        yield c//j


def build(exe, parallel=True):
    flags = ["-fopenmp"] if parallel else []
    subprocess.run([os.environ.get("CXX", "g++"), "-std=c++17", "-O3", *flags,
                    str(HERE/"cube_sieve.cpp"), "-o", str(exe)], check=True)


def certify(k, l):
    f = l.two*k-l.ln(k)
    m = (f*2+l.ten).floor_ratio(l.ten*2)
    lower = (f-l.ten*m).positive()
    upper = (l.two*k-l.ln(k+1)-l.ten*m).positive()
    y = power_floor(k, m, 160)
    if (y >= k) != lower or (y > k) != upper:
        raise ArithmeticError(f"inconsistent endpoint check for {k}")
    return dict(k=k, m=m, offset=y-k)


def scan(exe, start, stop, parts=3, threads=4):
    if not START <= start < stop <= 2**30 or parts not in (3, 4) or threads < 1:
        raise ValueError("invalid cube range, parts or threads")
    args = " ".join(map(str, [start, stop, parts, *constants()]))
    run = subprocess.run([str(exe)], text=True, input=args, check=True,
                         env=dict(os.environ, OMP_NUM_THREADS=str(threads)),
                         stdout=subprocess.PIPE)
    rows = run.stdout.splitlines()
    blocks, lines, points = map(int, rows.pop().split())
    ks = list(map(int, rows))
    if (blocks != parts*(stop-start) or not 0 <= lines <= blocks
            or not lines <= points <= stop**3-start**3
            or ks != sorted(set(ks)) or any(not start**3 <= k < stop**3 for k in ks)):
        raise ArithmeticError("inconsistent sieve output")
    l = Logs(384)
    kept = [certify(k, l) for k in ks]
    return dict(first=start**3, end_exclusive=stop**3, parts=parts,
                blocks=blocks, lines=lines, points=points,
                hits=sum(r["offset"] == 0 for r in kept), kept=kept)


def verify(row):
    """Check the default partition exactly, or compare survivors after reblocking."""
    ref = json.loads((DATA/"cube_sieve.jsonl").read_text(encoding="utf-8"))
    if (row["first"], row["end_exclusive"]) != (START**3, STOP**3):
        raise ValueError("verification requires the complete cube range")
    keys = ref.keys() if row["parts"] == 3 else ("first", "end_exclusive", "kept", "hits")
    if any(row[k] != ref[k] for k in keys):
        raise ArithmeticError("cube sieve snapshot mismatch")
    prefix = blocks.scan(START**3-1)
    small = [r["k"]+i*r["q"] for r in prefix["runs"] for i in range(r["count"])]
    if small != [6, 10, 1542, 77075, 113939]:
        raise ArithmeticError("small prefix mismatch")
    return small + [r["k"] for r in row["kept"] if r["offset"] == 0]


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--start", type=int, default=START, help="inclusive cube root")
    ap.add_argument("--stop", type=int, default=STOP, help="exclusive cube root")
    ap.add_argument("--parts", type=int, default=3, choices=(3, 4))
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--serial", action="store_true", help="build without OpenMP")
    ap.add_argument("--check", action="store_true")
    opt = ap.parse_args()
    if opt.check and (opt.start, opt.stop) != (START, STOP):
        ap.error("--check uses the default cube range")
    with TemporaryDirectory() as d:
        exe = Path(d)/"sieve"
        build(exe, not opt.serial)
        row = scan(exe, opt.start, opt.stop, opt.parts, opt.threads)
    if opt.check:
        hits = verify(row)
        print(f"cube sieve OK: {len(hits)} hits in [1,{STOP**3})")
        print(*hits)
    else:
        print(serialize([row]), end="")


if __name__ == "__main__":
    main()

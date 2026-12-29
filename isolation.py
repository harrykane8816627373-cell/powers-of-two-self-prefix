"""Exact original blocks and nearby multiplier intervals. No network required."""
import argparse
from math import isqrt
from blocks import Finder, START, cube_root, scan
from cert import Logs, Unresolved, power_floor
from study import DATA, serialize

# Coarse search windows derived from OEIS A100129, table by C. Zhao and M. Li.
# https://oeis.org/A100129/b100129.txt (indices 4..36). No exact k supplied.
HINTS = [
    (77, 3), (11, 4), (112, 4), (2455, 6), (2830, 6), (1363, 8), (21112, 8),
    (34569, 8), (46532, 8), (10393, 9), (32124, 10), (97292, 10), (727800, 11),
    (2360165, 12), (5817396, 13), (60057159, 14), (85282781, 14), (17950946, 15),
    (123416216, 17), (427870531, 17), (201817156, 18), (809676660, 18),
    (2545301504, 19), (6548341585, 19), (7408948455, 20), (90038813126, 21),
    (14051544783, 22), (46654795572, 22), (50960241613, 22), (147220908931, 22),
    (673681049073, 22), (819692564252, 22), (235458852957, 23),
]
UNIT = 1 << 40


def original_block(k):
    """Find the block of k in the exact partition of blocks.scan starting at 1."""
    if k < START:
        raise ValueError("direct range has no blocks")
    target = cube_root(k)
    n, z = cube_root(START), 0
    while n < target:
        # z is the overshoot of the first start at level n above n^3.
        # Jump over levels with three steps until the next fourth step.
        b = 6*n-1
        t = min(target-n, (isqrt(b*b+24*z)-b)//6)
        if t:
            z -= t*(b+3*t)//2
            n += t
        else:
            z += n*n-3*n-1
            n += 1
    a = n**3+z
    if k < a:
        return a-(n-1)**2, a-1
    a += (k-a)//(n*n)*(n*n)
    return a, a+n*n-1


def true_block(k, bits=384):
    a, b = original_block(k)
    f = Finder(b)
    line = f.select(a, b)
    if line is None:
        raise ArithmeticError("no candidate line")
    i, r = divmod(k-line.first, line.q)
    if r or f.runs(line) != [(i, i)]:
        raise ArithmeticError("expected one hit in the original block")
    m = (line.p*k+line.h)//line.q
    if power_floor(k, m, 200) != k:
        raise ArithmeticError("independent power verification failed")
    l = Logs(bits)
    pos = ((l.two*k-l.ten*m-l.ln(k))*UNIT).floor_ratio(l.ln(k+1, k))
    if not 0 <= pos < UNIT:
        raise ArithmeticError("position not inside the interval")
    return dict(k=k, m=m, a=a, b=b, p=line.p, q=line.q, h=line.h,
                first=line.first, n=line.n, i=i,
                J0=f.interval(line, 0), J1=f.interval(line, 1), position_lo_40=pos)


def profiles():
    for index, (prefix, drop) in enumerate(HINTS, 4):
        s = 10**drop
        row = scan((prefix+1)*s-1, prefix*s)
        if row["hits"] != 1:
            raise ArithmeticError("hint did not isolate a hit")
        k = row["runs"][0]["k"]
        radius = min(k//4, 128*cube_root(k)**2)
        region = scan(k+radius, k-radius)
        if region["hits"] != 1 or region["runs"][0]["k"] != k:
            raise ArithmeticError(f"extended window around {k} did not isolate it")
        yield dict(index=index, radius=radius, **true_block(k))


def phase_arcs(N=10**15, radius=4, extra=0):
    """All k in [N,10N) with an arc meeting |t| <= radius, t=N ln(multiplier)."""
    if N < START or radius < 1:
        raise ValueError("positive radius and N >= START required")
    f = Finder(10*N, extra)
    pad = (radius*f.S+N-1)//N
    limit = radius*f.S
    a = N
    candidates = blocks = 0
    arcs = []
    while a < 10*N:
        b = min(10*N, a+cube_root(a)**2)-1
        line = f.select(a, b, pad=pad)
        blocks += 1
        a = b+1
        if line is None:
            continue
        candidates += line.n
        for i in range(line.n):
            k = line.first+i*line.q
            m = (line.p*k+line.h)//line.q
            # Left endpoint L=N*(ln(k)+m ln(10)-k ln(2)).
            lo, width = f.log_bounds(k)
            v = lo+m*f.ten-k*f.two
            if (v-k*f.dt)*N > limit:
                continue
            if (v+width+m*f.dd)*N + (N*f.S)//k+1 < -limit:
                continue
            l = f.l
            left = (l.ln(k)+l.ten*m-l.two*k)*N
            right = left+l.ln(k+1, k)*N
            if left.lo > limit or right.hi <= -limit:
                continue
            if left.hi > limit or right.lo <= -limit:
                raise Unresolved("boundary of t range")
            endpoints = []
            for w in (left, right):
                t = w.lo*UNIT//l.S
                if t != w.hi*UNIT//l.S:
                    raise Unresolved("increase endpoint precision")
                endpoints.append(t)
            y = power_floor(k, m, max(100, 2*len(str(k))+40))
            if not ((left.hi < 0 and right.lo > 0) == (y == k)):
                raise ArithmeticError("inconsistent hit test")
            arcs.append(dict(k=k, m=m, endpoints_lo_40=endpoints, error_floor=y-k))
    arcs.sort(key=lambda r: r["endpoints_lo_40"])
    return dict(N=N, radius=radius, blocks=blocks, candidates=candidates, arcs=arcs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["isolation", "arcs"])
    parser.add_argument("--extra", type=int, default=0)
    out = parser.add_mutually_exclusive_group()
    out.add_argument("--write", action="store_true")
    out.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.extra < 0 or args.extra and (args.write or args.mode != "arcs"):
        parser.error("extra bits only for checking or displaying arcs")
    rows = list(profiles()) if args.mode == "isolation" else [phase_arcs(extra=args.extra)]
    data = serialize(rows)
    dest = DATA / (args.mode+".jsonl")
    if args.write:
        dest.write_text(data, encoding="utf-8", newline="\n")
    elif args.check:
        if data != dest.read_text(encoding="utf-8"):
            raise SystemExit("Snapshot differs")
    else:
        print(data, end="")
        return
    print(f"{len(rows)} records: {dest.name}")


if __name__ == "__main__":
    main()

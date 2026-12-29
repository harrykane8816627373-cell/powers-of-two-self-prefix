"""Certified adaptive blocks for the full fixed-phase prefix problem."""
import argparse
from dataclasses import dataclass
from cert import Logs, Unresolved, power_floor
from study import DATA, serialize

START = 4096
LIMIT = 3 * 10**18


def cube_root(a):
    """Exact floor for a positive integer."""
    u = 1 << ((a.bit_length()+2)//3)
    while True:
        v = (2*u + a//(u*u))//3
        if v >= u:
            return u
        u = v


def slope(num, den, cap):
    """Last continued fraction convergent with denominator <= cap."""
    a, p, b, q = 0, 1, 1, 0
    while den:
        v, r = divmod(num, den)
        if v*q + b > cap:
            break
        a, p, b, q = p, v*p+a, q, v*q+b
        num, den = den, r
    return p, q


def negative_interval(n, near, negative):
    """Indices in [0,n) where a convex sequence is negative.

    The discrete minimum is within [near-1,near+2], clipped to [0,n).
    """
    for mid in range(max(0, near-1), min(n, near+3)):
        if negative(mid):
            break
    else:
        return None
    l, r = -1, mid
    while r-l > 1:
        j = (l+r)//2
        if negative(j):
            r = j
        else:
            l = j
    first = r
    l, r = mid, n
    while r-l > 1:
        j = (l+r)//2
        if negative(j):
            l = j
        else:
            r = j
    return first, l


def subtract(outer, inner):
    """Subtract nested closed integer intervals, None denoting empty."""
    if inner is None:
        return [] if outer is None else [outer]
    if outer is None or not outer[0] <= inner[0] <= inner[1] <= outer[1]:
        raise ArithmeticError("violated nesting")
    l, r = outer
    u, v = inner
    return [(a, b) for a, b in ((l, u-1), (v+1, r)) if a <= b]


@dataclass(frozen=True)
class Line:
    p: int
    q: int
    h: int
    first: int
    n: int


class Finder:
    """Scale all logarithms by S. Filter blocks before computing residues."""
    def __init__(self, limit, extra=0):
        if limit < 1 or extra < 0:
            raise ValueError("invalid limit or precision")
        self.limit = limit
        self.bits = max(160, 2*limit.bit_length()+48) + extra
        self.l = l = Logs(self.bits)
        self.S = S = l.S
        self.two, self.ten = l.two.lo, l.ten.lo
        self.dt, self.dd = l.two.hi-self.two, l.ten.hi-self.ten
        self.alpha = S*self.two//l.ten.hi
        self.c = S*S//l.ten.hi
        max_err = ((S*l.two.hi//self.ten+1 - self.alpha)
                   + (S*S//self.ten+1 - self.c) + 1)
        if 32*max_err*cube_root(limit)**4 > S:
            raise Unresolved("slope precision")
        self.table = [l.ln(i, 1024) for i in range(1024, 2048)]
        self.refinements = 0

    def log_bounds(self, n):
        """Return lower bound and width, by dyadic range reduction."""
        e = n.bit_length()-1
        v = n << 10
        i = v >> e
        base = self.table[i-1024]
        rest = self.l._small(v, i << e)
        return (e*self.two + base.lo + rest.lo,
                e*self.dt + base.hi-base.lo + rest.hi-rest.lo)

    def select(self, a, b, pad=0):
        """Find the one possible line, allowing |ln(multiplier)| <= pad/S.

        This only filters lines. The ordinary interval and runs methods
        still evaluate the unperturbed multiplier 1.
        """
        H = cube_root(a)**2
        if a < START or not a <= b < a+H or b > self.limit:
            raise ValueError("invalid block")
        M = (a+b+1)//2
        p, q = slope(self.alpha-self.c//M, self.S, 2*H)
        if pad < 0 or 32*q*pad >= self.ten:
            raise ValueError("multiplier range too wide for a single line")
        L = q*self.two-p*self.ten
        dL = q*self.dt+p*self.dd
        log, width = self.log_bounds(M)
        r = M*L-q*log
        h = (r+self.ten//2)//self.ten
        err = M*dL+q*width+abs(h)*self.dd
        if 32*err >= self.ten:
            raise Unresolved("center rounding")
        R = r-h*self.ten
        # Bound the linear, quadratic and log(1+1/k) contributions, rounded up.
        D = max(M-a, b-M)
        linear = (D*(abs(M*L-q*self.S)+M*dL))//M+1
        if R+err+linear+q*D*D*self.S//(2*a*a)+1+q*pad < 0:
            return None
        if R-err-linear-q*self.S//a-1-q*pad >= 0:
            return None
        first = a + (-h*pow(p, -1, q)-a) % q
        if first > b:
            return None
        return Line(p, q, h, first, 1+(b-first)//q)

    def negative(self, k, m, e):
        log, width = self.log_bounds(k+e)
        v = k*self.two-m*self.ten-log
        if v+k*self.dt < 0:
            return True
        if v-m*self.dd-width > 0:
            return False
        # Here k >= 4096 and m >= 0, so exact equality is impossible.
        bits = self.bits
        while True:
            self.refinements += 1
            bits *= 2
            l = Logs(bits)
            val = l.two*k-l.ten*m-l.ln(k+e)
            if val.lo > 0 or val.hi < 0:
                return val.hi < 0

    def interval(self, line, e):
        """Negative indices of g_e along the progression."""
        p, q, h, first, n = line.p, line.q, line.h, line.first, line.n
        L = q*self.two-p*self.ten
        dL = q*self.dt+p*self.dd
        B = first+(n-1)*q+1
        if 2*B*B*dL >= q*self.S:
            raise Unresolved("vertex precision")
        # The continuous minimizer clipped to the block moves by < 1/2.
        near = n-1 if L <= 0 else min(n-1, max(0, (q*self.S//L-e-first)//q))

        def neg(i):
            k = first+i*q
            m, rem = divmod(p*k+h, q)
            if rem or m < 0:
                raise ArithmeticError("invalid progression")
            return self.negative(k, m, e)

        return negative_interval(n, near, neg)

    def runs(self, line):
        outer = self.interval(line, 1)
        if outer is None:
            return []
        return subtract(outer, self.interval(line, 0))


def scan(limit=LIMIT, start=1, extra=0):
    if not 1 <= start <= limit:
        raise ValueError("require 1 <= start <= limit")
    f = Finder(limit, extra)
    blocks = lines = longest = 0
    runs = []
    for k in range(start, min(limit+1, START)):
        digits = str(1 << k)
        if digits.startswith(str(k)):
            runs.append(dict(k=k, m=len(digits)-len(str(k)), count=1, q=1, p=0))
    a = max(start, START)
    while a <= limit:
        b = min(a+cube_root(a)**2-1, limit)
        blocks += 1
        line = f.select(a, b)
        if line is not None:
            lines += 1
            longest = max(longest, line.n)
            for i, j in f.runs(line):
                k = line.first+i*line.q
                m = (line.p*k+line.h)//line.q
                runs.append(dict(k=k, m=m, count=j-i+1, q=line.q, p=line.p))
        a = b+1
    for run in runs:
        for i in {0, run["count"]-1}:
            k, m = run["k"]+i*run["q"], run["m"]+i*run["p"]
            if power_floor(k, m, max(80, 2*len(str(k))+32)) != k:
                raise ArithmeticError(f"independent verification failed at {k}")
    return dict(start=start, limit=limit, bits=f.bits, blocks=blocks, lines=lines,
                longest=longest, refinements=f.refinements,
                hits=sum(r["count"] for r in runs), runs=runs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--start", type=int, default=1)
    parser.add_argument("--limit", type=int, default=LIMIT)
    parser.add_argument("--extra", type=int, default=0, help="additional precision bits")
    out = parser.add_mutually_exclusive_group()
    out.add_argument("--check", action="store_true")
    out.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.extra < 0 or not 1 <= args.start <= args.limit:
        parser.error("invalid range or precision")
    if (args.check or args.write) and (args.start != 1 or args.limit != LIMIT or args.extra):
        parser.error("only defaults for snapshots")
    result = scan(args.limit, args.start, args.extra)
    data = serialize([result])
    dest = DATA / "blocks.jsonl"
    if args.write:
        dest.write_text(data, encoding="utf-8", newline="\n")
    elif args.check:
        if data != dest.read_text(encoding="utf-8"):
            raise SystemExit("Snapshot differs")
    else:
        print(data, end="")
        return
    print(f"{result['blocks']} blocks, {result['hits']} hits: {dest.name}")


if __name__ == "__main__":
    main()

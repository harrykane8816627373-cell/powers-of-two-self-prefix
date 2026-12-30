"""Certified parity tables on two nested grids and bounds for discarded moments."""
import argparse
from collections import Counter
from fractions import Fraction as F

from cert import Logs, Unresolved
from detband import H, N, P, Q
from dual_bounds import Ball, ONE, S, ZERO, turns
from energy_lower import certificate, enclose, phase, unique_floor
from study import DATA, serialize
from tangents import directions

BITS = 60
MODULI = (8192, 8204)
PAIRS = ((1, 2), (2, 3), (3, 1))
TOL = ONE/10**10


def fifth_root(n):
    lo, hi = 0, 1 << ((n.bit_length()+4)//5)
    while hi-lo > 1:
        m = (lo+hi)//2
        if m**5 <= n:
            lo = m
        else:
            hi = m
    return lo


root = fifth_root(N*S**5)
U = Ball(root, root+1)


def inside(x, a, b):
    if (a-x).lo > 0 or (x-b).lo > 0:
        return False
    if (x-a-TOL).lo > 0 and (b-x-TOL).lo > 0:
        return True
    raise Unresolved("grid cell in a transition strip")


def grid(logs, q, p, L, s):
    """Enumerate the two supports by the integer layer q*i-p*j."""
    M = L//s
    scale = logs.S//S
    if scale < 1:
        raise ValueError("at least 160 log bits required")

    def enclose(z):
        return Ball(z.lo//scale, -((-z.hi)//scale))

    rate = enclose(logs.two*q-logs.ten*p)
    ln10 = enclose(logs.ten)
    X = q*ONE/rate
    start = ((X-H*74/1000)*M).floor()+1
    stop = ((X-H*60/1000)*M).floor()

    def level(j):
        return (rate*j-q*M*enclose(logs.ln(j,M)))/ln10

    radius = s*s*U/50
    h0 = (level(stop)-radius*q*M/N).floor()+1
    h1 = (level(start)+radius*q*M/N).floor()
    first, second = set(), set()
    inv = pow(p, -1, q)
    tested = 0
    for h in range(h0,h1+1):
        for j in range(start+(-inv*h-start) % q,stop+1,q):
            i, rem = divmod(p*j+h,q)
            if rem:
                raise ArithmeticError("layer mismatch")
            tested += 1
            z = N*(level(j)-h)/(q*M)
            if not inside(z/(s*s*U),-ONE/50,ONE/50):
                continue
            t = (j*ONE/M-X)/H
            if not inside(t,-74*ONE/1000,-60*ONE/1000):
                raise ArithmeticError("horizontal range")
            cell = j % M,i % M
            if cell in second:
                raise ArithmeticError("repeated lift")
            second.add(cell)
            if (inside(t,-71*ONE/1000,-63*ONE/1000)
                    and inside(z,15*ONE/100,25*ONE/100)):
                first.add(cell)
    return first,second,tested


def parity(v):
    return (v[0] & 1)+2*(v[1] & 1)


def table(first,second,M,cache):
    hist = [Counter() for _ in range(16)]
    for v in first:
        x,y = v
        row = 4*parity(v)
        for w in second:
            k = (x*w[1]-y*w[0]) % M
            hist[row+parity(w)][min(k,M-k)] += 1
    out = []
    for entry in hist:
        val = ZERO
        for k,count in entry.items():
            if (M,k) not in cache:
                cache[M,k] = turns(k*ONE/M)[0]
            val += count*cache[M,k]
        out.append(val/(M*M))
    return out


def grid_rows(bits):
    logs = Logs(bits)
    cache = {}
    for L in MODULI:
        if not (N*N <= L**5 <= 32*N*N and L % 4 == 0):
            raise ValueError("invalid nested scales")
        for p,q in directions(logs,P,Q):
            tables, details = [], []
            for s in (1,2):
                first,second,tested = grid(logs,q,p,L,s)
                vals = table(first,second,L//s,cache)
                tables.append(vals)
                details.append(dict(s=s,tested=tested,first=len(first),second=len(second),
                                    origin=int((0,0) in first),real=[v.packed(BITS) for v in vals]))
            t = [(4*v-u)/3 for u,v in zip(*tables)]
            odd = [16*t[4*a+b] for a,b in PAIRS]
            yield dict(kind="grids",p=p,q=q,L=L,grids=details,total=sum(t,ZERO).packed(BITS),
                       odd=[v.packed(BITS) for v in odd])


def crossing_row(j,bits):
    cert = certificate(j,bits)
    n = 1 << j
    # These certificates have Nv_t >= .96N-1 and q<N^2.
    # Thus |sigma'| < q/N, giving separation > N/q for the selected crossings.
    q = cert["q"]
    D = n**12
    gap = F(n,q)
    if D*gap**2 < 1 or cert["t1_256"]-cert["t0_256"] >= 128 or q >= n*n:
        raise ArithmeticError("separation bound")
    # R0 <= N^8*j^4 + 1. Even the zero moment outweighs the kernel drop.
    cap = n**8*j**4+1
    if 4*cap >= D or cert["count"] <= 1:
        raise ArithmeticError("insufficient crossings or too many omitted moments")
    return dict(kind="crossings",j=j,count=cert["count"],q=q,
                gap=[gap.numerator,gap.denominator],log2_D=12*j,
                lower_times_D_over_mass_squared=[1,4])


def ray_row(j, bits):
    """One primitive ray q=16N. Resolve its crossings on a fixed subinterval."""
    # The quotient q/(q ln 2 - p ln 10) amplifies log errors by O(N^2).
    bits += 2*j
    logs = Logs(bits)
    n = 1 << j
    q = 16*n
    lo, hi = enclose(logs.two, bits)
    a, b = enclose(logs.ten, bits)
    p = 2*unique_floor((q*lo-16)/(2*b), (q*hi-16)/(2*a))+1
    delta = q*lo-p*b, q*hi-p*a
    x0 = q/delta[1], q/delta[0]
    if not (87*n < 100*x0[0] <= 100*x0[1] < 117*n):
        raise Unresolved("stationary point")
    # x_t is between X-1 and X. Use 1/(x+1) < ln(1+1/x) < 1/x.
    if not (5*b*(x0[1]+1) < q < 9*a*(x0[0]-1)):
        raise Unresolved("derivative bounds")
    floors = []
    for k in range(5):
        left, right = phase(logs,bits,q,delta,x0,F(k,4))
        value = unique_floor(left,right)
        if left <= value:
            raise Unresolved("integer endpoint")
        floors.append(value)
    counts = [x-y for x,y in zip(floors,floors[1:])]
    if sum(counts[1:3]) < 2 or j < 300:
        raise ArithmeticError("interior coverage")
    return dict(kind="ray", j=j, q=q, p=p, quarters=counts)


def profiles(bits):
    yield from grid_rows(bits)
    for j in (66,72,78,84,90):
        yield crossing_row(j,bits)
    for j in (320,336,352,368,384):
        yield ray_row(j,bits)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bits",type=int,default=256)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--check",action="store_true")
    modes.add_argument("--write",action="store_true")
    args = parser.parse_args()
    rows = list(profiles(args.bits))
    data = serialize(rows)
    path = DATA/"doubling.jsonl"
    if args.check and data != path.read_text(encoding="utf-8"):
        raise SystemExit("snapshot differs")
    if args.write:
        path.write_text(data,encoding="utf-8",newline="\n")
    for r in rows:
        if r["kind"] == "grids":
            print(r["q"],r["L"],[(s["first"],s["second"],s["origin"]) for s in r["grids"]],
                  r["total"],r["odd"])
        elif r["kind"] == "crossings":
            print("j",r["j"],"crossings",r["count"],"log2 D",r["log2_D"])
        else:
            print("j",r["j"],"ray quarters",r["quarters"])


if __name__ == "__main__":
    main()

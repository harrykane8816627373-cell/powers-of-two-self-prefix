"""Certify crossings of stationary phases in narrow windows that avoid integers."""
import argparse
from fractions import Fraction as F
from math import gcd

from cert import Logs, Unresolved
from study import DATA, serialize


def enclose(a, bits):
    return F(a.lo, 1 << bits), F(a.hi, 1 << bits)


def unique_floor(lo, hi):
    if lo > hi or lo//1 != hi//1:
        raise Unresolved("floor crosses an integer")
    return lo//1


def position(x0, t):
    # x_t - (X-t) = t(1-t)/(x_t+1-t), X-1 <= x_t <= X.
    a, b = x0
    if not (1 < a <= b and 0 <= t <= 1):
        raise ValueError("stationary position out of range")
    return (a-t+t*(1-t)/(b+1-t), b-t+t*(1-t)/(a-t))


def phase(logs, bits, q, delta, x0, t):
    x, y = position(x0,t)
    log10a, log10b = enclose(logs.ten,bits)

    def ln(v):
        return enclose(logs.ln(v.numerator, v.denominator),bits)

    # delta = q ln 2 - p ln 10 is positive. Natural logarithms here.
    a = x*delta[0]-q*((1-t)*ln(y)[1]+t*ln(y+1)[1])
    b = y*delta[1]-q*((1-t)*ln(x)[0]+t*ln(x+1)[0])
    quotients = [s/u for s in (a,b) for u in (log10a,log10b)]
    return min(quotients), max(quotients)


def direction(j, bits, logs):
    if j % 3 or j < 60:
        raise ValueError("need large layer divisible by three")
    n = 1 << j
    lo, hi = enclose(logs.two,bits)
    a, b = enclose(logs.ten,bits)
    num = 1 << (4*j//3)
    qlo, qhi = F(num)/(j*hi)**2, F(num)/(j*lo)**2
    q = unique_floor(3*qlo/4,3*qhi/4)
    if not qhi/2 < q < qlo:
        raise Unresolved("denominator cutoff")
    start = unique_floor(q*(lo-F(1,n))/b, q*(hi-F(1,n))/a)
    for p in range(start,start-100,-1):
        if gcd(p,q) != 1:
            continue
        delta = q*lo-p*b, q*hi-p*a
        if delta[0] <= 0:
            raise Unresolved("slope sign")
        x0 = q/delta[1], q/delta[0]
        if 96*n < 100*x0[0] <= 100*x0[1] < 104*n:
            return p, q, delta, x0
    raise Unresolved("no direction in test range")


def certificate(j, bits=256):
    logs = Logs(bits)
    p,q,delta,x0 = direction(j,bits,logs)
    for i in range(52,205):
        t0,t1 = F(i-1,256),F(i+1,256)
        if not F(1,5) < t0 < t1 < F(4,5):
            continue
        # On this whole t-interval, x_t lies in a strip of radius 1/64.
        x,y = position(x0,t1)[0],position(x0,t0)[1]
        m = (32*(x+y)+F(1,2))//1
        z = F(m,64)
        if min(z%1,(-z)%1) <= F(1,5) or not z-F(1,64) < x < y < z+F(1,64):
            continue
        high = unique_floor(*phase(logs,bits,q,delta,x0,t0))
        low = unique_floor(*phase(logs,bits,q,delta,x0,t1))
        # Check strict endpoints so a floor is also safe at the upper endpoint.
        if phase(logs,bits,q,delta,x0,t0)[0] <= high or phase(logs,bits,q,delta,x0,t1)[0] <= low:
            raise Unresolved("phase may equal an integer")
        if high > low:
            return dict(j=j, q=q, p=p, z64=m, t0_256=i-1, t1_256=i+1,
                        first=low+1, last=high, count=high-low)
    raise Unresolved("no certified crossing")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bits", type=int, default=256)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--check", action="store_true")
    group.add_argument("--write", action="store_true")
    args = parser.parse_args()
    rows = [certificate(j,args.bits) for j in (66,72,78,84,90)]
    data = serialize(rows)
    path = DATA/"energy_lower.jsonl"
    if args.check and data != path.read_text(encoding="utf-8"):
        raise SystemExit("snapshot differs")
    if args.write:
        path.write_text(data, encoding="utf-8", newline="\n")
    for row in rows:
        print("j={j}, crossings={count}, z*64={z64}".format(**row))


if __name__ == "__main__":
    main()

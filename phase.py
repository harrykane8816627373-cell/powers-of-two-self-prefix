"""Enclose a fixed-phase Fourier remainder via its physical-space identity."""
import argparse
from fractions import Fraction as F
from math import factorial
import json
from cert import Logs, Scale, Unresolved
from study import DATA, serialize

ORDER = 8
RADIUS = F(49,100)
WIDTH = F(3,8)
INTEGRAL = F(2**(2*ORDER+1) * factorial(ORDER)**2, factorial(2*ORDER+1))
PREC = 48
U = 1 << PREC


def phi(x):
    return max(F(0), 1-x*x)**ORDER


def bump(lo, hi, center, radius):
    a,b = (lo-center)/radius, (hi-center)/radius
    return min(phi(a),phi(b)), F(1) if a <= 0 <= b else max(phi(a),phi(b))


def outward(lo, hi):
    return [int(lo*U//1), int(-((-hi)*U//1))]


def mass(l):
    # W = integral of w and main = W * integral of V(t)/t.
    w = WIDTH*INTEGRAL*l.S
    return w/l.ten.hi, w/l.ten.lo


def evaluate(s, hits):
    low = high = F(0)
    for row in hits:
        h,k = row["h"],row["k"]
        if not s.hit(h,k):
            raise ValueError("invalid hit")
        den = s.l.S*s.q
        g = s.g(h,k)
        # z=k*ln(Y/k), u=k/X
        z0,z1 = F(k*g.lo,den),F(k*g.hi,den)
        u0,u1 = F(k*s.L.lo,den),F(k*s.L.hi,den)
        vlo,vhi = bump(u0,u1,F(5,2),RADIUS)
        wlo,whi = bump(z0,z1,F(1,2),WIDTH)
        low += u0*vlo*wlo
        high += u1*vhi*whi
    w0,w1 = mass(s.l)
    # The sampled unimodal bump has total variation 2.
    err = F(2,s.x)
    return (low,high), (w0*(RADIUS*INTEGRAL-err),w1*(RADIUS*INTEGRAL+err))


def report(layers):
    l = Logs(320)
    t0=t1=z0=z1=F(0)
    w0,w1=mass(l)
    for j,r in enumerate(layers,1):
        s=Scale(l,r["p"],r["q"])
        if s.x < 400 or s.q <= 2:
            raise ValueError("unsupported scale")
        (a,b),(d,e) = evaluate(s,r["hits"])
        t0+=a
        t1+=b
        z0+=d
        z1+=e
        yield dict(J=j,q=s.q,bits=PREC,block_T=outward(a,b),
                   total_T=outward(t0,t1),total_zero=outward(z0,z1),
                   R_per_block=outward((t0-z1)/j,(t1-z0)/j),
                   minus_main=outward(-w1*RADIUS*INTEGRAL,-w0*RADIUS*INTEGRAL))


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    opt=ap.add_mutually_exclusive_group()
    opt.add_argument("--write",action="store_true")
    opt.add_argument("--check",action="store_true")
    args=ap.parse_args()
    rows=list(map(json.loads,(DATA/"layers.jsonl").read_text().splitlines()))
    if len(rows)!=9:
        raise Unresolved("expected the complete 9-row scan")
    data=serialize(report(rows))
    dest=DATA/"phase.jsonl"
    if args.write:
        dest.write_text(data,encoding="utf-8",newline="\n")
    if args.check and dest.read_text(encoding="utf-8")!=data:
        raise SystemExit("phase snapshot differs")
    print(data,end="")

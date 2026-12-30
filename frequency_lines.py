"""Exact residue filters on affine lines of the two endpoint frequencies."""
import argparse
from functools import lru_cache
from math import gcd

from cert import Logs, Unresolved
from dual_bounds import ONE, ZERO, turns
from absolute_heads import ratio
from residual_bands import weight, coefficient
from study import DATA, serialize

DIRECTIONS = ((1, 1), (2, 1), (1, -2))
OFFSETS = (-1, 0, 1)


def rows(j, refine=False):
    """Sharp subrectangle and interpolation time 1/2. No phase shift."""
    N = 1 << j
    logs = Logs(320 if refine else 224)

    @lru_cache(None)
    def label(n):
        h = logs.ln(n+1, n)
        y = logs.two*(2*n)-logs.ln(n*(n+1))
        if refine:
            y = (logs.two*n-logs.ln(n))*2-h
        return ratio(y, logs.ten*2), ratio(h, logs.ten)

    for d in range(N//4+1, (129*N+511)//512):
        for n in range(512*d//129, 4*d):
            l = n+d
            top, bottom = l*(l+1), n*(n+1)
            if 16*top <= 25*bottom or 512**2*top >= 641**2*bottom:
                continue
            x, hn = label(n)
            y, hl = label(l)
            yield n, l, x, y, hn-hl


def particular(r, s):
    """One solution to s*p-r*q=1, with r positive."""
    if r <= 0 or not s or gcd(r, s) != 1 or r+s == 0:
        raise ValueError("need a nonaxial primitive direction with nonzero sum")
    p = pow(s, -1, r)
    return p, (p*s-1)//r


def stable_weight(L, t):
    x = (L*turns(t/2)[1])**2
    if x.lo <= 0:
        raise Unresolved("kernel at an ambiguous singularity")
    return (ONE-x)*(turns(t*L/2)[1]**2/x)**2


def filtered(L, x, y, r, s, refine=False):
    """Return D and C for offsets -1,0,1 in that order, before removing 0."""
    p, q = particular(r, s)
    a = abs(r+s)
    z = (r*x+s*y)*(1 if r+s > 0 else -1)/a
    values = [[ZERO]*4 for _ in OFFSETS]
    for i in range(a):
        v = z+ONE*i/a
        w = (stable_weight(L, v) if refine else weight(L, v))/a
        re, im = turns(p*x+q*y-(p+q)*v)
        cr, ci = turns(4*L*v)
        for ix, (b, c) in enumerate(((re, -im), (ONE, ZERO), (re, im))):
            parts = b, c, b*cr-c*ci, b*ci+c*cr
            for k, part in enumerate(parts):
                values[ix][k] += w*part
    return values


def direct(L, x, y, r, s, h):
    """Small-L independent enumeration by total frequency, no residue filter."""
    out = [ZERO]*4
    for k in range(1-2*L, 6*L):
        p, rem = divmod(h+r*k, r+s)
        if rem:
            continue
        q = k-p
        if s*p-r*q != h:
            raise ArithmeticError("invalid line")
        a, b = turns(x*p+y*q)
        for index, center in ((0, 0), (2, 4*L)):
            t = coefficient(L, k-center)
            out[index] += a*t
            out[index+1] += b*t
    return [v/(4*L**4) for v in out]


def certificate(j, refine=False):
    N = 1 << j
    L = 32*N
    origin = ZERO
    main = ONE*coefficient(L, 0)/(4*L**4)
    accum = {(r, s, h): [ZERO]*4 for r, s in DIRECTIONS for h in OFFSETS}
    count = 0
    for _, _, x, y, delta in rows(j, refine):
        origin += delta*main
        count += 1
        for r, s in DIRECTIONS:
            entries = filtered(L, x, y, r, s, refine)
            for h, entry in zip(OFFSETS, entries, strict=True):
                if h == 0:
                    entry[0] -= main
                result = accum[r, s, h]
                for k, value in enumerate(entry):
                    result[k] += value*delta
    output = []
    for key, parts in accum.items():
        if key[2] == 0:
            if not parts[1].lo <= 0 <= parts[1].hi:
                raise ArithmeticError("imaginary diagonal on a symmetric line")
            parts[1] = ZERO
        output.append(dict(line=list(key), values=[v.packed(56) for v in parts]))
    return dict(j=j, labels=count, origin=origin.packed(56), sums=output)


def snapshot(refine=False):
    return serialize(certificate(j, refine) for j in (10, 12, 15))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refine", action="store_true")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = snapshot(args.refine)
    if args.check:
        if result != (DATA/"frequency_lines.jsonl").read_text(encoding="utf-8"):
            raise SystemExit("Line snapshot differs")
        print("Affine line sums verified")
    else:
        print(result, end="")


if __name__ == "__main__":
    main()

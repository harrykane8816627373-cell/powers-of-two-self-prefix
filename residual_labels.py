"""Certify the near part of the critical matrix by joining integer endpoints."""
import argparse
from math import isqrt

from blocks import slope
from cert import I, Logs, Unresolved
from dual_bounds import Ball, ONE, S
from residual_bands import matrix, reconstruct
from study import DATA, serialize


def ceil_ratio(a, b):
    return -((-a)//b)


def endpoints(logs, N, Z, first, last, parts=1):
    """All (n,m,N*(n ln2-m ln10-ln n)) with |N(f(n)-m)| <= Z+1."""
    if not (first >= 2 and 2*(Z+1) < N and parts in (1, 2)):
        raise ValueError("invalid strip")
    scale, ten, two = logs.S, logs.ten, logs.two
    block = max(1, isqrt(N*(Z+1))//parts)
    # The actual slope error is enclosed below. A denominator budget of
    # one block keeps its linear contribution small even for a broad strip.
    cap = block
    for a in range(first, last+1, block):
        b = min(a+block-1, last)
        mid = (a+b)//2
        dist = b-mid
        p, q = slope(mid*two.lo-scale, mid*ten.hi, cap)
        step = two*q-ten*p
        center = step*mid-logs.ln(mid)*q
        slope_int = step*mid-I(q*scale, q*scale)
        padding = (ceil_ratio(q*ten.hi*(Z+1), N)
                   + ceil_ratio(dist*max(abs(slope_int.lo), abs(slope_int.hi)), mid)
                   + ceil_ratio(q*dist**2*scale, 2*a*a))
        lo, hi = center.lo-padding, center.hi+padding
        low = ceil_ratio(lo, ten.hi if lo >= 0 else ten.lo)
        high = hi//(ten.lo if hi >= 0 else ten.hi)
        if high < low:
            continue
        inverse = pow(p, -1, q)
        for h in range(low, high+1):
            start = a+(-h*inverse-a) % q
            for n in range(start, b+1, q):
                m, rem = divmod(p*n+h, q)
                if rem:
                    raise ArithmeticError("bad line residue")
                y = (two*n-ten*m-logs.ln(n))*N
                if (ten*(Z+1)-y).positive() and (ten*(Z+1)+y).positive():
                    yield n, m, y


def join(logs, N, Z, left, right, digits):
    """Recover each relevant difference, then check its two positions independently."""
    bins = {}
    for l, m, y in right:
        if y.hi-y.lo >= logs.S:
            raise Unresolved("endpoint error too large")
        bins.setdefault(y.lo//logs.S, []).append((l, m, y))
    angle_lo, angle_hi = logs.ln(5, 4), logs.ln(63, 50)
    found = {}
    for n, m, y in left:
        # The true scaled natural log difference is in (0, 1).
        if y.hi-y.lo >= logs.S:
            raise Unresolved("endpoint error too large")
        for i in range(y.lo//logs.S-2, y.lo//logs.S+2):
            for l, ml, yl in bins.get(i, ()):
                d = l-n
                if not (4*d > N and 50*d < 13*N):
                    continue
                phase = logs.two*d-logs.ten*(ml-m)
                if not (phase-angle_lo).positive() or not (angle_hi-phase).positive():
                    continue
                h1, h2 = logs.ln(n+1, n)*N, logs.ln(l+1, l)*N
                num, den = y-yl, h1-h2
                if not (num*3-den).positive() or not (den*2-num*3).positive():
                    continue
                shift = I(num.lo*h1.lo//den.hi, ceil_ratio(num.hi*h1.hi, den.lo))
                signed = y-shift
                if not (logs.ten*Z-signed).positive() or not (logs.ten*Z+signed).positive():
                    continue
                k, base, p, _, _, residual, _ = reconstruct(logs, d, digits)
                check = (residual-logs.ten*(m-base))*N
                if (k != n or p != ml-m or signed.hi < check.lo
                        or signed.lo > check.hi or d in found):
                    raise ArithmeticError("inconsistent reconstructed pair")
                if not residual.lo > 0:
                    raise Unresolved("fractional part at zero")
                found[d] = Ball(residual.lo*S//logs.ten.hi, ceil_ratio(residual.hi*S, logs.ten.lo))
    return found


def window(j, Z, bits=192, parts=1):
    N = 1 << j
    if j < 18:
        raise ValueError("use j >= 18")
    logs = Logs(bits)
    left = list(endpoints(logs, N, Z, 24*N//25, 21*N//20, parts))
    right = list(endpoints(logs, N, Z, 121*N//100, 131*N//100, parts))
    found = join(logs, N, Z, left, right, 46 if bits < 256 else 64)
    return len(left), len(right), found


def floor_sum(n, modulus, a, b):
    """Sum floor((a*i+b)/modulus) over 0 <= i < n by Euclidean division."""
    result = 0
    while True:
        q, a = divmod(a, modulus)
        r, b = divmod(b, modulus)
        result += q*n*(n-1)//2 + r*n
        n, b = divmod(a*n+b, modulus)
        if not n:
            return result
        a, modulus = modulus, a


def angle_count(logs, N):
    start, end = N//4+1, (13*N+49)//50

    def total(offset):
        def evaluate(a, b, m):
            return floor_sum(end-start, m, a, a*start-b)
        lower = evaluate(logs.two.lo, offset.hi, logs.ten.hi)
        upper = evaluate(logs.two.hi, offset.lo, logs.ten.lo)
        if lower != upper:
            raise Unresolved("ambiguous angular count")
        return lower

    return total(logs.ln(5, 4))-total(logs.ln(63, 50))


def certificate(j, Z, refine=False, *, extra_bits=0):
    if extra_bits < 0:
        raise ValueError("extra precision must be nonnegative")
    bits, parts = (256+extra_bits, 2) if refine else (192+extra_bits, 1)
    N = 1 << j
    left, right, found = window(j, Z, bits, parts)
    angles = angle_count(Logs(bits), N)
    rows = []
    for d, t in sorted(found.items()):
        z = (t-(t+ONE/2).floor())*N
        if not (z**2-ONE).positive():
            raise ArithmeticError("a reconstructed point is close to the positive arc")
        rows.append(dict(d=d, z=z.packed(32)))
    diag, re, im = matrix(found.values(), 32*N)
    # The identical formula for a single term is zero, so do not ask an
    # interval comparison to detect cancellation at that removable case.
    eigen = Ball(0) if len(found) < 2 else diag+(re**2+im**2).sqrt()
    if len(found) >= 2 and eigen.positive():
        raise ArithmeticError("unexpected positive direction")
    loss = ONE*(angles-len(found))/(2048*Z**2)
    return dict(j=j, Z=Z, angles=angles, left=left, right=right, pairs=rows,
                near=eigen.packed(80), full=[(eigen-loss).packed(80)[0], eigen.packed(80)[1]])


CASES = [(22, 2048), (36, 16384), (45, 32768), (51, 131072)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refine", action="store_true",
                        help="halve the block length and increase log precision")
    parser.add_argument("--check", action="store_true")
    opts = parser.parse_args()
    data = serialize(certificate(j, Z, opts.refine) for j, Z in CASES)
    if opts.check:
        if data != (DATA/"residual_labels.jsonl").read_text(encoding="utf-8"):
            raise SystemExit("Label snapshot differs")
        print("Endpoint joins verified")
    else:
        print(data, end="")


if __name__ == "__main__":
    main()

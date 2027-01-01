"""Primitive rational lifts, unimodular labels and exact grid intersections."""
import argparse
from fractions import Fraction as F
from math import gcd

from cert import I, Logs, Unresolved
from coded_pairs import divide, magnitude
from prefix_bound import scales, terms
from study import DATA, serialize

WORD = "ABAAB"
CASES = (6, 7, 8, 9, 10, 11, 12)


def exponents(beta):
    """Terms of the short-vector estimate, including the large constant power."""
    m, t, z = F(11, 72)-beta, F(25, 72)-beta, F(1, 48)-beta/2
    shifts = scales(WORD, t, m)
    scores = []
    for term in terms(WORD):
        if not -1 < term.x < 3:
            raise ArithmeticError("summability failure")
        scores.append((term.name, term.power(t, m, shifts)+z,
                       -F(3, 2)-term.x+term.y))
    return shifts, scores


def grid(N, d):
    """All k,m with k/d in [N,2N) and 0 <= (2^k/10^m)^(1/d) - k/d < 1."""
    if d < 1 or N < 8:
        raise ValueError("use d >= 1 and N >= 8")
    m, ten = 0, 1
    value = (d**d) << (d*N)
    for k in range(d*N, 2*d*N):
        low = k**d
        while 10*ten*low <= value:
            ten *= 10
            m += 1
        if low*ten > value:
            raise ArithmeticError("monotone march failed")
        if value < (k+d)**d*ten:
            yield k, m
        value *= 2


def mantissa(k, m, d, unit):
    """An integer enclosure for unit*(2**k/10**m)**(1/d) at a grid hit."""
    target = (unit**d << k)//10**m
    lo, hi = k*unit//d, (k+d)*unit//d+1
    if not lo**d <= target < hi**d:
        raise ArithmeticError("invalid mantissa bracket")
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**d <= target:
            lo = mid
        else:
            hi = mid
    return I(lo, hi)


def first_record(logs, N, k, m, d, refine=False):
    """A deterministic first label, based only on the reduced point."""
    factor = gcd(gcd(k, m), d)
    a, b, den = k//factor, m//factor, d//factor
    unit = N**(14 if refine else 10)
    inv = divide(I(unit, unit), mantissa(a, b, den, unit), logs.S)
    # A small finite search substitutes for the prime construction in the note.
    g = gcd(a, den)
    q = N**5 if den == 1 else g*(den*N**5+1)
    middle = ((logs.two-inv)*q).floor_ratio(logs.ten)
    for step in range(16*den):
        p = middle+(step+1)//2*(-1 if step % 2 == 0 else 1)
        if gcd(q, p) == 1 and (q*b-p*a) % den == 0:
            return q, p, (q*b-p*a)//den
    raise Unresolved("no primitive lift within finite search range")


def second_record(record, k, m, d):
    q, p, label = record
    if q*m-p*k != d*label or gcd(p, q) != 1:
        raise ValueError("point is not on a primitive first line")
    u = pow(-p, -1, q)
    v = (p*u+1)//q
    i = d+1
    q2, p2 = d*u+i*q, d*v+i*p
    label2 = u*m-v*k+i*label
    if not (gcd(q2, p2) == 1 and q*p2-p*q2 == d
            and q2*label-q*label2 == k and p2*label-p*label2 == m
            and gcd(d, label2-i*label) == gcd(gcd(k, m), d)):
        raise ArithmeticError("determinant or denominator mismatch")
    return q2, p2, label2


def minimum(logs, N, record):
    q, p, label = record
    S = logs.S
    line = logs.two*q-logs.ten*p
    s = I(line.lo//q, -(-line.hi//q))
    if not 4*N*s.lo > S or N*s.hi >= 4*S:
        raise Unresolved("angle outside verified range")
    ln_s = I(logs.ln(s.lo, S).lo, logs.ln(s.hi, S).hi)
    return divide((I(S, S)+ln_s)*q-logs.ten*label, line, S)


def certify(logs, N, d, refine=False):
    records = {}
    for k, m in grid(N, d):
        first = first_record(logs, N, k, m, d, refine)
        other = second_record(first, k, m, d)
        q, q2 = first[0], other[0]
        y, y2 = minimum(logs, N, first), minimum(logs, N, other)
        if not (N**5 <= q < q2 <= 10*N**8 and 0 < y.lo and y.hi*N**6 < (N**6-1)*logs.S
                and magnitude(y-y2).hi*q*q2*N**2 < 1000*d*logs.S):
            raise Unresolved("cannot certify interior pair")
        if first in records:
            raise ArithmeticError("first line collision")
        records[first] = (k, m, other)
    return records


def layer(j, refine=False):
    N = 1 << j
    logs = Logs(448 if refine else 256)
    a, b = (certify(logs, N, d, refine) for d in (2, 3))
    shared = []
    for record in a.keys() & b.keys():
        k, m, _ = a[record]
        r, s, _ = b[record]
        if 3*k != 2*r or 3*m != 2*s or k % 2 or m % 2:
            raise ArithmeticError("intersection not integral")
        shared.append([k//2, m//2])
    shared.sort()
    if shared != [list(pair) for pair in grid(N, 1)]:
        raise ArithmeticError("disagreement with direct integer scan")
    return dict(j=j, grid2=len(a), grid3=len(b), shared=shared)


def snapshot(refine=False):
    return serialize(layer(j, refine) for j in CASES)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--refine", action="store_true")
    parser.add_argument("--detail", action="store_true")
    args = parser.parse_args()
    for beta in (F(0), F(1, 24)):
        shifts, rows = exponents(beta)
        if any(power > 0 or constant > -1 for _, power, constant in rows):
            raise ArithmeticError("exponent check failed")
        if args.detail:
            print("beta", beta, "shifts", *shifts)
            for row in rows:
                print(*row)
    result = snapshot(args.refine)
    if args.check:
        if result != (DATA/"lift_pairs.jsonl").read_text(encoding="utf-8"):
            raise SystemExit("Lift records differ")
        print("Grid intersections and all exponent terms verified")
    else:
        print(result, end="")


if __name__ == "__main__":
    main()

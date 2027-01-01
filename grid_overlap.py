"""Certified one-sided grid tables, neighbouring fractions and sieve exponents."""
from argparse import ArgumentParser
from fractions import Fraction as F
from math import gcd, isqrt

from blocks import scan
from cert import Logs, Scale, Unresolved
from prefix_bound import scales, terms
from study import DATA, serialize


def window(N, d, left, right, bits=128, multiplier=F(1)):
    """Enumerate left <= multiplier*(2**k/10**m)**(1/d) - k/d < right."""
    if not (N >= 8 and d >= 1 and -(N//2) <= left < right <= N//2
            and isinstance(multiplier, F) and F(1, 2) <= multiplier <= 2
            and (N+right)**d < 10*(N+left)**d):
        raise ValueError("window must admit at most one decimal shift")
    unit = 1 << bits
    k0 = d*N
    # Guess just the initial decimal shift, then check both bounds.
    m = max(0, k0*30103//100000 - d*len(str(N)) - 2)
    base = 10**m * multiplier.denominator**d
    raw = (unit*(d*multiplier.numerator)**d) << k0
    while m and raw < base*unit*(k0+d*left)**d:
        m -= 1
        base //= 10
    lo, rem = divmod(raw, base)
    hi = lo+bool(rem)
    for k in range(k0, 2*k0):
        low = unit*(k+d*left)**d
        while lo >= 10*low:
            m += 1
            lo, hi = lo//10, (hi+9)//10
        top = unit*(k+d*right)**d
        if lo < low or hi >= 10*low or lo < top <= hi:
            raise Unresolved("uncertain grid boundary")
        if hi < top:
            yield k, m
        lo *= 2
        hi *= 2


def width(N, p, Q, logs):
    diff = (logs.two*Q-logs.ten*p)*Q
    if not (gcd(p, Q) == 1 and 24 <= Q <= isqrt(N)
            and max(-diff.lo, diff.hi) < logs.ten.lo):
        raise ValueError("invalid separation certificate")
    return Q//24


def tables(j, p, Q, bits=128):
    N = 1 << j
    B = width(N, p, Q, Logs(bits))

    def index(d, left, right):
        cells = {}
        for k, m in window(N, d, left, right, bits):
            cell = 12*k//(d*Q)
            if cell in cells:
                raise ArithmeticError("repeated grid cell")
            cells[cell] = k, m
        return cells

    a, b = index(2, -B, 1), index(3, 0, B)
    hits = []
    for cell in sorted(a.keys() & b.keys()):
        k, m = a[cell]
        u, v = b[cell]
        if 3*k != 2*u or 3*m != 2*v:
            raise ArithmeticError("false overlap")
        hits.append([k//2, m//2])
    direct = [list(pair) for pair in window(N, 1, 0, 1, bits)]
    if hits != direct:
        raise ArithmeticError("lost a hit")
    return dict(j=j, Q=Q, B=B, cells2=len(a), cells3=len(b), hits=hits)


def phase_sample(bits=128):
    """Compare full lists on a post-selected direction, including all lags."""
    N = 1 << 18
    B = width(N, 146, 485, Logs(bits))
    q, p = 19543, 5883
    common = None
    hits = []
    for mult in (F(1), F(249997, 250000)):
        left = list(window(N, 2, -B, 1, bits, mult))
        right = list(window(N, 3, 0, B, bits, mult))
        pairs, zero = [], []
        for k, m in left:
            for r, s in right:
                lag, rest = divmod(2*r-3*k, q)
                if rest or 2*s-3*m != p*lag:
                    continue
                if lag:
                    pairs.append([lag, k, m, r, s])
                else:
                    zero.append([k//2, m//2])
        if common is not None and common != pairs:
            raise ArithmeticError("nonzero lag lists differ")
        common = pairs
        if zero != [list(z) for z in window(N, 1, 0, 1, bits, mult)]:
            raise ArithmeticError("wrong zero lag")
        hits.append(zero)
    return dict(n=18, p=p, q=q, multipliers=["1", "249997/250000"],
                common=common, hits=hits)


def links(bits=128):
    """Join the two lists of nonzero pairs by the middle bin on one small layer."""
    N, Q, L = 1 << 16, 196, 10240
    B = width(N, 59, Q, Logs(bits))
    far = list(window(N, 2, -6, -4, bits))
    near = list(window(N, 3, 4, 6, bits))

    def index(d, left, right, endpoints, start):
        records = {}
        for k, m in window(N, d, left, right, bits):
            cell = 12*k//(d*Q)
            origin = F(cell*Q, 12)
            sign = 1 if origin < 3*N//2 else -1
            edges = [(a, b) for a, b in endpoints
                     if start*L <= sign*(F(a, 6//d)-origin) < (start+1)*L]
            if edges:
                if cell in records:
                    raise ArithmeticError("repeated middle cell")
                records[cell] = (F(k, d), F(m, d), edges)
        return records

    incoming = index(3, 0, B, far, 3)
    outgoing = index(2, -B, 1, near, 1)
    joined = []
    for cell in sorted(incoming.keys() & outgoing.keys()):
        k, m, first = incoming[cell]
        r, s, last = outgoing[cell]
        if (k, m) != (r, s) or k.denominator != 1 or m.denominator != 1:
            raise ArithmeticError("nonintegral middle point")
        for a, b in first:
            for u, v in last:
                if (a-2*k)*(v-3*m) == (b-2*m)*(u-3*k):
                    raise ArithmeticError("parallel edges")
        joined.append([int(k), int(m), len(first), len(last)])
    return dict(n=16, L=L, joined=joined)


def below(scale, h, x0, bound, length):
    """Indices i in [0,length) with F_h(x0/6+iq) < bound, as a range."""
    q = scale.q

    def negative(i):
        x = x0+6*q*i
        test = (scale.L*x-scale.l.ten*(6*h)
                -scale.l.ln(x+6*bound, 6)*(6*q))
        return not test.positive()

    # The log comparison is convex with its minimum at X-bound.
    mid = (6*(scale.x-bound)-x0)//(6*q)
    for i in (mid, mid+1, mid+2):
        seed = max(0, min(i, length-1))
        if negative(seed):
            break
    else:
        return range(0)
    lo, hi = -1, seed
    while hi-lo > 1:
        n = (lo+hi)//2
        if negative(n):
            hi = n
        else:
            lo = n
    start = hi
    lo, hi = seed, length
    while hi-lo > 1:
        n = (lo+hi)//2
        if negative(n):
            lo = n
        else:
            hi = n
    return range(start, hi)


def lag_count(N, B, scale, lag):
    """Count pairs separated by lag*(q,p)/6. Here lag must be nonzero."""
    q = scale.q
    shift = q*lag
    s = F(abs(shift), 6)
    if not lag or s*100 > N or not (N < scale.x < 2*N and 1 <= B < N//2):
        raise ValueError("outside lag bounds")
    w = s/N+3*B/s
    if w > F(1, 3):
        raise ValueError("strip too wide")
    radius = 3+int(q*(w*w+F(2*B, N))/2)
    center = scale.h0()
    left, right = 6*N+max(-shift, 0), 12*N-max(shift, 0)
    count = 0
    for h in range(center-radius, center+radius+1):
        offset = -6*scale.inv*h+3*q*lag
        x0 = left + (offset-left) % (6*q)
        size = (right-x0+6*q-1)//(6*q)
        if size <= 0:
            continue
        outer = below(scale, h, x0, 1, size)
        if not outer:
            continue
        other = below(scale, h, x0+shift, B, size)
        a, b = max(outer.start, other.start), min(outer.stop, other.stop)
        if a >= b:
            continue
        # Exclude the union of the two lower failures only once.
        holes = [below(scale, h, x0, -B, size),
                 below(scale, h, x0+shift, 0, size)]
        for hole in sorted(holes, key=lambda r: r.start):
            count += max(0, min(hole.start, b)-a)
            a = max(a, hole.stop)
        count += max(0, b-a)
    return count


def sign_at(scale, h, k, d, tenths):
    """Compare 2**(k/d) 10**(-m/d) to k/d + tenths/10 on q*y-p*x=h."""
    log = scale.l.ln(10*k+tenths*d, 10*d)
    return (scale.L*k-scale.l.ten*(d*h)-log*(d*scale.q)).positive()


def neighbours(scale, D):
    """Use only the right branch at h0. Each output has gap numerator one."""
    if D < 2:
        raise ValueError("D must be at least two")
    p, q, h = scale.p, scale.q, scale.h0()
    u = -scale.inv*h % q
    v = (p*u+h)//q
    anchor = scale.near(h, 1)["k"]
    for d in range(D, 2*D):
        # First lattice point to the right of X with t >= 1/10.
        lo = (scale.x*d-u*d)//q
        hi = (anchor-u)*d//q
        if sign_at(scale, h, u*d+q*lo, d, 1):
            raise Unresolved("lower bracket is not below 1/10")
        while not sign_at(scale, h, u*d+q*hi, d, 1):
            hi += d
        while hi-lo > 1:
            mid = (lo+hi)//2
            if sign_at(scale, h, u*d+q*mid, d, 1):
                hi = mid
            else:
                lo = mid
        a = hi
        while not sign_at(scale, h, u*d+q*a, d, 9):
            if gcd(a, d) == 1:
                e = 2*D + ((-pow(a, -1, d)-2*D) % d)
                b = (1+a*e)//d
                k, m = u*d+q*a, v*d+p*a
                r, s = u*e+q*b, v*e+p*b
                if not (d*r-e*k == q and d*s-e*m == p and gcd(d, e) == 1
                        and gcd(k, m, d) == gcd(r, s, e) == 1):
                    raise ArithmeticError("neighbour identity")
                if not sign_at(scale, h, r, e, 9):
                    yield (k, m, d), (r, s, e)
            a += 1


def exponents():
    """All row estimates, including thinning by an arbitrary divisor."""
    v, eps = F(3819, 25000), F(1, 10**6)
    z0 = F(1, 2)-3*v
    split = F(1, 1000)
    for word, first, last in (("ABAABAAAB", F(0), split),
                              ("ABAAB", split, z0+7*eps)):
        for beta in (first, last):
            t, m, z = F(1, 2)-v-beta, v-beta, (z0-beta)/2
            shifts = scales(word, t, m)
            for term in terms(word):
                if not (-1 < term.x < 3 and -1 <= term.y <= 1):
                    raise ArithmeticError("short shifts or divisor power")
                # j ~ H**6, modulus M <= H, H = N**eps.
                cost = 4 + 6*max(term.x, 0) + max(-term.y, 0)
                error = term.power(t, m, shifts)+z+eps*cost
                if min(shifts) <= 0 or error > -13*eps:
                    raise ArithmeticError("row estimate")
                yield word, beta, term.name, error, -1-term.y


def snapshot(refine=False):
    bits = 256 if refine else 128
    result = [tables(j, p, q, bits) for j, p, q in
              ((14, 28, 93), (15, 28, 93), (16, 59, 196), (17, 59, 196),
               (18, 146, 485))]
    logs = Logs(bits)
    for j, P, Q, p, q in ((28, 4004, 13301, 48545, 161263),
                          (30, 8651, 28738, 85867, 285244)):
        N = 1 << j
        B = width(N, P, Q, logs)
        sc = Scale(logs, p, q)
        lags = [-8, -4, -2, -1, 0, 1, 2, 4, 8]
        counts = [lag_count(N, B, sc, lag) if lag else
                  scan(2*N-1, N, extra=bits-128)["hits"] for lag in lags]
        result.append(dict(j=j, B=B, p=p, q=q, lags=lags, counts=counts))
    result.append(phase_sample(bits))
    result.append(links(bits))
    for p, q in logs.lowers(5):
        sc = Scale(logs, p, q)
        D = 8*isqrt(q)
        pairs = list(neighbours(sc, D))
        result.append(dict(p=p, q=q, h=sc.h0(), D=D, pairs=len(pairs),
                           example=pairs[0] if pairs else None))
    return serialize(result)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--refine", action="store_true")
    parser.add_argument("--detail", action="store_true")
    args = parser.parse_args()
    for row in exponents():
        if args.detail:
            print(*row)
    data = snapshot(args.refine)
    if args.check:
        if data != (DATA/"grid_overlap.jsonl").read_text(encoding="utf-8"):
            raise SystemExit("grid overlap snapshot differs")
        print("Grid tables, neighbouring fractions and exponent bounds verified")
    else:
        print(data, end="")


if __name__ == "__main__":
    main()

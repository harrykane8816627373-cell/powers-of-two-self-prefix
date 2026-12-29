"""Certified binary parent/child exclusion and aligned prefix constructions."""
import argparse
import json
from collections import Counter
from fractions import Fraction

from cert import Logs, power_floor
from study import DATA, serialize

DIGITS = 100000
WIDTH = 18


def slots():
    """k = a*10^t-s, k' = 2*k+b. The last entry is the shift in Q=k+b-1."""
    for b in (0, 1):
        for s in range(3-b):
            yield b, s, 2-b, b-1-s


def alpha_digits(length):
    """Certify floor(10^length log10(2)); emit via chunks below str's limit."""
    scale = 10**length
    logs = Logs(scale.bit_length()+128)
    value = (logs.two*scale).floor_ratio(logs.ten)
    if value != decimal_floor(scale):
        raise ArithmeticError("independent decimal series disagrees")
    parts = []
    while length > 0:
        size = min(length, 1200)
        value, rest = divmod(value, 10**size)
        parts.append(str(rest).zfill(size))
        length -= size
    if value:
        raise ArithmeticError("alpha outside (0,1)")
    return "".join(reversed(parts))


def decimal_floor(scale):
    """Second enclosure via log(2)=log(3/2)+log(4/3), decimal fixed point."""
    unit = scale*10**16

    def log_bounds(b):
        # Each floored odd term loses less than one unit before doubling.
        power, total, terms = unit//b, 0, 0
        while power:
            total += power//(2*terms+1)
            power //= b*b
            terms += 1
        # Remaining geometric tail before doubling < b^2/(b^2-1) < 2.
        return 2*total, 2*(total+terms+2)

    low1, high1 = log_bounds(5)
    low2, high2 = log_bounds(7)
    low3, high3 = log_bounds(9)
    lo, hi = low1+low2, high1+high2
    left = scale*lo//(3*hi+high3)
    right = scale*hi//(3*lo+low3)
    if left != right:
        raise ArithmeticError("increase the decimal guard")
    return left


def exact(logs, n):
    if n < 2:
        raise ValueError("need n >= 2")
    m = (logs.two*n - logs.ln(n)).floor_ratio(logs.ten)
    lt = (logs.ten*m+logs.ln(n+1)-logs.two*n).positive()
    if lt != (power_floor(n, m, 120) == n):
        raise ArithmeticError("power check disagrees")
    return lt


def parents(digits=DIGITS, first=12, width=WIDTH):
    if not 2 <= first <= width or digits < first:
        raise ValueError("inconsistent scan limits")
    text = alpha_digits(digits+width)
    unit = 10**width
    # Unknown tail of a*10^t alpha + shift*alpha contributes at most 5 units.
    alpha = int(text[:width])
    limit = 2*10**(width-first)+5
    logs = Logs(256)
    results = []
    for b,s,a,shift in slots():
        pairs = []
        for t in range(1, first):
            n = a*10**t-s
            if exact(logs, n) and exact(logs, 2*n+b):
                pairs.append(n)
        closest = unit
        where = None
        possible = []
        for t in range(first, digits+1):
            rem = (a*int(text[t:t+width])+shift*alpha) % unit
            dist = min(rem, unit-rem)
            if dist < closest:
                closest, where = dist, t
            if dist <= limit:
                possible.append(t)
        results.append(dict(b=b, s=s, a=a, shift=shift, early_pairs=pairs,
                            minimum=closest, at=where, unresolved=possible))
    return dict(digits=digits, first=first, width=width, limit=limit,
                first_alpha=alpha, last_alpha=text[-width:], cases=results)


def prefix_family(logs, p, q, ticket=1, extra=0):
    """One seed and all k_i=2^i n+i up to 8*4^i*(ticket+2) <= q."""
    if extra < 0 or ticket < 1 or 8*(ticket+2) > q:
        raise ValueError("invalid family parameters")
    error = logs.two*q-logs.ten*p
    if not error.positive() or not (logs.ten-error*q).positive():
        raise ValueError("need 0 < alpha-p/q < q^-2")
    d = len(str(q*q-1))+extra
    T = 10**d
    s = pow(p, -1, q)*(ticket-(logs.two*(T*q)).floor_ratio(logs.ten)) % q
    n = T+s
    exponent = (logs.two*n).floor_ratio(logs.ten)
    frac = (logs.two*n-logs.ten*exponent)*q
    if not ((frac-logs.ten*ticket).positive() and
            (logs.ten*(ticket+2)-frac).positive()):
        raise ArithmeticError("seed outside the target interval")
    rows = []
    i = 0
    while 8*4**i*(ticket+2) <= q:
        a = 2**i
        k, m = a*n+i, a*exponent-d
        # Smallest decimal power B with q*B >= 8*a^2*(ticket+2)*T.
        B, omitted = 1, 0
        while q*B < 8*a*a*(ticket+2)*T:
            B *= 10
            omitted += 1
        y = power_floor(k, m, 2*len(str(k))+64)
        if not (a*T <= k <= y < a*T+B and k//B == y//B and T % B == 0):
            raise ArithmeticError("aligned prefixes disagree")
        rows.append(dict(i=i, digits=len(str(k)), prefix=len(str(k))-omitted,
                         difference=y-k))
        i += 1
    return dict(p=p, q=q, d=d, ticket=ticket, s=s, exponent=exponent,
                levels=len(rows), first_three=rows[:3], last=rows[-1])


def energy(hits):
    """Exact alternating energy in the basis (1, sqrt(2))."""
    hits = set(hits)
    if any(n <= 0 for n in hits):
        raise ValueError("require positive indices")
    lag = Counter()
    for k in hits:
        for r in range(1, k.bit_length()):
            if k >> r in hits:
                lag[r] += 1
    x, y = Fraction(len(hits)), Fraction(0)
    for r, count in lag.items():
        if r % 2:
            y -= Fraction(2*count, 1 << ((r+1)//2))
        else:
            x += Fraction(2*count, 1 << (r//2))
    return dict(count=len(hits), pairs=sorted(lag.items()),
                rational=[x.numerator, x.denominator],
                sqrt2=[y.numerator, y.denominator])


def known_energy():
    blocks = json.loads((DATA/"blocks.jsonl").read_text(encoding="utf-8"))
    hits = {r["k"]+i*r["q"] for r in blocks["runs"] for i in range(r["count"])}
    if len(hits) != blocks["hits"]:
        raise ArithmeticError("inconsistent hit count")
    return dict(limit=blocks["limit"], **energy(hits))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--digits", type=int, default=DIGITS)
    opts = ap.add_mutually_exclusive_group()
    opts.add_argument("--write", action="store_true")
    opts.add_argument("--check", action="store_true")
    args = ap.parse_args()
    if args.digits != DIGITS and (args.write or args.check):
        ap.error("snapshots require default parameters")
    logs = Logs(1024)
    rows = [parents(args.digits), known_energy()]
    for i,(p,q) in enumerate(logs.lowers(40), 1):
        if i in (8, 16, 24, 32, 40):
            rows.append(prefix_family(logs, p, q))
    data = serialize(rows)
    print(data, end="")
    path = DATA/"joint.jsonl"
    if args.check and data != path.read_text(encoding="utf-8"):
        raise SystemExit("snapshot differs")
    if args.write:
        path.write_text(data, encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()

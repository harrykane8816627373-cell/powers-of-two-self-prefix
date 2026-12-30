"""Exact signed dyadic layout experiments, including losses under cancellation."""
import argparse
from collections import defaultdict
from fractions import Fraction
from study import DATA, serialize
from cert import Unresolved


def scan(first, last, width, keep=36):
    """Enumerate n <= 2^k/10^m < n+1 or a signed near miss, with integer enclosures."""
    if not (1 <= first <= last and 1 <= width < (1 << (first-1)) and keep >= 4):
        raise ValueError("invalid layers, width or precision")
    cap = 10**keep
    lo = hi = unit = 1
    entries = []
    for n in range(1, 1 << (last+1)):
        lo, hi = lo*2, hi*2
        if hi >= cap:
            lo, hi = lo//10, (hi+9)//10
            if n > 1 << first:
                if unit < 10:
                    raise Unresolved("too few significant digits")
                unit //= 10
        if n < 1 << first:
            continue
        # unit is a power of ten. Choose the greatest divisor with ratio >= n-width.
        left = n-width
        while hi < left*unit and unit >= 10:
            unit //= 10
        while lo >= left*unit*10:
            unit *= 10
        if lo < left*unit or hi >= left*unit*10:
            raise Unresolved("lower cutoff ambiguous")
        if lo >= (n+width)*unit:
            continue
        if hi >= (n+width)*unit:
            raise Unresolved("upper cutoff ambiguous")
        v = lo//unit
        if hi//unit != v:
            raise Unresolved("integer bin undecided")
        entries.append((n, v-n))
    return entries


def compare(a, b):
    """Exact sign of a+b sqrt(2)."""
    if not a or not b or a*b >= 0:
        return (a+b > 0)-(a+b < 0)
    return ((a*a > 2*b*b)-(a*a < 2*b*b))*((a > 0)-(a < 0))


def energy(entries, t, last):
    """Positive part after summation. Coefficients in this finite model are +/-1."""
    events = defaultdict(lambda: [0, 0])
    for n, error in entries:
        j = n.bit_length()-1
        if j > last:
            raise ValueError("finest layer too small")
        level = 1 << (last-j)
        x = (n-t)*level
        amp = (1 if error == 0 else -1)*(1 << (j//2))
        events[x][j % 2] += amp
        events[x+level][j % 2] -= amp
    a = b = left = x = y = 0
    for right, (u, v) in sorted(events.items()):
        if compare(a,b) > 0:
            x += (right-left)*(a*a+2*b*b)
            y += (right-left)*2*a*b
        a, b, left = a+u, b+v, right
    if a or b:
        raise ArithmeticError("unclosed intervals")
    return x, y


def coverage(entries, t, last):
    """Total overlap length as a fraction of each label's own cell length."""
    labels = {n for n,_ in entries}
    if len(labels) != len(entries):
        raise ValueError("duplicate index")
    result = dict.fromkeys(labels, 0)
    for n in labels:
        j = n.bit_length()-1
        for r in range(1, j+1):
            parent = ((n-t) >> r)+t
            if parent in labels and parent.bit_length() == j-r+1:
                result[n] += 1 << last
                result[parent] += 1 << (last-r)
    return result


def fraction_pair(x, y, den):
    a, b = Fraction(x, den), Fraction(y, den)
    return [[a.numerator, a.denominator], [b.numerator, b.denominator]]


def summarize(entries, t_values, last):
    labels = [n for n,e in entries if e == 0]
    totals = dict.fromkeys((n for n,_ in entries), 0)
    full = 1 << last
    d = len(labels)*full
    sx = sy = ux = uy = 0
    smaller = larger = zero = 0
    for t in t_values:
        x, y = energy(entries, t, last)
        cov = coverage(entries, t, last)
        for n, c in cov.items():
            totals[n] += c
        direction = compare(x-d, y)
        loss_x, loss_y = direction*(x-d), direction*y
        bound = sum(cov[n] for n in labels)
        if compare(bound-loss_x, -loss_y) < 0:
            raise ArithmeticError("pointwise overlap estimate violated")
        smaller += direction < 0
        larger += direction > 0
        zero += not (x or y)
        sx += x
        sy += y
        ux += loss_x
        uy += loss_y
    return dict(first_t=t_values[0], count=len(t_values), smaller=smaller,
                larger=larger, zero=zero,
                mean=fraction_pair(sx, sy, full*len(t_values)),
                absolute_error=fraction_pair(ux, uy, full),
                positive_cover=fraction_pair(sum(totals[n] for n in labels),0,full)[0],
                max_cover=fraction_pair(max(totals.values(),default=0),0,full)[0])


def audit(first, last, width, keep):
    entries = scan(first, last, width, keep)
    hits = [k for k,e in entries if e == 0]
    shifts = [range(64), range(128, 257), range(512, 1025)]
    return dict(first=first, last=last, width=width, candidates=len(entries),
                hits=hits, stats=[summarize(entries, ts, last) for ts in shifts])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    options = ap.add_mutually_exclusive_group()
    options.add_argument("--write", action="store_true")
    options.add_argument("--check", action="store_true")
    ap.add_argument("--keep", type=int, default=36)
    args = ap.parse_args()
    runs = [(8, 10, 32), (8, 16, 8), (8, 16, 64), (9, 18, 48), (10, 20, 32)]
    data = serialize([audit(*params, args.keep) for params in runs])
    print(data, end="")
    path = DATA/"separation.jsonl"
    if args.check and data != path.read_text(encoding="utf-8"):
        raise SystemExit("snapshot differs")
    if args.write:
        path.write_text(data, encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()

"""Phase-zero odd harmonics, complementary moment spaces and certified inertia."""
import argparse
from math import lcm, prod

from absolute_heads import ratio
from cert import Logs, Unresolved, power_floor
from dual_bounds import Ball, ONE, S, turns
from residual_labels import endpoints
from study import DATA, serialize

CASES = (8, 10, 12, 16, 20, 22)


def modulus(j):
    if j < 6:
        raise ValueError("use j >= 6")
    return 1 << (16*j-1).bit_length()


def inverse(x):
    if x.lo <= 0 <= x.hi:
        raise Unresolved("reciprocal crosses zero")
    return Ball(S*S//x.hi, -((-S*S)//x.lo))


def harmonics(z, height, B):
    """w, d and cos(theta) using only 1, 3, 5 in the centered residual."""
    c1, c3, c5 = (turns(z*h/B)[0] for h in (1, 3, 5))
    c = turns(height/B)[0]
    w = ((1-2*c)*c1+c3)/4
    d = ((2+4*c**2-4*c)*c1+(1-4*c)*c3+c5)/16
    if c1.lo <= 0 or d.lo <= 0:
        raise Unresolved("positive normalizer not certified")
    return w, d, c1


def overlaps(a, b):
    return a.lo <= b.hi and b.lo <= a.hi


def data(j, refine=False):
    B, N = modulus(j), 1 << j
    logs = Logs(320 if refine else 192)
    rows = sorted(endpoints(logs, N, j-1, N, 2*N-1, 2 if refine else 1))
    out = []
    controls = []
    for n, m, y in rows:
        if refine:
            y = (logs.two*(n-j)-logs.ln(n, N)-logs.ten*m)*N
        height = ratio(logs.ln(n+1, n)*N, logs.ten)
        z = ratio(y, logs.ten)-height/2
        w, d, c1 = harmonics(z, height, B)
        t = (turns(2*z/B)[0]-turns(height/B)[0])/2
        if not (overlaps(w, c1*t) and overlaps(d, c1*t**2)):
            raise ArithmeticError("harmonic expansions disagree")
        out.append((n, w, d, c1))
        if power_floor(n, m) == n:
            controls.append(n)
    return out, controls


def multipliers(nodes):
    """Integer multiples of the absolute barycentric weights."""
    denominators = [prod(abs(x-y) for y in nodes if x != y) for x in nodes]
    if len(set(nodes)) != len(nodes):
        raise ValueError("duplicate nodes")
    common = lcm(*denominators)
    return [common//d for d in denominators]


def positive_pivots(nodes, weights, size):
    """Inertia of an integer Hankel matrix via fraction-free elimination."""
    if not 0 <= size <= len(nodes) or len(weights) != len(nodes):
        raise ValueError("invalid moment dimensions")
    moments = [sum(w*x**p for x, w in zip(nodes, weights, strict=True))
               for p in range(2*size-1)]
    a = [moments[i:i+size] for i in range(size)]
    previous = 1
    positive = []
    for i in range(size):
        pivot = a[i][i]
        if not pivot:
            raise Unresolved("zero leading minor")
        positive.append(int(previous*pivot > 0))
        for k in range(i+1, size):
            for l in range(k, size):
                value = pivot*a[k][l]-a[k][i]*a[i][l]
                a[k][l], remainder = divmod(value, previous)
                if remainder:
                    raise ArithmeticError("inexact Bareiss division")
                a[l][k] = a[k][l]
        previous = pivot
    return positive


def inertia(nodes, weights, size):
    """Loewner brackets from pointwise lower and upper weights."""
    # A common positive rescaling keeps the exact Hankel minors small.
    bound = max((max(abs(w.lo), abs(w.hi)) for w in weights), default=0)
    shift = max(0, bound.bit_length()-384)
    samples = [positive_pivots(nodes, [w.lo >> shift for w in weights], size),
               positive_pivots(nodes, [-((-w.hi) >> shift) for w in weights], size)]
    if samples[0] != samples[1]:
        raise Unresolved("leading inertias not certified")
    return samples[0]


def certificate(j, refine=False):
    rows, hits = data(j, refine)
    K = len(rows)
    nodes = [n-(1 << j) for n, *_ in rows]
    left, right = (K+1)//2, K//2
    a, b, low, high = [], [], [], []
    for scale, (_, w, d, c1) in zip(multipliers(nodes), rows, strict=True):
        mid = w-d/4
        a.append(scale*mid)
        b.append(scale*inverse(mid))
        low.append(scale*(w-d/8))
        high.append(scale*(inverse(w-d/2)-inverse(c1)/8))
    counts = [sum(inertia(nodes, a, left)), sum(inertia(nodes, b, right))]
    test = [inertia(nodes, low, left), inertia(nodes, high, right)]
    if sum(counts) != len(hits) or bool(hits) != any(map(any, test)):
        raise ArithmeticError("mismatch with direct power checks")
    first = [v.index(1)+1 if any(v) else None for v in test]
    return dict(j=j, B=modulus(j), candidates=K, sizes=[left, right],
                counts=counts, first=first, hits=hits)


def snapshot(refine=False):
    return serialize(certificate(j, refine) for j in CASES)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--refine", action="store_true")
    args = parser.parse_args()
    result = snapshot(args.refine)
    if args.check:
        if result != (DATA/"odd_pencil.jsonl").read_text(encoding="utf-8"):
            raise SystemExit("Odd pencil snapshot differs")
        print("Complementary moment tests verified")
    else:
        print(result, end="")


if __name__ == "__main__":
    main()

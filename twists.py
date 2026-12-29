"""All-frequency determinant twists at rational parameters, computed on a grid."""
import argparse
from collections import Counter
from itertools import combinations
from math import gcd
from cert import Unresolved
from dual_bounds import Ball, LN2, LN10, LOGS, ONE, S, turns
from detband import H, N, P, Q
from study import DATA, serialize
from tangents import directions

BITS = 60
TOL = ONE/10**10
NUMERATORS = tuple(k for k in range(1, 65) if gcd(k, Q) == 1)


def lattice_patch(p, q, L):
    """All j/L, i/L in the support of the shifted windows. j,i are integers."""
    rate = q*LN2-p*LN10
    X = q*ONE/rate
    first = ((X-H*68/1000)*L).floor()+1
    last = ((X-H*66/1000)*L).floor()
    if first > last:
        return [], 0, 0

    def layer(j):
        z = LOGS.ln(j, L)
        return (rate*j-q*L*Ball(z.lo, z.hi))/LN10

    # This layer decreases strictly for j/L < X. Check 0 < z < 2/5.
    low = (layer(last)-(2*q*L)*ONE/(5*N)).floor()+1
    high = layer(first).floor()
    inv = pow(p, -1, q)
    seen = set()
    points = []
    tested = 0
    for h in range(low, high+1):
        for j in range(first+(-inv*h-first) % q, last+1, q):
            tested += 1
            i, rem = divmod(p*j+h, q)
            if rem:
                raise ArithmeticError("wrong line")
            z = (layer(j)-h)*N/(q*L)
            if z.hi < 0 or z.lo > (2*S)//5:
                continue
            # The auxiliary corrections lie within TOL of .09 and .31.
            # The other two strips are the transitions of the positive test.
            for num in (9, 19, 21, 31):
                delta = z-num*ONE/100
                if delta.lo <= TOL.hi and delta.hi >= -TOL.hi:
                    raise Unresolved("grid point near a window boundary or correction")
            if (100*z-19).positive() and (21-100*z).positive():
                t = (j*ONE/L-X)/H
                if not ((t+68*ONE/1000-TOL).positive() and
                        (-t-66*ONE/1000-TOL).positive()):
                    raise Unresolved("grid point near an angular boundary")
                cell = (j % L, i % L)
                if cell in seen:
                    raise ArithmeticError("not a singleton on the grid")
                seen.add(cell)
                points.append([j, i])
    return sorted(points), high-low+1, tested


def counts(points, L):
    # Each unordered pair contributes twice its cosine, but only one diagonal.
    pairs = Counter()
    for pos, (j, i) in enumerate(points):
        pairs.update((j*y-i*x) % L for x, y in points[:pos])
    return pairs


def transform(pairs, diagonal, L, numerator, cache):
    """Cache belongs to the single modulus L."""
    inv = pow(numerator, -1, L)
    total = diagonal*ONE
    for residue, count in pairs.items():
        v = (residue*inv) % L
        v = min(v, L-v)
        if v not in cache:
            cache[v] = turns(v*ONE/L)[0]
        total = total+2*count*cache[v]
    return total/(L*L)


def selected_triple(points, L):
    """Post-selection: maximize the least unsigned symplectic residue."""
    dist = {}
    for i, j in combinations(range(len(points)), 2):
        x, y = points[i]
        a, b = points[j]
        r = (x*b-y*a) % L
        dist[i, j] = min(r, L-r)
    score, ids = max((min(dist[i, j], dist[i, k], dist[j, k]), (i, j, k))
                     for i, j, k in combinations(range(len(points)), 3))
    return score, ids


def profiles():
    cache = {}
    for p, q in directions(LOGS, P, Q):
        points, lines, tested = lattice_patch(p, q, Q)
        pairs = counts(points, Q)
        values = [transform(pairs, len(points), Q, k, cache).packed(BITS)
                  for k in NUMERATORS]
        score, ids = selected_triple(points, Q)
        triple = [points[i] for i in ids]
        value = transform(counts(triple, Q), len(triple), Q, 1, cache)
        origin = sum(j % Q == i % Q == 0 for j, i in points)
        yield dict(p=p, q=q, L=Q, lines=lines, candidates=tested, origin=origin,
                   grid_count=len(points), numerators=NUMERATORS,
                   twists=values, selected_indices=ids, min_residue=score,
                   selected_twist=value.packed(BITS), points=points)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--check", action="store_true")
    modes.add_argument("--write", action="store_true")
    args = parser.parse_args()
    rows = list(profiles())
    path = DATA/"twists.jsonl"
    data = serialize(rows)
    if args.write:
        path.write_text(data, encoding="utf-8", newline="\n")
    elif args.check:
        if path.read_text(encoding="utf-8") != data:
            raise SystemExit("snapshot differs")
    else:
        print(data, end="")
        return
    for r in rows:
        print(r["q"], r["lines"], r["candidates"], r["origin"], r["grid_count"],
              r["twists"][0], r["selected_indices"], r["selected_twist"])


if __name__ == "__main__":
    main()

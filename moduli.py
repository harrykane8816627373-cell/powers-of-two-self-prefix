"""Compare residue classes and complete signed twists across four grids."""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import gcd
from cert import Unresolved
from dual_bounds import Ball, LN2, LN10, LOGS, ONE, ZERO, turns
from detband import H, N, P, Q
from study import DATA, serialize
from tangents import directions
from twists import counts, lattice_patch, transform

BITS = 60
MODULI = (65536, Q, Q+1, 81920)
NUMS = (1, 3)
TRIPLE_NUMS = (3, 9)
LAGS = ((0, 0), (1, 0), (-3, 1), (30, 1), (0, 120))


def wedge(v, w):
    return v[0]*w[1]-v[1]*w[0]


def select(points, L, multiplicities):
    """Post-selection for a counterexample with a common smooth test."""
    indices = [i for i, (j, _) in enumerate(points)
               if multiplicities[Fraction(j, L)] == 1]
    distances = {}
    inverses = [pow(a, -1, L) for a in TRIPLE_NUMS]
    for i, j in combinations(indices, 2):
        b = wedge(points[i], points[j])
        distances[i, j] = min(min(b*u % L, -b*u % L) for u in inverses)
    return max((min(distances[i, j], distances[i, k], distances[j, k]), (i, j, k))
               for i, j, k in combinations(indices, 3))


def broad(j, i, L, X):
    """One lifted point with U=1. Reject any possible window ambiguity."""
    t = (j*ONE/L-X)/H
    # Also verify the lift is close enough for uniqueness, even at weight 0.
    if not ((1000*t+95).positive() and (-1000*t-35).positive()):
        raise Unresolved("angular displacement")
    log = LOGS.ln(j, L)
    z = (j*LN2-i*LN10-L*Ball(log.lo, log.hi))*N/(L*LN10)
    if not ((z+12).positive() and (12-z).positive()):
        raise Unresolved("vertical displacement")
    if (-5-z).positive() or (z-7).positive():
        return 0
    if ((1000*t+75).positive() and (-1000*t-60).positive()
            and (4-z).positive() and (z+4).positive()):
        return 1
    raise Unresolved("in a transition or moment correction")


def packet(points, p, q, L, n, E):
    """Use all first-window cells. Match second-window cells by v-w=a*lag."""
    A = pow(p, -1, q)
    B = (A*p-1)//q
    lag = (n*q+E*A, n*p+E*B)
    X = q*ONE/(q*LN2-p*LN10)
    out = []
    for a in NUMS:
        inv = pow(a, -1, L)
        real, imag, kept = ZERO, ZERO, 0
        for v in points:
            w = (v[0]-a*lag[0], v[1]-a*lag[1])
            b = inv*wedge(v, w) % L
            if b != -wedge(v, lag) % L:
                raise ArithmeticError("determinant sign")
            if broad(*w, L, X):
                kept += 1
                cs, sn = turns(b*ONE/L)
                real, imag = real+cs, imag+sn
        out.append([kept, (real/(L*L)).packed(BITS), (imag/(L*L)).packed(BITS)])
    return dict(n=n, E=E, lag=lag, values=out)


def profiles():
    for p, q in directions(LOGS, P, Q):
        grids = {L: lattice_patch(p, q, L) for L in MODULI}
        multiplicities = Counter(Fraction(j, L) for L, (pts, _, _) in grids.items()
                                 for j, _ in pts)
        if 24*q >= N//2:
            raise ArithmeticError("uniqueness bound")
        for L, (pts, lines, candidates) in grids.items():
            if any(gcd(a, L) != 1 for a in NUMS+TRIPLE_NUMS):
                raise ValueError("non-unit")
            score, ids = select(pts, L, multiplicities)
            if 3*score <= L:
                raise ArithmeticError("a cosine bound was lost")
            triple = [pts[i] for i in ids]
            pairs = counts(triple, L)
            twists = [transform(pairs, 3, L, a, {}).packed(BITS) for a in TRIPLE_NUMS]
            packets = [packet(pts, p, q, L, n, E) for n, E in LAGS]
            yield dict(p=p, q=q, L=L, lines=lines, candidates=candidates,
                       grid_count=len(pts), origin=sum(j % L == i % L == 0 for j, i in pts),
                       numerators=NUMS, packets=packets, selected_numerators=TRIPLE_NUMS,
                       selected_indices=ids,
                       selected_points=triple, min_residue=score, selected_twists=twists)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--write", action="store_true")
    modes.add_argument("--check", action="store_true")
    args = parser.parse_args()
    rows = list(profiles())
    data = serialize(rows)
    path = DATA/"moduli.jsonl"
    if args.write:
        path.write_text(data, encoding="utf-8", newline="\n")
    elif args.check:
        if path.read_text(encoding="utf-8") != data:
            raise SystemExit("snapshot differs")
    else:
        print(data, end="")
        return
    for row in rows:
        print(row["q"], row["L"], row["grid_count"], row["min_residue"],
              row["selected_twists"], row["packets"][-1]["values"])


if __name__ == "__main__":
    main()

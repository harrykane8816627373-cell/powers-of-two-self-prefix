"""Check integer two-step paths, including primitive differences and residue tests."""
import argparse
from math import gcd, isqrt

from blocks import Finder, scan, slope
from cert import I
from grid_overlap import width
from study import DATA, serialize


def wide_table(n, refine=False):
    """Return P,Q,B and integer records for -B <= t < B on an entire layer."""
    if n < 16:
        raise ValueError("layer too small")
    N = 1 << n
    finder = Finder(2*N, 96 if refine else 0)
    logs = finder.l
    P, Q = slope(logs.two.lo, logs.ten.hi, isqrt(N))
    B = 4*(width(N, P, Q, logs)//4)
    inv = pow(P, -1, Q)
    L = logs.two*Q - logs.ten*P

    def log(x):
        low, err = finder.log_bounds(x)
        return I(low, low+err)

    rows = []
    for a in range(N, 2*N, Q):
        b = min(a+Q, 2*N)-1
        low = (I(min(L.lo*a, L.lo*b), min(L.hi*a, L.hi*b))
               - log(b+B)*Q).floor_ratio(logs.ten)
        high = (I(max(L.lo*a, L.lo*b), max(L.hi*a, L.hi*b))
                - log(a-B)*Q).floor_ratio(logs.ten)
        for h in range(low+1, high+1):
            k = a+(-inv*h-a) % Q
            if k > b:
                continue
            m = (P*k+h)//Q
            tlog = logs.two*k - logs.ten*m

            def above(t):
                return (tlog - log(k+t)).positive()

            if above(-B) and not above(B):
                # Membership of the two central and the two outer windows.
                rows.append((k, m, not above(1), above(0),
                             above(-3*B//4) and not above(-B//2),
                             above(B//2) and not above(3*B//4)))
    rows.sort()
    if len({r[0] for r in rows}) != len(rows):
        raise ArithmeticError("multiple shifts in one column")
    return P, Q, B, rows


def differences(k, m, endpoints, start, N, L):
    sign = 1 if 2*k < 3*N else -1
    return [(a-k, b-m) for a, b in endpoints
            if start*L <= sign*(a-k) < (start+1)*L]


def layer(n, refine=False):
    if n < 20:
        raise ValueError("the two outer windows need room")
    N, L = 1 << n, 1 << (17*n//20)
    P, Q, B, rows = wide_table(n, refine)
    far = [(r[0], r[1]) for r in rows if r[4]]
    near = [(r[0], r[1]) for r in rows if r[5]]
    counts = [0, 0]
    joined = []
    for k, m, left, right, _, _ in rows:
        f = differences(k, m, far, 3, N, L) if right else []
        g = differences(k, m, near, 1, N, L) if left else []
        prim_f = [u for u in f if gcd(*u) == 1]
        prim_g = [v for v in g if gcd(*v) == 1]
        counts[0] += len(prim_f)
        counts[1] += len(prim_g)
        if left and right:
            dets = [a*d-b*c for a, b in prim_f for c, d in prim_g]
            if any(t*(1 if 2*k < 3*N else -1) >= 0 for t in dets):
                raise ArithmeticError("wrong determinant sign")
            joined.append(dict(k=k, m=m, all_edges=[len(f), len(g)],
                               primitive=[len(prim_f), len(prim_g)],
                               det_mod_5=sorted({t % 5 for t in dets})))
    direct = scan(2*N-1, N, extra=96 if refine else 0)
    actual = [(r["k"]+i*r["q"], r["m"]+i*r["p"])
              for r in direct["runs"] for i in range(r["count"])]
    if actual != [(r["k"], r["m"]) for r in joined]:
        raise ArithmeticError("direct scan disagrees")
    return dict(n=n, P=P, Q=Q, B=B, L=L, wide=len(rows),
                primitive_edges=counts, centers=joined)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refine", action="store_true")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    data = serialize(layer(n, args.refine) for n in (20, 30, 31))
    if args.check:
        if data != (DATA/"primitive_links.jsonl").read_text(encoding="utf-8"):
            raise SystemExit("primitive link snapshot differs")
        print("Integer paths and central hits verified on three layers")
    else:
        print(data, end="")


if __name__ == "__main__":
    main()

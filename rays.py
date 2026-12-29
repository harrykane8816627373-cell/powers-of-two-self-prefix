"""Enclose the full real leading kernel on a fixed slice of primitive rays."""
import argparse
from math import gcd
from blocks import cube_root
from cert import Unresolved
from dual_bounds import Ball, LOGS, LN2, LN10, ONE, PI, S, ZERO, log_ratio, turns
from study import DATA, serialize
from tangents import directions

P, Q = 21306, 70777
N = Q**2
E = 32
G = 128
BITS = 36
RADIUS_DEN = 10**8


def ray_kernel(tau, sigma, cutoff=G):
    """Eight uniform convolutions and an arbitrary tiny even smooth mollifier."""
    if tau.lo <= 0 or cutoff < 1:
        raise ValueError("positive frequency and cutoff required")
    total = ZERO
    for g in range(1, cutoff+1):
        freq = tau*g
        cos, _ = turns((sigma-tau/5)*g+ONE/8)
        _, sin = turns(freq/50)
        envelope = (sin/(PI*freq/25))**8
        # The mollifier has mass 1, is nonnegative and supported on [-r,r].
        error = 2*(PI*freq/RADIUS_DEN)**2
        term = 2*cos*envelope*Ball(S-error.hi, S)/(ONE*g).sqrt()
        total = total+term
        if g == 1:
            first = term
    tail = 4*(25*ONE/(PI*tau))**8/15/(cutoff**7)/(ONE*cutoff).sqrt()
    return first, total+Ball(-tail.hi, tail.hi), tail


def profile(p, q, n, cutoff=G):
    if gcd(n, E) != 1:
        raise ValueError("nonprimitive ray")
    A = pow(p, -1, q)
    B = (A*p-1)//q
    a, b = n*q+E*A, n*p+E*B
    if a*p-b*q != E or gcd(a, b) != 1:
        raise ArithmeticError("determinant or primitive check failed")
    L = LN2*a-LN10*b
    X = q*ONE/(LN2*q-LN10*p)
    star = a*ONE/L
    h = cube_root(N*N*S**3)
    H = Ball(h, h+1)
    t = (star-X)/H
    omega = E*H/a
    if not ((100*t+9).positive() and (-4-100*t).positive()
            and (1000*omega-15).positive() and (46-1000*omega).positive()):
        raise ArithmeticError("ray outside the left patch")
    tau = a*ONE/N
    sigma = a*(1-log_ratio(a, L))/LN10
    first, full, tail = ray_kernel(tau, sigma, cutoff)
    if first.lo <= 0 <= first.hi or full.lo <= 0 <= full.hi:
        raise Unresolved("kernel sign not resolved")
    return dict(p=p, q=q, n=n, E=E, a=a, b=b, t=t.packed(BITS),
                frac_sigma=(sigma-sigma.floor()).packed(BITS),
                first=first.packed(BITS), full=full.packed(BITS),
                tail_upper=tail.packed(BITS)[1])


def profiles(cutoff=G):
    for p, q in directions(LOGS, P, Q):
        for n in range(760, 856):
            if gcd(n, E) == 1:
                yield profile(p, q, n, cutoff)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--write", action="store_true")
    group.add_argument("--check", action="store_true")
    group.add_argument("--refine", action="store_true")
    args = parser.parse_args()
    path = DATA/"rays.jsonl"
    rows = list(profiles())
    data = serialize(rows)
    if args.write:
        path.write_text(data, encoding="utf-8", newline="\n")
    elif args.check or args.refine:
        if path.read_text(encoding="utf-8") != data:
            raise SystemExit("snapshot differs")
        if args.refine:
            fresh = list(profiles(2*G))
            if len(rows) != len(fresh):
                raise ArithmeticError("direction count changed")
            for x, y in zip(rows, fresh):
                if (x["a"], x["b"]) != (y["a"], y["b"]):
                    raise ArithmeticError("direction changed")
                lo, hi = x["full"]
                u, v = y["full"]
                if not (lo <= u <= v <= hi and u*v > 0):
                    raise ArithmeticError("refined enclosure not nested")
    else:
        print(data, end="")
        return
    for sign in (1, -1):
        selected = [r for r in rows if r["first"][0]*sign > 0]
        positive = sum(r["full"][0] > 0 for r in selected)
        print(f"first {sign:+d}  full positive {positive}  negative {len(selected)-positive}")
    print(f"{len(rows)} rays, maximum tail in 2^-{BITS} units: "
          f"{max(r['tail_upper'] for r in rows)}")


if __name__ == "__main__":
    main()

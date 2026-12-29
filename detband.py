"""Certified phase differences for pairs near the determinant transition."""
import argparse
from math import gcd
from blocks import cube_root
from cert import Unresolved
from dual_bounds import Ball, LN2, LN10, LOGS, ONE, S, log_ratio, turns
from rays import P, Q, N
from study import DATA, serialize
from tangents import directions

BITS = 36
ROOT = cube_root(N*N*S**3)
H = Ball(ROOT, ROOT+1)


def phase(d, r):
    """Return stationary location and phase in turns, without the 1/8 term."""
    if d < 0:
        x, z = phase(-d, -r)
        return x, -z
    L = LN2*d-LN10*r
    return ONE*d/L, d*(1-log_ratio(d, L))/LN10


def slice_point(p, q, X, n, E):
    A = pow(p, -1, q)
    B = (A*p-1)//q
    d, r = n*q+E*A, n*p+E*B
    if (d*p-r*q != E or gcd(d, r) != 1 or d <= 0):
        raise ArithmeticError("expected a positive primitive frequency")
    star, z = phase(d, r)
    t = (star-X)/H
    if not ((100*t+9).positive() and (-4-100*t).positive()):
        raise ArithmeticError("frequency outside the left patch")
    return d, r, t, z


def log_shift(k, d, e):
    """Exact nonlinear phase for Fourier parameter 1 and determinant scale Q."""
    def ln(a, b):
        v = LOGS.ln(a, b)
        return Ball(v.lo, v.hi)

    M = k*Q
    if max(abs(d), abs(e))*100 >= M:
        raise ValueError("offset too large")
    exact = (e*ln(M-d, M)-d*ln(M-e, M))/LN10
    cubic = (-d*e*(d-e)*ONE)/(2*N*k*k)/LN10
    radius = 2*(abs(d)+abs(e))*ONE/M
    bound = Ball(max(abs(cubic.lo), abs(cubic.hi)))*radius
    if max(abs((exact-cubic).lo), abs((exact-cubic).hi)) >= bound.lo:
        raise Unresolved("nonlinear remainder not certified")
    return exact, cubic


def profiles():
    for p, q in directions(LOGS, P, Q):
        X, _ = phase(q, p)
        k = (X-H*65/1000).floor()
        # j is positive, k' is negative. Store both signed vectors.
        for n in range(2251, 2267, 2):
            if gcd(n, 48) != 1:
                continue
            d, r, t, z = slice_point(p, q, X, n, 48)
            for m in range(2361, 2377, 2):
                if gcd(m, 88) != 1:
                    continue
                a, b, t2, z2 = slice_point(p, q, X, m, 88)
                det = a*r-d*b
                if not Q <= abs(det) < 3*Q:
                    raise ArithmeticError("determinant outside the sample band")
                star, linear = phase(d+a, r+b)
                tl = (star-X)/H
                if not ((100*tl+9).positive() and (-4-100*tl).positive()):
                    raise ArithmeticError("lag outside patch")
                # For the nonnegative window in rays.py. Both stationary
                # signs and the Fourier transform of the translate matter.
                shift = ONE/4-(d+a)*ONE/(5*N)
                actual, _ = turns(z+z2+shift)
                approx, _ = turns(linear+shift)
                flip = actual.positive() != approx.positive()
                exact, cubic = log_shift(k, d, -a)
                yield dict(p=p, q=q, n=n, m=m, j=[d, r], other=[-a, -b],
                           determinant=det, t_j=t.packed(BITS), t_k=t2.packed(BITS),
                           t_lag=tl.packed(BITS), residual=(z+z2-linear).packed(BITS),
                           cos_pair=actual.packed(BITS), cos_lag=approx.packed(BITS),
                           flip=flip, center=k, log_shift=exact.packed(BITS),
                           cubic=cubic.packed(BITS))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--check", action="store_true")
    modes.add_argument("--write", action="store_true")
    args = parser.parse_args()
    rows = list(profiles())
    data = serialize(rows)
    path = DATA/"detband.jsonl"
    if args.write:
        path.write_text(data, encoding="utf-8", newline="\n")
    elif args.check:
        if path.read_text(encoding="utf-8") != data:
            raise SystemExit("snapshot differs")
    else:
        print(data, end="")
        return
    print(f"{len(rows)} pairs, {sum(r['flip'] for r in rows)} sign changes")


if __name__ == "__main__":
    main()

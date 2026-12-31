"""Certify determinant-one multiplicities around known hits, using integers only."""
import argparse

from cert import I, Logs, Unresolved, power_floor
from study import DATA, serialize

EXAMPLES = ((10, 1542, 461), (16, 77075, 23197), (16, 113939, 34294),
            (20, 1122772, 337982), (31, 2455891300, 739296938),
            (31, 2830138178, 851956474))


def neighbor(q, p):
    other = q+pow(-p, -1, q)
    return other, (p*other+1)//q


def divide(a, d, scale):
    """Enclose scale*a/d with a positive denominator."""
    if d.lo <= 0:
        raise Unresolved("slope not positive")
    lower = a.lo*scale//(d.hi if a.lo >= 0 else d.lo)
    upper = -((-a.hi*scale)//(d.lo if a.hi >= 0 else d.hi))
    return I(lower, upper)


def magnitude(a):
    return I(0 if a.lo <= 0 <= a.hi else min(abs(a.lo), abs(a.hi)),
             max(abs(a.lo), abs(a.hi)))


def run(j, n, m, refine=False):
    N = 1 << j
    if j < 10 or not N <= n < 2*N or power_floor(n, m) != n:
        raise ValueError("need an actual hit in the specified layer")
    logs = Logs((26 if refine else 20)*j+128)
    S, q = logs.S, N**6
    U = 1 << (10*j)
    a = power_floor(n+10*j, m, 12*j+60)
    if (a+1-(n+1)*U)*N**3 >= -(10**6)*U:
        raise Unresolved("insufficient upper margin")
    # q*(ln 2 - 1/(n+t))/ln 10, using the true decimal mantissa.
    inv = divide(I(U, U), I(a, a+1), S)
    mid = ((logs.two-inv)*q).floor_ratio(logs.ten)
    mid -= 1-mid % 2

    def slope(p, den):
        d = logs.two*den-logs.ten*p
        return I(d.lo//den, -(-d.hi//den))

    def log_slope(d):
        return I(logs.ln(d.lo, S).lo, logs.ln(d.hi, S).hi)

    def derivative_test(p):
        d = slope(p, q)
        z = magnitude(log_slope(d)+logs.two*n-logs.ten*m)
        gap = I(d.lo**2-z.hi*logs.ten.hi, d.hi**2-z.lo*logs.ten.lo)
        return gap.positive()

    def minimum(p, den):
        d = slope(p, den)
        label = den*m-p*n
        num = (I(S, S)+log_slope(d))*den-logs.ten*label
        return divide(num, d*den, S)

    def secant(p):
        den, other = neighbor(q, p)
        delta = magnitude(minimum(p, q)-minimum(other, den))
        return (I(S, S)-delta*(q*den)).positive()

    # The angular constraint and the derivative test imply |p-mid| <= 11*N**3.
    span = 16*N**3
    dl, dr = slope(mid-span, q), slope(mid+span, q)
    if not (4*N*dr.lo > S and N*dl.hi < 4*S):
        raise Unresolved("angular bracket too wide")
    for p in (mid-span, mid+span):
        d = slope(p, q)
        z = log_slope(d)+logs.two*n-logs.ten*m
        if magnitude(z).hi*2 >= S or minimum(p, q).lo <= 0:
            raise Unresolved("derivative monotonicity or lower margin unclear")
    # Y has its maximum t between the endpoints. Bound x=1/d-Y on the bracket.
    y_lower = min(minimum(mid-span, q).lo, minimum(mid+span, q).lo)
    t_upper = -(-(a+1-n*U)*S//U)
    if (4*(divide(I(S, S), dl, S).lo-t_upper) < (4*N-1)*S
            or 4*(divide(I(S, S), dr, S).hi-y_lower) > (8*N-3)*S):
        raise Unresolved("horizontal window not certified")
    if not derivative_test(mid):
        raise Unresolved("missing center")

    def last_inside(direction):
        start, stop = 0, span//2
        if derivative_test(mid+direction*span):
            raise Unresolved("missing outside point")
        while stop-start > 1:
            t = (start+stop)//2
            if derivative_test(mid+direction*2*t):
                start = t
            else:
                stop = t
        return mid+direction*2*start

    low, high = last_inside(-1), last_inside(1)
    # The secant samples between p and p+1/q'. Only two odd cells can change.
    first = low-2 if secant(low-2) else low
    last = high if secant(high) else high-2
    if not (first < last and secant(first) and secant(last)
            and not secant(first-2) and not secant(last+2)):
        raise ArithmeticError("unexpected secant boundary")
    count = (last-first)//2+1
    # Floor of the predicted leading multiplicity c**2*N**6/(n+t)**3.
    lead = I(q*U**3*S**2, q*U**3*S**2).floor_ratio(
        I(a**3*logs.ten.lo**2, (a+1)**3*logs.ten.hi**2))
    return dict(j=j, n=n, m=m, first=first, last=last, count=count,
                lead_floor=lead, changes=[low-first, high-last])


def snapshot(refine=False):
    return serialize(run(*row, refine=refine) for row in EXAMPLES)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--refine", action="store_true")
    args = parser.parse_args()
    result = snapshot(args.refine)
    if args.check:
        if result != (DATA/"coded_pairs.jsonl").read_text(encoding="utf-8"):
            raise SystemExit("Direction pair snapshot differs")
        print("Multiplicity intervals verified")
    else:
        print(result, end="")


if __name__ == "__main__":
    main()

"""Certify both sides of the singleton window on selected tangent patches."""
import argparse
from math import gcd
from blocks import Finder, cube_root
from cert import I, Logs, Scale, power_floor
from isolation import original_block
from study import DATA, serialize

DEFAULT = (7, 8, 9, 10, 11)
UNIT = 1 << 40


def magnitude(v):
    return v if v.positive() else v*(-1)


def inside(value, factor, N, denominator):
    """Check factor * abs(value)/denominator < N**(2/3) by cubing."""
    a = magnitude(value)*factor
    return (I(denominator.lo**3, denominator.hi**3)*(N*N)
            - I(a.lo**3, a.hi**3)).positive()


def directions(l, P, Q):
    """All reduced p/q with 1.04 < q/H < 1.12 and 1.005 < X/N < 1.04."""
    N = Q*Q
    # For lower convergents 0 < Q(Q alpha - P) < 1.
    err = (l.two*Q-l.ten*P)*Q
    if not err.positive() or not (l.ten-err).positive():
        raise ValueError("expected a lower convergent")
    qmin = cube_root(26**3*N*N//25**3)+1
    qmax = cube_root((28**3*N*N-1)//25**3)
    # j Q/q = Q(Q alpha - P) - c/(X/N). Round the endpoints out.
    unit = I(l.S, l.S)
    left = ((err*201-unit*200)*UNIT).floor_ratio(l.ten*201)
    right = ((err*26-unit*25)*UNIT).floor_ratio(l.ten*26)+1
    jmin = min(qmin*left, qmax*left)//(Q*UNIT)
    jmax = max(qmin*right, qmax*right)//(Q*UNIT)
    inv = pow(P, -1, Q)
    for j in range(jmin, jmax+1):
        for q in range(qmin+(-j*inv-qmin) % Q, qmax+1, Q):
            p = (j+P*q)//Q
            low = q*l.two.lo-p*l.ten.hi
            if 201*N*low >= 200*q*l.S:
                continue
            high = q*l.two.hi-p*l.ten.lo
            if 26*N*high <= 25*q*l.S or gcd(p, q) != 1:
                continue
            L, one = I(low, high), unit*q
            if (one*200-L*(201*N)).positive() and (L*(26*N)-one*25).positive():
                yield p, q


def candidate(s, N):
    """Test the unique possible residue near the tangent. No float rounding."""
    # Scale.h0 is ceil(sigma + 1/2). Subtract one for the nearest layer.
    h = s.h0()-1
    a = s.x-s.q//2
    k = a+(-s.inv*h-a) % s.q
    l = s.l
    off = s.L*k-I(s.q*l.S, s.q*l.S)
    if not inside(off, 10, N, s.L):
        return None
    m, rem = divmod(s.p*k+h, s.q)
    if rem:
        raise ArithmeticError("wrong residue")
    diff = l.two*k-l.ten*m-l.ln(k)
    v = magnitude(diff)*100
    # 100 H |f(k)-m| < 1 with H^3=N^2.
    if not (I(l.ten.lo**3, l.ten.hi**3)-I(v.lo**3, v.hi**3)*(N*N)).positive():
        return None
    return k, m, h, diff


def profile(index, P, Q, bits=224):
    l = Logs(bits)
    N = Q*Q
    f = Finder(2*N)
    # Enlarge the presieve only. J0 and J1 still use the true phase zero.
    H = cube_root(N*N)
    pad = f.l.ten.hi//(100*H)+1
    rows = []
    count = 0
    seen = set()
    for p, q in directions(l, P, Q):
        count += 1
        point = candidate(Scale(l, p, q), N)
        if point is None:
            continue
        k, m, h, diff = point
        a, b = original_block(k)
        line = f.select(a, b, pad=pad)
        if (a in seen or line is None or line.q <= b+1-a or
                line.n != 1 or k != line.first or line.q*m-line.p*k != line.h):
            raise ArithmeticError("original block did not give a unique candidate")
        seen.add(a)
        J0, J1 = (f.interval(line, e) for e in (0, 1))
        gap = power_floor(k, m, 180)-k
        if any(J != ((0, 0) if gap < e else None) for e, J in enumerate((J0, J1))):
            raise ArithmeticError("power and interval tests disagree")
        pos = (diff*UNIT).floor_ratio(l.ln(k+1, k))
        rows.append(dict(k=k, m=m, p=p, q=q, h=h, a=a, b=b, q0=line.q,
                         J0=J0, J1=J1, floor_gap=gap, position_lo_40=pos))
    rows.sort(key=lambda r: r["k"])
    return dict(index=index, P=P, Q=Q, directions=count, below=sum(
        r["floor_gap"] < 0 for r in rows), hits=sum(
        r["floor_gap"] == 0 for r in rows), above=sum(
        r["floor_gap"] > 0 for r in rows), points=rows)


def profiles(indices=DEFAULT, bits=224):
    for i, (P, Q) in enumerate(Logs(bits).lowers(max(indices)), 1):
        if i in indices:
            yield profile(i, P, Q, bits)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--index", type=int, choices=range(4, 13))
    parser.add_argument("--bits", type=int, default=224)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--check", action="store_true")
    group.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.index and (args.check or args.write):
        parser.error("single-scale runs only write to stdout")
    result = list(profiles((args.index,) if args.index else DEFAULT, args.bits))
    data = serialize(result)
    path = DATA/"tangents.jsonl"
    if args.write:
        path.write_text(data, encoding="utf-8", newline="\n")
    elif args.check:
        if path.read_text(encoding="utf-8") != data:
            raise SystemExit("snapshot differs")
    else:
        print(data, end="")
        return
    for r in result:
        print(*(r[k] for k in ("Q", "directions", "below", "hits", "above")))


if __name__ == "__main__":
    main()

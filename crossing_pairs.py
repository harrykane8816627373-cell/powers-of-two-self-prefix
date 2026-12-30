"""Certify nearby crossings of distinct primitive rays in the two original bands."""
import argparse
from fractions import Fraction as F
from math import isqrt

from cert import Logs, Unresolved
from energy_lower import enclose, unique_floor
from study import DATA, serialize

LAYERS = (320, 336, 352, 368, 384)
# Values of D*(t_partner-t_anchor). For 7/5 < u < 8/5 the two cosines
# in each box have opposite signs, even before replacing sums by integrals.
BOXES = {"negative": (F(9, 100), F(11, 100)),
         "positive": (F(28, 100), F(37, 100))}
SCALE = 1 << 60


def midpoint(logs, q, p):
    """Enclose sigma(1/2) and the global range of -sigma'(t), 0 <= t <= 1."""
    bits = logs.S.bit_length()-1
    ten_lo, ten_hi = enclose(logs.ten, bits)
    rate_lo, rate_hi = enclose(logs.two*q-logs.ten*p, bits)
    if rate_lo <= 0:
        raise Unresolved("not a lower rational slope")
    lo, hi = q/rate_hi, q/rate_lo
    if lo <= 1:
        raise Unresolved("small stationary point")

    def root_floor(x):
        # At t=1/2, twice the physical root equals X-1+sqrt(X^2+1).
        return isqrt(((x*x+1)*logs.S**2)//1)

    x = F(((lo-1)*logs.S//1+root_floor(lo))//2, logs.S)
    y = F((root_floor(hi)+2-((1-hi)*logs.S//1))//2, logs.S)

    def log_product(v):
        a = v*(v+1)
        return enclose(logs.ln(a.numerator, a.denominator), bits)

    a = x*rate_lo-q*log_product(y)[1]/2
    b = y*rate_hi-q*log_product(x)[0]/2
    endpoints = [s/t for s in (a,b) for t in (ten_lo,ten_hi)]
    # X-1 <= physical root <= X, 1/(x+1) < log(1+1/x) < 1/x.
    speed = q/(ten_hi*(hi+1)), q/(ten_lo*(lo-1))
    return (min(endpoints), max(endpoints)), speed, (lo-1, hi)


def direction(logs, n, kind):
    """Nearest odd numerator for a prescribed central v."""
    if kind not in ("band", "tail"):
        raise ValueError("unknown frequency range")
    q, v = (n**3//2, F(1153,1003)) if kind == "band" else (8*n**3, F(1001,997))
    bits = logs.S.bit_length()-1
    a,b = enclose(logs.two, bits)
    c,d = enclose(logs.ten, bits)
    m = unique_floor((q*a-q/(n*v))/(2*d), (q*b-q/(n*v))/(2*c))
    return q, 2*m+1


def crossings(logs, n, q, p, kind, count):
    """Return m and an interval for D*(t_m - 1/2), starting just to the right."""
    D = n*n//8
    (a,b), (lo,hi), (x,y) = midpoint(logs, q, p)
    if not (9*n < 10*x <= 10*y < 12*n):
        raise Unresolved("outside the positive V interval")
    if kind == "band" and not (149*D < 100*lo <= 100*hi < 153*D):
        raise Unresolved("outside the first band")
    if kind == "tail" and lo <= 4*D:
        raise Unresolved("possibly resonant")
    first = unique_floor(a,b)
    for m in range(first, first-count, -1):
        if not (0 < a-m <= b-m < lo/8):
            raise Unresolved("crossing not certified inside (1/2,5/8)")
        yield m, (a-m)*D/hi, (b-m)*D/lo


def profile(j, kind, bits):
    if j < 320 or bits < 80:
        raise ValueError("use j >= 320 and at least 80 guard bits")
    logs = Logs(4*j+bits)
    n = 1 << j
    q, p = direction(logs, n, kind)
    m, left, right = next(crossings(logs,n,q,p,kind,1))
    partners = {}
    for k in range(1,257):
        for h, a, b in crossings(logs,n,q,p+2*k,kind,2 if kind=="band" else 32):
            lo, hi = (a-right)*SCALE//1, -((left-b)*SCALE//1)
            for label, (start,stop) in BOXES.items():
                if label not in partners and start*SCALE < lo <= hi < stop*SCALE:
                    partners[label] = dict(step=k, level=h, gap60=[lo,hi])
        if len(partners) == len(BOXES):
            return dict(j=j, kind=kind, q=q, p=p, level=m,
                        **{key: partners[key] for key in BOXES})
    raise Unresolved("search exhausted, no conclusion about other directions")


def profiles(bits):
    for j in LAYERS:
        for kind in ("band", "tail"):
            yield profile(j, kind, bits)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bits", type=int, default=160, help="guard bits beyond 4*j")
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--check", action="store_true")
    modes.add_argument("--write", action="store_true")
    args = parser.parse_args()
    rows = list(profiles(args.bits))
    path = DATA/"crossing_pairs.jsonl"
    data = serialize(rows)
    if args.check and data != path.read_text(encoding="utf-8"):
        raise SystemExit("snapshot differs")
    if args.write:
        path.write_text(data, encoding="utf-8", newline="\n")
    for row in rows:
        print(row["j"], row["kind"], [(row[key]["step"],row[key]["gap60"]) for key in BOXES])


if __name__ == "__main__":
    main()

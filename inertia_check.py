"""Exact finite checks for the signed trigonometric matrix at four scales."""
import argparse
from math import comb, isqrt

from blocks import cube_root, scan
from cert import Logs
from study import DATA, serialize


def central(n, j):
    """Adjacent coefficients of (1 + ... + z^(n-1))^(2j), by inclusion-exclusion."""
    k = j*(n-1)
    a = b = 0
    for r in range(k//n+1):
        m = k-r*n
        u = comb(2*j, r)*comb(m+2*j-1, 2*j-1)
        v = u*m//(m+2*j-1)
        sign = 1-2*(r % 2)
        a += sign*u
        b += sign*v
    return a, b


def slot(n, k):
    return ((k-n)//(cube_root(n*n)//10), isqrt(100*k*k//n) % 160)


def check_layer(e):
    """Certify a subspace above the threshold, and the matching upper bound."""
    n = 1 << e
    if n < 1024:
        raise ValueError("small layer")
    logs = Logs(256)
    ln = logs.two*e
    j = ln.lo**3//logs.S**3+1
    if ln.hi**3 >= j*logs.S**3 or ln.lo**3 <= (j-1)*logs.S**3:
        raise ArithmeticError("ambiguous J")
    a, b = central(n, j)
    if not (0 < b < a and 25*n*n*(a-b) < 4*a):
        raise ArithmeticError("insufficient first Fourier coefficient")
    # (4/5)^j / (40000*n^2) - 4*n*16^-j > 2^-j
    if 64**j <= 40000*n*n*5**j*(8**j+4*n):
        raise ArithmeticError("insufficient spectral gap")

    row = scan(2*n-1, n)
    hits = [(r["k"]+i*r["q"], r["m"]+i*r["p"])
            for r in row["runs"] for i in range(r["count"])]
    used = set()
    checked = 0
    width = cube_root(n*n)//10
    for k, m in hits:
        label = slot(n, k)
        if label in used:
            raise ArithmeticError("two hits in one slot")
        used.add(label)
        residual = (logs.two*k-logs.ln(k)-logs.ten*m)*100
        ell = logs.ln(k+1, k)
        if not ell.hi < residual.lo <= residual.hi < 99*ell.lo:
            raise ArithmeticError("hit too close for this finite test")
        lo = n+width*label[0]
        for t in range(lo, min(2*n, lo+width)):
            if t == k or slot(n, t) != label:
                continue
            f = logs.two*t-logs.ln(t)
            d = (f*2+logs.ten).floor_ratio(logs.ten*2)
            rem = f-logs.ten*d
            if not (n*rem.lo > 4*logs.ten.hi or n*rem.hi < -4*logs.ten.hi):
                raise ArithmeticError("a second nearby label in the tested slot")
            checked += 1
    return dict(N=n, J=j, degree=j*(n-1)+1, first_ratio_loss_scaled_ceiling=
                ((a-b)*n*n*10**6+a-1)//a, other_terms_checked=checked,
                exponents=[k for k, _ in hits], eigenvalues_above=len(used))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true")
    opts = ap.parse_args()
    data = serialize(check_layer(e) for e in (10, 11, 16, 20))
    if opts.check:
        if data != (DATA/"inertia.jsonl").read_text(encoding="utf-8"):
            raise SystemExit("inertia snapshot mismatch")
        print("four inertia certificates OK")
    else:
        print(data, end="")


if __name__ == "__main__":
    main()

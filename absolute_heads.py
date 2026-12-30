"""Bound the phase-zero residual matrix using truncated decimal powers."""
import argparse
from fractions import Fraction as F
import json

from cert import Logs, Unresolved, power_floor
from dual_bounds import Ball, ONE, S
from residual_bands import matrix, reconstruct
from residual_labels import certificate as label_certificate
from study import DATA, serialize


def head_places(j):
    # 10**(2*places) >= j**2 * N**3
    return (len(str(j*j << (3*j)))+1)//2


def ball(a, b):
    return Ball((a*S)//1, -((-b*S)//1))


def ratio(numerator, denominator):
    if denominator.lo <= 0:
        raise Unresolved("nonpositive denominator")
    values = [F(a, b) for a in (numerator.lo, numerator.hi)
              for b in (denominator.lo, denominator.hi)]
    return ball(min(values), max(values))


def enclose(logs, j, n, l, m, p, extra=0):
    """Use two digit intervals and analytic curvature inequalities, no x_d."""
    N = 1 << j
    d = l-n
    places = head_places(j)+extra
    T = 10**places
    keep = 2*(places+len(str(l)))+32
    left = power_floor(n, m-places, keep)
    right = power_floor(l, m+p-places, keep)
    gap = right-left
    if gap <= 1:
        raise Unresolved("overlapping digit intervals")
    # t is increasing in the left mantissa and decreasing in the right.
    t = ball(F(d*left, gap+1)-n, F(d*(left+1), gap-1)-n)
    if t.lo <= 0 or t.hi >= S:
        raise Unresolved("cannot certify the floor of x")
    z0 = Ball(ratio(logs.ln(gap-1, d*T)*N, logs.ten).lo,
              ratio(logs.ln(gap+1, d*T)*N, logs.ten).hi)
    shape = t*(ONE-t)/2
    a = ratio(logs.ln(n+1, n), logs.ten)
    b = ratio(logs.ln(l+1, l), logs.ten)
    # shape times the factor exp(+-ln(1+1/n)).
    factor = shape*ball(F(n, n+1), F(n+1, n))
    ln10 = ball(F(logs.ten.lo, logs.S), F(logs.ten.hi, logs.S))
    s = t+factor*(a+b)*ln10
    correction = N*factor*a*b*ln10
    z = z0-correction
    if correction.lo <= 0 or (s-t).lo <= 0:
        raise Unresolved("curvature not separated")
    return s, z, z0


def contains(outer, inner):
    return outer.lo <= inner.lo and inner.hi <= outer.hi


def eigen(values, N):
    diag, re, im = matrix(values, 32*N)
    return diag+(re**2+im**2).sqrt()


def differences(logs, j):
    N = 1 << j
    lo, hi = logs.ln(5, 4), logs.ln(63, 50)
    for d in range(N//4+1, (13*N+49)//50):
        p = (logs.two*d).floor_ratio(logs.ten)
        phase = logs.two*d-logs.ten*p
        if (phase-lo).positive() and (hi-phase).positive():
            yield d


def certificate(j, Z, entries=None, refine=False):
    N = 1 << j
    logs = Logs(320 if refine else 256)
    ds = differences(logs, j) if entries is None else [x["d"] for x in entries]
    direct, heads = [], []
    tested = separated = 0
    for d in ds:
        n, base, p, top, bottom, residual, _ = reconstruct(logs, d, 64 if refine else 46)
        shift = (residual*2+logs.ten).floor_ratio(logs.ten*2)
        s, z, linear = enclose(logs, j, n, n+d, base+shift, p, 4 if refine else 0)
        exact_s = ratio(top, bottom)
        exact_z = ratio((residual-logs.ten*shift)*N, logs.ten)
        if not contains(s, exact_s) or not contains(z, exact_z):
            raise ArithmeticError("head and log calculations disagree")
        tested += 1
        if linear.lo <= exact_z.hi:
            raise Unresolved("bias of the uncorrected head was not separated")
        separated += 1
        if not (3*s-1).positive() or not (2-3*s).positive():
            continue
        if not (Z**2-z**2).positive():
            continue
        direct.append(exact_z/N)
        heads.append(z/N)
    if entries is not None and len(direct) != len(entries):
        raise ArithmeticError("a previously certified record was lost")
    if len(direct) < 2:
        raise ArithmeticError("choose a case with two or more entries")
    full = eigen(direct, N)
    estimate = eigen(heads, N)
    if not contains(estimate, full):
        raise ArithmeticError("interval inclusion failure")
    bits = 80 if j > 30 else 48
    if estimate.packed(bits) != full.packed(bits):
        raise Unresolved("coarse eigenvalue interval not decided by the digits")
    return dict(j=j, Z=Z, source="angles" if entries is None else "joined",
                tested=tested, overestimates=separated, retained=len(heads),
                scaling=bits, eigen=estimate.packed(bits))


def snapshot(refine=False):
    last = json.loads((DATA/"residual_labels.jsonl").read_text(
        encoding="utf-8").splitlines()[-1])
    return serialize([certificate(22, 1 << 19, refine=refine),
                      certificate(last["j"], last["Z"], last["pairs"], refine)])


def large_snapshot(refine=False):
    rows = []
    for j, Z in ((55, 1 << 18), (61, 1 << 19)):
        window = label_certificate(j, Z, refine, extra_bits=64)
        heads = certificate(j, Z, window["pairs"], refine)
        if heads["eigen"] != window["near"]:
            raise ArithmeticError("head and endpoint eigenvalue bounds differ")
        rows.append(dict(window=window, heads=heads))
    return serialize(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refine", action="store_true")
    parser.add_argument("--large", action="store_true",
                        help="regenerate the complete endpoint joins at j=55,61")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = large_snapshot(args.refine) if args.large else snapshot(args.refine)
    if args.check:
        name = "absolute_heads_large.jsonl" if args.large else "absolute_heads.jsonl"
        if result != (DATA/name).read_text(encoding="utf-8"):
            raise SystemExit("Head snapshot differs")
        print("Decimal head enclosures verified")
    else:
        print(result, end="")


if __name__ == "__main__":
    main()

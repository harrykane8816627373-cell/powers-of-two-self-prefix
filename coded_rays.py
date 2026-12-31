"""Exact decimal cell codes and error bounds, without evaluating the Fourier sums."""
import argparse
from fractions import Fraction

from cert import Logs, power_floor
from residual_labels import endpoints
from study import DATA, serialize

CASES = (8, 10, 12, 16, 20, 22, 31)
L = 20  # A=3, D=1


def error_bounds(j):
    """Rational upper bounds for the full and shifted tests, in units of 10^-12."""
    if j < 6:
        raise ValueError("use j >= 6")
    N = 1 << j
    P, Q, M = 2*N, N**3, N**L
    common = (Fraction(128*P*Q**2*(Q+1)**2, N*M)
              + Fraction(6*256**8*N**8, Q**6)
              + Fraction(1200*P*Q**2, 1 << ((L-1)*j//2)))
    # 2**(2*N) >= N**4. Avoid expanding this integer for large j.
    tails = (Fraction(10, M*N**4), Fraction(512, N**4))
    return [-(-(common+x)*10**12 // 1) for x in tails]


def sign_value(digit, N):
    return 2*N*(digit < N-1)-(N-1)


def decode(total, N):
    return (-(N-1)*total) % (2*N)


def shifted_sum(cells, N, M, r):
    """Use cells=floor(8*N*M*t). Only the fine grid moves."""
    B = 8*N
    return sum(sign_value((u % B)//4, N) for cell in cells
               if 0 <= (u := cell-r) < B*(M-1))


def shift_counts(cells, N, M):
    """Count nonzero codes and their minimum absolute value on 1 <= r <= 4N."""
    B = 8*N
    cuts = {1, 4*N+1}
    for cell in cells:
        if not 0 <= cell < B*M:
            raise ValueError("outside the unit cell")
        # Support boundaries, wrap, and the change between the two signs.
        for end in (cell, cell-B*(M-1), cell % B, (cell-4*(N-1)) % B):
            if 1 <= end < 4*N:
                cuts.add(end+1)
    points = sorted(cuts)
    nonzero, minimum = 0, None
    for lo, hi in zip(points, points[1:]):
        value = shifted_sum(cells, N, M, lo)
        if value != shifted_sum(cells, N, M, hi-1):
            raise ArithmeticError("missed shift transition")
        nonzero += (hi-lo)*bool(value)
        minimum = abs(value) if minimum is None else min(minimum, abs(value))
    return nonzero, minimum


def certificate(j, refine=False):
    if j < 6:
        raise ValueError("use j >= 6")
    N = 1 << j
    M, P = N**L, 2*N
    logs = Logs(320 if refine else 192)
    rows = sorted(endpoints(logs, N, 0, N, 2*N-1, 2 if refine else 1))
    hits, cells = [], []
    bits = (L+1)*j+3
    keep = (20 if refine else 16)*j+100
    for n, m, y in rows:
        s = power_floor(n+bits, m, keep)
        integer, cell = divmod(s, 8*N*M)
        if refine:
            y = (logs.two*(n-j)-logs.ln(n, N)-logs.ten*m)*N
            if power_floor(n+bits-2, m, keep) != s//4:
                raise ArithmeticError("coarse and fine digits disagree")
        inside = y.positive() and (logs.ln(n+1, n)*N-y).positive()
        if (power_floor(n, m) != integer) or inside != (integer == n):
            raise ArithmeticError("power and log tests disagree")
        if inside:
            cells.append(cell)
            hits.append([n, m, (cell//4) % P])
    total = sum(sign_value(row[2], N) for row in hits)
    if decode(total, N) != len(hits) or len({row[0] for row in hits}) != len(hits):
        raise ArithmeticError("unexpected decoded count")
    edges = sum(cell < 8*N or cell >= 8*N*(M-1) for cell in cells)
    nonzero, minimum = shift_counts(cells, N, M)
    if edges < len(hits) and nonzero != 4*N:
        raise ArithmeticError("interior hit lost")
    return dict(j=j, candidates=len(rows), hits=hits, signed=total,
                decoded=decode(total, N), edges=edges, nonzero_shifts=nonzero,
                min_abs_shift=minimum, error_units=error_bounds(j))


def snapshot(refine=False):
    return serialize(certificate(j, refine) for j in CASES)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--refine", action="store_true")
    args = parser.parse_args()
    result = snapshot(args.refine)
    if args.check:
        if result != (DATA/"coded_rays.jsonl").read_text(encoding="utf-8"):
            raise SystemExit("Coded rays snapshot differs")
        print("Physical cell codes and error bounds verified")
    else:
        print(result, end="")


if __name__ == "__main__":
    main()

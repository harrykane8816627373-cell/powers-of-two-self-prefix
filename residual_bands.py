"""Integer enclosures for the two residual frequency bands at phase zero."""
import argparse
from math import comb

from cert import I, Logs, Unresolved, power_floor
from dual_bounds import Ball, ONE, S, ZERO, turns
from study import DATA, serialize


def reconstruct(logs, d, digits):
    p = (logs.two*d).floor_ratio(logs.ten)
    if p <= digits:
        raise ValueError("use a large difference")
    unit = 10**digits
    base = power_floor(d, p-digits, 2*digits+40)-unit
    if base <= 0:
        raise Unresolved("denominator too small")
    # d*unit/(base+1) <= x_d <= d*unit/base
    n = (d*unit)//(base+1)
    if n != (d*unit)//base:
        raise Unresolved("ambiguous floor of the reconstructed position")
    step = logs.two*d-logs.ten*p
    top = logs.ln(n+d, n)-step
    left, right = logs.ln(n+1, n), logs.ln(n+d+1, n+d)
    bottom = left-right
    # Independently verify n < x_d < n+1 by logarithms.
    if top.lo <= 0 or (bottom-top).lo <= 0:
        raise Unresolved("ambiguous interpolation")
    shift = I(top.lo*left.lo//bottom.hi, (top.hi*left.hi+bottom.lo-1)//bottom.lo)
    xi = logs.two*n-logs.ln(n)-shift
    m = xi.floor_ratio(logs.ten)
    residual = xi-logs.ten*m
    other = logs.two*(n+d)-logs.ten*(m+p)-logs.ln(n+d)
    check = I(top.lo*right.lo//bottom.hi, (top.hi*right.hi+bottom.lo-1)//bottom.lo)
    common = other-check
    if common.hi < residual.lo or common.lo > residual.hi:
        raise ArithmeticError("disjoint enclosures for the common residual")
    return n, m, p, top, bottom, residual, right


def phases(j=22, bits=384, digits=46):
    """Full open rectangle of differences, then a sharp s_d restriction."""
    N = 1 << j
    logs = Logs(bits)
    lo, hi = logs.ln(5, 4), logs.ln(63, 50)
    angles = 0
    selected = []
    for d in range(N//4+1, (13*N+49)//50):
        p = (logs.two*d).floor_ratio(logs.ten)
        theta = logs.two*d-logs.ten*p
        if not (theta-lo).positive() or not (hi-theta).positive():
            continue
        angles += 1
        n, _, _, top, bottom, residual, _ = reconstruct(logs, d, digits)
        if not (top*3-bottom).positive() or not (bottom*2-top*3).positive():
            continue
        if 2*n*n < N*N or (n+d)**2 > 2*N*N:
            raise ArithmeticError("outside the core")
        selected.append(Ball(residual.lo*S//logs.ten.hi,
                             -((-residual.hi*S)//logs.ten.lo)))
    return angles, selected


def weight(L, t):
    """(1-L^2 sin^2(pi*t)) K_L(t)^2, evaluated without a long Fourier sum."""
    z = ONE-turns(t)[0]
    if z.lo <= 0:
        raise Unresolved("sample too close to the removable singularity")
    b = ONE-turns(t*L)[0]
    kernel = b/(z*(L*L))
    return kernel*(kernel-b/2)


def matrix(values, L):
    """Return the common diagonal and the real and imaginary off-diagonal parts."""
    diag = real = imag = ZERO
    for t in values:
        w = weight(L, t)
        c, s = turns(t*(4*L))
        diag, real, imag = diag+w, real+w*c, imag+w*s
    return diag, real, imag


def coefficient(L, j):
    """Exact numerator of the j-th Fourier coefficient over 4*L^4."""
    if L < 2:
        raise ValueError("L must be at least 2")
    if abs(j) >= 2*L:
        return 0
    m = 2*L-2+abs(j)
    count = sum((-1)**a*comb(4, a)*comb(m-a*L+3, 3)
                for a in range(5) if m >= a*L)

    def triangle(k):
        return max(L-abs(k), 0)

    return 4*count+L**2*(triangle(j-L)+triangle(j+L)-2*triangle(j))


def fourier_matrix(values, L):
    """Sum both frequency bands explicitly at small L."""
    diag = real = imag = ZERO
    for j in range(1-2*L, 2*L):
        coef = coefficient(L, j)
        for t in values:
            diag += turns(t*j)[0]*coef
            c, s = turns(t*(j+4*L))
            real, imag = real+c*coef, imag+s*coef
    return tuple(v/(4*L**4) for v in (diag, real, imag))


def certificate(bits=384, digits=46):
    j = 22
    N = 1 << j
    angles, values = phases(j, bits, digits)
    rows = []
    for L in [4, 8, 13, 16, 32, 64, 128, 1024, 32*N]:
        diag, re, im = matrix(values, L)
        det = diag**2-re**2-im**2
        if L <= 16:
            # Check the compressed formula against the full frequency sum.
            for a, b in zip((diag, re, im), fourier_matrix(values, L), strict=True):
                if a.hi < b.lo or b.hi < a.lo:
                    raise ArithmeticError("incompatible spectral and point evaluations")
        plus = sum(weight(L, t).positive() for t in values)
        pos_diag, pos_det = diag.positive(), det.positive()
        if (pos_diag or not pos_det) and not plus:
            raise ArithmeticError("positive direction without positive weight")
        # Multiply the entire matrix by L^2 before packing.
        rows.append(dict(L=L, positive_weights=plus, positive_diagonal=pos_diag,
                         positive_det=pos_det, positive_direction=pos_diag or not pos_det,
                         diag=(diag*L**2).packed(32), re=(re*L**2).packed(32),
                         im=(im*L**2).packed(32), det=(det*L**4).packed(32)))
    return dict(j=j, differences=(13*N+49)//50-N//4-1,
                angles=angles, selected=len(values), rows=rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refine", action="store_true",
                        help="use 512-bit logs and 64 decimal places for the quotient")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = certificate(512, 64) if args.refine else certificate()
    data = serialize([result])
    if args.check:
        if data != (DATA/"residual_bands.jsonl").read_text(encoding="utf-8"):
            raise SystemExit("Snapshot differs")
        print("Residual frequency bands verified")
    else:
        print(data, end="")


if __name__ == "__main__":
    main()

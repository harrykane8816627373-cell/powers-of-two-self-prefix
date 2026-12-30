"""Integer certificates for the block moments in the large-denominator reduction."""
import argparse
from math import comb, gcd, lcm

from study import DATA, serialize

LAYERS = (120, 192, 240, 336, 384)
ORDER = 96


def progression(count, start, step, degree):
    """Power sums over start + step*i, 0 <= i < count, by telescoping."""
    if count < 0 or step <= 0 or degree < 0:
        raise ValueError("invalid progression")
    sums = []
    end = start + step*count
    for k in range(degree+1):
        value = end**(k+1)-start**(k+1)
        value -= sum(comb(k+1,i)*step**(k+1-i)*u for i,u in enumerate(sums) if u)
        total, rem = divmod(value,(k+1)*step)
        if rem:
            raise ArithmeticError("inexact power sum")
        sums.append(total)
    return sums


def functional(poly, moments, shift=0):
    return sum(c*moments[i+shift] for i,c in enumerate(poly) if c)


def polynomials(count, order):
    """Suggest an orthogonal basis on x=2*i+1-count. All moments are checked later."""
    if not 1 <= order <= count:
        raise ValueError("too few nodes")
    prev, row = [], [1]
    for k in range(order):
        yield row
        if k == 0:
            prev, row = row, [0,1]
            continue
        # Scale the monic three-term recurrence by product_{i=1..k}(4*i*i-1).
        d = 4*k*k-1
        factor = k*k*(count*count-k*k)*(4*(k-1)**2-1 if k>1 else 1)
        nxt = [0]+[c*d for c in row]
        for i,c in enumerate(prev):
            nxt[i] -= c*factor
        prev, row = row, nxt


def correction(count, targets, order):
    """Return A and d for delta(x)=A(x)/d, verified against every monomial."""
    if len(targets) != order:
        raise ValueError("one target per moment required")
    moments = progression(count,1-count,2,2*order-2)
    den, coeffs = 1, [0]*order
    for row in polynomials(count,order):
        k = len(row)-1
        norm = row[-1]*functional(row,moments,k)
        if norm <= 0:
            raise ArithmeticError("invalid pivot")
        num = functional(row,targets)
        if not num:
            continue
        common = gcd(num,norm)
        num, norm = num//common, norm//common
        new = lcm(den,norm)
        coeffs = [a*(new//den) for a in coeffs]
        factor = num*(new//norm)
        for i,c in enumerate(row):
            coeffs[i] += c*factor
        den = new
    # This is the original Gram system, independent of the recurrence used above.
    for i,target in enumerate(targets):
        if functional(coeffs,moments,i) != den*target:
            raise ArithmeticError(f"moment mismatch at degree {i}")
    return coeffs, den


def dyadic(j):
    if j < 72 or j % 6:
        raise ValueError("j must be a multiple of six, at least 72")
    n = 1 << j
    width = 1 << (j//6)
    q = n**3//64
    cutoff = width**17
    if not (100*q >= n**3 > 100*(q//2) and cutoff < q):
        raise ArithmeticError("unexpected denominator range")
    # q/Q = width/64. Since q is dyadic, J_q is supported on multiples of width/32.
    step = width//32
    if q*64 != cutoff*width or q//step >= cutoff or q//(step//2) < cutoff:
        raise ArithmeticError("strict cutoff")
    count = width//2
    targets = progression(32,-count,step,ORDER-1)
    poly, den = correction(count,targets,ORDER)
    # Sum of squares over odd nodes equals delta applied to the target functional.
    sq = functional(poly,targets)
    if not 0 < sq < den:
        raise ArithmeticError("weight positivity not certified by the norm")
    exponent = 0
    while sq << (2*exponent+2) < den:
        exponent += 1
    return dict(j=j,block=width,primitive=count,removed=32,order=ORDER,
                max_delta_lt_power_of_two=-exponent)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_mutually_exclusive_group()
    actions.add_argument("--write",action="store_true")
    actions.add_argument("--check",action="store_true")
    args = parser.parse_args()
    rows = [dyadic(j) for j in LAYERS]
    data = serialize(rows)
    path = DATA/"tilt.jsonl"
    if args.check and path.read_text(encoding="utf-8") != data:
        raise SystemExit("moment snapshot differs")
    if args.write:
        path.write_text(data,encoding="utf-8",newline="\n")
    print(data,end="")


if __name__ == "__main__":
    main()

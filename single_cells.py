"""Signed single-endpoint cells, complementary divisors and exact reconstruction."""
import argparse
from math import isqrt

from cert import Logs, Unresolved, power_floor
from study import DATA, serialize

CASES = (10, 12, 14, 16)


def counts(j, refine=False):
    """Use exact open windows. Record the two sides separately."""
    N = 1 << j
    logs = Logs(256 if refine else 176)
    rows = [dict(), dict()]
    selected = []
    for n in range(N+1, 2*N):
        f = logs.two*n-logs.ln(n)
        m = (f*2+logs.ten).floor_ratio(logs.ten*2)
        y = f-logs.ten*m
        if refine:
            y = logs.two*(n-j)-logs.ln(n, N)-logs.ten*m
        if not (logs.ten-y*4).positive() or not (logs.ten+y*4).positive():
            continue
        b = (y*N).floor_ratio(logs.ten)
        v = y*N-logs.ten*b
        if not (v*32-logs.ten).positive() or not (logs.ten-v*5).positive():
            continue
        outer = (y*8-logs.ten).positive() or (y*(-8)-logs.ten).positive()
        col = rows[int(outer)]
        col[b] = col.get(b, 0)+1
        if not b:
            if outer or power_floor(n, m) != n:
                raise ArithmeticError("bad positive control")
            selected.append(n)
    return rows, selected


def scale(j):
    """Floor of N^(7499/10000), N=2^j, without a logarithmic comparison."""
    low, high = 1, 1 << j
    limit = 1 << (7499*j)
    while high-low > 1:
        mid = (low+high)//2
        if mid**10000 <= limit:
            low = mid
        else:
            high = mid
    return low


def switch(row, Q, B):
    """Two traversals, including both signs of each multiple."""
    if Q < 1 or any(abs(b) > B for b in row):
        raise ValueError("invalid divisor range")
    full = sum(row.get(b, 0)
               for q in range(Q, 2*Q)
               for b in range(-(B//q)*q, B+1, q))
    other = 0
    for a in range(1, B//Q+1):
        for b in range(a*Q, min(2*a*Q, B+1), a):
            other += row.get(b, 0)+row.get(-b, 0)
    if full-other != Q*row.get(0, 0):
        raise ArithmeticError("complementary divisor mismatch")
    return full, other


def residue_tables(row, moduli):
    output = {}
    for q in moduli:
        data = [0]*q
        for b, weight in row.items():
            data[b % q] += weight
        output[q] = data
    return output


def recover(tables, B):
    """Recover nonnegative integer bins in [-B,B] using only folded counts."""
    if B < 0 or not tables:
        raise ValueError("empty system")
    size = 2*B+1
    totals = {sum(v) for v in tables.values()}
    if len(totals) != 1:
        raise ArithmeticError("incompatible totals")
    total, = totals
    if total < 0:
        raise ValueError("negative total")
    result = [0]*size
    for bit in range(max(1, total.bit_length())):
        basis = {}
        for q, data in tables.items():
            if q <= 0 or len(data) != q:
                raise ValueError("wrong modulus")
            for r, target in enumerate(data):
                start = (r+B) % q
                diff = target-sum(result[start::q])
                if diff < 0 or diff % (1 << bit):
                    raise ArithmeticError("inconsistent bit lift")
                rhs = (diff >> bit) & 1
                row = sum(1 << i for i in range(start, size, q))
                while row:
                    i = row.bit_length()-1
                    if i not in basis:
                        basis[i] = row, rhs
                        break
                    mask, digit = basis[i]
                    row ^= mask
                    rhs ^= digit
                if not row and rhs:
                    raise ArithmeticError("inconsistent parity")
            if len(basis) == size:
                break
        if len(basis) != size:
            raise Unresolved("insufficient independent parity equations")
        solved = 0
        for i in range(size):
            row, rhs = basis[i]
            if ((row & solved).bit_count()+rhs) & 1:
                solved |= 1 << i
                result[i] += 1 << bit
        if sum(result) == total:
            break
    out = {i-B: z for i, z in enumerate(result) if z}
    if residue_tables(out, tables) != tables:
        raise ArithmeticError("reconstruction failed against all rows")
    return out


def certificate(j, refine=False):
    rows, hits = counts(j, refine)
    N, Q = 1 << j, scale(j)
    B = N//4
    sub = [switch(row, Q, B) for row in rows]
    root = 2*isqrt(N)
    rebuilt = None
    if j <= 14:
        moduli = range(root, 2*root)
        rebuilt = []
        for row in rows:
            table = residue_tables(row, moduli)
            recovered = recover(table, B)
            if recovered != row:
                raise ArithmeticError("direct histogram differs")
            rebuilt.append(recovered.get(0, 0))
    return dict(j=j, B=B, Q=Q, totals=[sum(row.values()) for row in rows],
                large=[r[0] for r in sub], switched=[r[1] for r in sub],
                root=root, rebuilt=rebuilt, selected=hits)


def snapshot(refine=False):
    return serialize(certificate(j, refine) for j in CASES)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refine", action="store_true")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = snapshot(args.refine)
    if args.check:
        if result != (DATA/"single_cells.jsonl").read_text(encoding="utf-8"):
            raise SystemExit("Single-cell snapshot differs")
        print("Single-cell identities verified")
    else:
        print(result, end="")


if __name__ == "__main__":
    main()

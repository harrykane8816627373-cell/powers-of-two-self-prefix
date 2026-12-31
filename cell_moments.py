"""Integer-cell compression of the phase-zero residual matrix."""
import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass
from functools import lru_cache

from absolute_heads import ratio
from cert import Logs
from dual_bounds import Ball, ONE, S, ZERO
from residual_bands import matrix, reconstruct
from residual_labels import angle_count, endpoints
from study import DATA, serialize


CASES = ((22, 2048, 128), (36, 16384, 512), (45, 32768, 1024),
         (51, 131072, 4096))


@dataclass(frozen=True)
class Entry:
    r: int
    m: int
    b: int
    v: Ball


def table(logs, N, Z, low, high, refine):
    j = N.bit_length()-1
    for r, m, y in endpoints(logs, N, Z, low, high, 2 if refine else 1):
        pos = ratio(y, logs.ten)
        b = pos.floor()
        if refine:
            # Independent dyadic digit and fractional part.
            beta = ratio(logs.two*N, logs.ten)
            g = beta.floor()
            t = (beta-g)*(r-j)-ratio(logs.ln(r, N)*N, logs.ten)
            i = t.floor()
            if (r-j)*g+i-N*m != b:
                raise ArithmeticError("inconsistent dyadic cell")
            v = t-i
            if max(v.lo, (pos-b).lo) > min(v.hi, (pos-b).hi):
                raise ArithmeticError("inconsistent cell fraction")
        else:
            v = pos-b
        yield Entry(r, m, b, v)


def modulus(Z):
    return 1 << (2*Z+4).bit_length()


def bucket(b, a, R, T):
    if not (0 < a < R and a % 2 and 2 <= T <= R and R % T == 0):
        raise ValueError("invalid bucket parameters")
    return (a*b % R)*T//R


def groups(left, right, T, R, a):
    """a=None uses exact cell equality everywhere."""
    def key(b):
        if a is None or abs(b) < T:
            return (0, b)
        return (1, bucket(b, a, R, T))

    bins = defaultdict(list)
    for l in right:
        for e in (0, 1):
            bins[key(l.b+e)].append((l, e))
    for n in left:
        yield n, bins[key(n.b)]


def score(left, right, T, R, a):
    counts = Counter(bucket(l.b+e, a, R, T) for l in right for e in (0, 1)
                     if abs(l.b+e) >= T)
    # Integer upper approximation to 2^80 times the weighted occupancy.
    return sum(((1 << 80)+n.b**2-1)//n.b**2*counts[bucket(n.b, a, R, T)]
               for n in left if abs(n.b) >= T)


def solve(logs, N, Z, T, left, right, a, refine=False):
    R = modulus(Z)
    low, high = logs.ln(5, 4), logs.ln(63, 50)

    @lru_cache(None)
    def height(r):
        return ratio(logs.ln(r+1, r)*N, logs.ten)

    actual, extra = {}, []
    candidates = 0
    for n, matches in groups(left, right, T, R, a):
        candidates += len(matches)
        for l, e in matches:
            d = l.r-n.r
            if not N < 4*d or not 50*d < 13*N:
                continue
            delta = n.v-l.v+e
            if delta.hi <= 0 or delta.lo >= S//4:
                continue
            hn, hl = height(n.r), height(l.r)
            s = delta/(hn-hl)
            if not (3*s-1).positive() or not (2-3*s).positive():
                continue
            # Fake collisions satisfy the geometric test only. Do not
            # impose the true rotation angle on those extra records.
            angle = logs.ln(l.r, n.r)*N
            if not (ratio(angle-low*N, logs.ten)-delta).positive():
                continue
            if not (ratio(high*N-angle, logs.ten)+delta).positive():
                continue
            z = n.b+n.v-s*hn
            if not (Z-z).positive() or not (Z+z).positive():
                continue
            if n.b == l.b+e:
                k, m, p, _, _, residual, _ = reconstruct(logs, d, 64 if refine else 46)
                check = ratio((residual-logs.ten*(n.m-m))*N, logs.ten)
                if (d in actual or k != n.r or p != l.m-n.m or
                        max(check.lo, z.lo) > min(check.hi, z.hi)):
                    raise ArithmeticError("bad reconstruction")
                actual[d] = z
            else:
                if abs(n.b) < T or not (z**2-ONE).positive():
                    raise ArithmeticError("alias too close to zero")
                extra.append(z)
    return actual, extra, candidates


def eigen(values, N):
    if not values:
        return ZERO
    if len(values) == 1 and (values[0]**2-ONE).positive():
        return ZERO
    diag, re, im = matrix((z/N for z in values), 32*N)
    return diag+(re**2+im**2).sqrt()


def certificate(j, Z, T, refine=False):
    N, R = 1 << j, modulus(Z)
    if not (4 <= T <= Z and T & (T-1) == 0 and R <= N):
        raise ValueError("need a dyadic width and a short table")
    logs = Logs(256 if refine else 192)
    left = list(table(logs, N, Z, 24*N//25, 21*N//20, refine))
    right = list(table(logs, N, Z, 121*N//100, 131*N//100, refine))
    exact, _, count = solve(logs, N, Z, T, left, right, None, refine)
    main = list(exact.values())
    top = eigen(main, N)
    controls = []
    for a in (1, (R//7) | 1, (R//3) | 1):
        actual, extra, size = solve(logs, N, Z, T, left, right, a, refine)
        if actual.keys() != exact.keys():
            raise ArithmeticError("missing pair")
        trial = eigen(main+extra, N)
        diag, _, _ = matrix((z/N for z in extra), 32*N)
        if diag.hi > 0 or trial.lo > top.hi or (trial-2*diag).hi < top.lo:
            raise ArithmeticError("inconsistent semidefinite comparison")
        controls.append(dict(a=a, cost=score(left, right, T, R, a),
                             candidates=size, extra=len(extra),
                             lower=trial.packed(80), loss=(-2*diag).packed(80)))
    return dict(j=j, Z=Z, T=T, R=R, left=len(left), right=len(right),
                candidates=count, pairs=len(main), near=top.packed(80),
                angles=angle_count(logs, N), trials=controls)


def snapshot(refine=False):
    return serialize(certificate(*case, refine) for case in CASES)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refine", action="store_true")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = snapshot(args.refine)
    if args.check:
        if result != (DATA/"cell_moments.jsonl").read_text(encoding="utf-8"):
            raise SystemExit("Cell snapshot differs")
        print("Dyadic cell projections verified")
    else:
        print(result, end="")


if __name__ == "__main__":
    main()

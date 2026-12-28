"""Certified minima over every right root in [2X,3X]. Python integers only."""
import argparse
from math import comb, factorial, prod
from cert import I, Logs, Scale, Unresolved, power_floor
from study import DATA, serialize

N = 12                     # degree 11 interpolation
ANCHOR = 1 << 64
ERR = 256                  # absolute root error < 1/256
BITS = 48                  # bracket width <= 2^-48 for final comparisons
UNIT = 1 << BITS


def domain(s):
    """Integers in [G(2X), G(3X)] where G(t)=(Lt-q ln(t))/ln(10)."""
    def scaled(u):
        l = s.l
        numerator = u*s.q*l.S
        z = I(l.ln(numerator, s.L.hi).lo, l.ln(numerator, s.L.lo).hi)
        return (I(u*l.S, u*l.S) - z)*s.q
    return -(scaled(2)*-1).floor_ratio(s.l.ten), scaled(3).floor_ratio(s.l.ten)


def anchor(s, h):
    """Floor of ANCHOR*r_h. Newton proposals, certified signs and fallback."""
    lo = 2*s.x*ANCHOR
    hi = 3*(s.x+1)*ANCHOR
    # At these endpoints the increasing-branch signs follow from domain().
    for _ in range(12):
        if hi-lo == 1:
            return lo
        g = s.g(h, hi, ANCHOR)
        derivative = s.L.hi*hi - s.q*ANCHOR*s.l.S
        jump = max(1, g.lo*hi//derivative)
        proposal = max(lo+1, hi-jump)
        if s.g(h, proposal, ANCHOR).positive():
            hi = proposal
        else:
            lo = proposal
    while hi-lo > 1:
        mid = (lo+hi)//2
        if s.g(h, mid, ANCHOR).positive():
            hi = mid
        else:
            lo = mid
    return lo


def block_size(s):
    """Largest multiple of N satisfying the stated interpolation error bound."""
    def allowed(m):
        return 2*ERR*(s.x+1)*(10*m*N)**N <= s.q**N
    lo, hi = 0, s.q//N+1
    while hi-lo > 1:
        mid = (lo+hi)//2
        if allowed(mid):
            lo = mid
        else:
            hi = mid
    if 2*ERR*(2*N)**(N-1) > factorial(N-1)*ANCHOR:
        raise ValueError("anchor precision too low")
    return lo*N


def approximations(s, start, size):
    """Yield approximations to d_h modulo q as exact rational pairs."""
    if not 0 < size <= block_size(s) or size % N:
        raise ValueError("invalid block")
    step = size//N
    nodes = [i*step for i in range(N)]
    values = [anchor(s, start+x) for x in nodes]
    coef = [(-1)**(N-1-i)*comb(N-1, i)*y for i,y in enumerate(values)]
    den = ANCHOR*factorial(N-1)*step**(N-1)
    modulus = s.q*den

    def sample(t):
        rn = sum(coef[i]*prod(t-x for j,x in enumerate(nodes) if i != j)
                 for i in range(N))
        return (-s.inv*(start+t)*den-rn) % modulus

    # Degree 11 forward differences, reducing only the output modulo q*den.
    row = list(map(sample, range(N)))
    diff = []
    while row:
        diff.append(row[0])
        row = [b-a for a,b in zip(row, row[1:])]
    for _ in range(size):
        yield diff[0] % modulus, den
        for j in range(N-1):
            diff[j] += diff[j+1]


def candidates(s, a, b, cutoff):
    """Never skip a possible new minimum, a hit or a modular wrap."""
    pos, block = a, block_size(s)
    while block and b-pos+1 >= N:
        size = min(block, ((b-pos+1)//N)*N)
        for j, (num, den) in enumerate(approximations(s, pos, size)):
            if num*UNIT <= (cutoff()+UNIT//ERR)*den or num*ERR >= (s.q*ERR-1)*den:
                yield pos+j
        pos += size
    yield from range(pos, b+1)


def scan(s, fast=True):
    a, b = domain(s)
    if a > b:
        raise ValueError("empty root window")
    winner = None
    hits, below = [], []

    def cutoff():
        return max(UNIT, winner["distance_hi"]) if winner else s.q*UNIT

    hs = candidates(s, a, b, cutoff) if fast else range(a, b+1)
    for h in hs:
        row = dict(h=h, **s.near(h, 1, BITS))
        lo, hi = row["distance_lo"], row["distance_hi"]
        if winner is None or hi <= winner["distance_lo"]:
            winner = row
        elif lo < winner["distance_hi"]:
            raise Unresolved("minimum tie, increase BITS")
        if hi <= UNIT//2:
            below.append(h)
        elif lo < UNIT//2:
            raise Unresolved("threshold not separated")
        if row["hit"]:
            if power_floor(row["k"], row["m"], 160) != row["k"]:
                raise RuntimeError("independent power check disagrees")
            hits.append(row)
    if winner is None:
        raise Unresolved("no candidate")
    return dict(p=s.p, q=s.q, floor_X=s.x, h_min=a, h_max=b, layers=b-a+1,
                distance_bits=BITS, minimum=winner, below_half=below, hits=hits)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--count", type=int, default=9)
    ap.add_argument("--bits", type=int, default=256)
    ap.add_argument("--direct", action="store_true")
    group = ap.add_mutually_exclusive_group()
    group.add_argument("--check", action="store_true")
    group.add_argument("--write", action="store_true")
    args = ap.parse_args()
    if not 1 <= args.count or (args.write and args.count != 9):
        ap.error("use a positive count, exactly 9 for --write")
    path = DATA/"layers.jsonl"
    l = Logs(args.bits)
    rows = []
    for p,q in l.lowers(args.count):
        row = scan(Scale(l, p, q), not args.direct)
        rows.append(row)
        print(serialize([row]), end="", flush=True)
    if args.write:
        path.write_text(serialize(rows), encoding="utf-8", newline="\n")
    if args.check:
        expected = path.read_text(encoding="utf-8").splitlines()[:args.count]
        if expected != serialize(rows).splitlines():
            raise SystemExit("snapshot differs")


if __name__ == "__main__":
    main()

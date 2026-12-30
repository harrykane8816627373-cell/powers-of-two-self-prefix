"""Punctured even grids on full natural right-root components, phase zero."""
import argparse
from dataclasses import dataclass

from cert import Logs, Scale, Unresolved, power_floor
from layers import ANCHOR, anchor, domain
from study import DATA, serialize


@dataclass(frozen=True)
class Window:
    """Strict brackets (a,a+1)/den and (b,b+1)/den in line coordinates."""
    a: int
    b: int
    den: int

    def __post_init__(self):
        if not (self.a < self.b and self.b + 1 - self.a <= self.den):
            raise Unresolved("need a nonempty interval of length less than one")

    def floors(self, d):
        if d < 1:
            raise ValueError("positive denominator required")
        # The true endpoints are strictly inside their respective brackets.
        l, u = self.a*d, self.b*d
        i, j = l//self.den, u//self.den
        if (l+d-1)//self.den != i or (u+d-1)//self.den != j:
            raise Unresolved("a grid point straddles an endpoint enclosure")
        return i, j

    def count(self, d):
        i, j = self.floors(d)
        return j-i

    def punctured(self, ell):
        """Alternating signs on 2*ell, omitting multiples of 2*ell."""
        if ell < 1:
            raise ValueError("positive half-modulus required")
        i, j = self.floors(2*ell)
        # Prefix on indices 1,...,j modulo 2*ell. Each full period adds 1.
        return (j & 1) - (i & 1) + j//(2*ell) - i//(2*ell)


def upper_sign(s, h, num, den):
    return (s.L*num - s.l.ten*(h*den)
            - s.l.ln(num+den, den)*(s.q*den)).positive()


def component(s, h):
    """Use only for h in layers.domain(s), X>3. Never clip at 3X."""
    if s.x < 3:
        raise ValueError("X too small")
    a = anchor(s, h)
    if s.g(h, a, ANCHOR).positive() or not s.g(h, a+1, ANCHOR).positive():
        raise Unresolved("bad lower bracket")
    lo, hi = a, a + 1 + ANCHOR
    if upper_sign(s, h, lo, ANCHOR) or not upper_sign(s, h, hi, ANCHOR):
        raise Unresolved("bad upper bracket")
    while hi-lo > 1:
        mid = (lo+hi)//2
        if upper_sign(s, h, mid, ANCHOR):
            hi = mid
        else:
            lo = mid
    residue = -s.inv*h % s.q
    return Window(a-residue*ANCHOR, lo-residue*ANCHOR, s.q*ANCHOR)


def scan(s, limit=4096, depth=4):
    if limit < 1 or depth < 1:
        raise ValueError("positive limit and depth required")
    start, end = domain(s)
    total = [0]*(2*limit)
    hist = [0]*4
    events = []
    for h in range(start, end+1):
        w = component(s, h)
        r = w.floors(1)[0]+1
        k = s.q*r + (-s.inv*h % s.q)
        m = (s.p*k+h)//s.q
        hit = w.count(1)
        if hit != s.hit(h, k) or hit != (power_floor(k, m, 160) == k):
            raise ArithmeticError("independent origin checks disagree")
        values = [w.punctured(ell) for ell in range(1, 2*limit+1)]
        for i, t in enumerate(values):
            if abs(t-hit) > 1:
                raise ArithmeticError("impossible punctured value")
            total[i] += t
            if i < limit:
                hist[t+1] += 1
        if hit:
            counts, first = [0]*depth, None
            for ell in range(1, limit+1):
                for j in range(depth):
                    t = w.punctured(ell << j)
                    if t == 2:
                        if j == 0 and first is None:
                            first = 2*ell
                        counts[j] += 1
                        break
            events.append(dict(h=h, k=k, m=m, first_L=first,
                               new_detections_by_level=counts))
    a = len(events)
    t0 = total[:limit]
    return dict(p=s.p, q=s.q, layers=end-start+1, limit=limit, depth=depth,
                hist_minus_one_to_two=hist, hits=events, sum_T=sum(t0),
                centered_squares=sum((x-a)**2 for x in t0),
                centered_dyadic_product=sum((x-a)*(total[2*i+1]-a)
                                             for i,x in enumerate(t0)),
                aggregate_at_least_two=sum(x >= 2 for x in t0),
                first_aggregate_L=next((2*i for i,x in enumerate(t0, 1)
                                        if x >= 2), None))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--bits", type=int, default=256)
    group = ap.add_mutually_exclusive_group()
    group.add_argument("--check", action="store_true")
    group.add_argument("--write", action="store_true")
    args = ap.parse_args()
    logs = Logs(args.bits)
    result = serialize([scan(Scale(logs, p, q)) for p,q in logs.lowers(3)])
    print(result, end="")
    path = DATA/"parity.jsonl"
    if args.check and result != path.read_text(encoding="utf-8"):
        raise SystemExit("snapshot differs")
    if args.write:
        path.write_text(result, encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()

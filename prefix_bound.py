"""Exact exponents for the two exponential sums in the 7/10 prefix draft.

No numeric fit or sampling of alpha.  A certificate only checks the power
arithmetic of the analytic inequalities, not their hypotheses.
"""
from argparse import ArgumentParser
from dataclasses import dataclass
from fractions import Fraction as F
from typing import NamedTuple


DEN = 33309820
A0 = F(12416013, DEN)
B0 = F(9992323, DEN)
D0 = F(1201, 2000)
SMALL = "BABAABABABAABAAAB"
MIDDLE = "ABABAABAAABAABAAB"
HALF = F(1, 2)


def pair(word):
    """Leading exponent pair, only used to design the shift lengths."""
    k, l = F(0), F(1)
    for op in reversed(word):
        if op == "A":
            k, l = k/(2*k+2), HALF+l/(2*k+2)
        elif op == "B":
            k, l = l-HALF, k+HALF
        else:
            raise ValueError(op)
    return k, l


def scales(word, t, m):
    """Logarithms to base N at the common endpoint."""
    shifts = []
    while word:
        k, l = pair(word)
        if word[0] == "A":
            h = 2*((1+k-l)*m-k*t)
            shifts.append(h)
            t += h-m
        else:
            m = t-m
        word = word[1:]
    return tuple(shifts)


@dataclass(frozen=True)
class Term:
    name: str
    x: F
    y: F
    z: tuple[F, ...]

    def power(self, t, m, shifts):
        return self.x*t+self.y*m+sum(u*v for u, v in zip(self.z, shifts, strict=True))


def terms(word):
    """All monomials T^x M^y prod H_i^z_i, including range and remainder terms."""
    if not word:
        return [Term("end", F(0), F(0), ())]
    zeros = (F(0),)*word.count("A")
    tail = terms(word[1:])
    if word[0] == "B":
        return [Term("rem", -HALF, F(0), zeros)] + [
            Term("B"+r.name, HALF+r.x+r.y, -1-r.y, r.z) for r in tail]
    if word[0] != "A":
        raise ValueError(word)
    result = [Term("diag", F(0), F(0), (-HALF,)+zeros[1:]),
              Term("range", F(0), F(-1), (F(1),)+zeros[1:])]
    for r in tail:
        if r.x <= -1:
            raise ValueError("short shifts not summable without loss")
        result.append(Term("A"+r.name, r.x/2, (r.y-r.x)/2,
                           (r.x/2,)+tuple(v/2 for v in r.z)))
    return result


class Route(NamedTuple):
    word: str
    left: F
    right: F

    def params(self, a, b):
        """Powers of T, M and the number of modes, respectively."""
        if self.word == SMALL:
            return 1-b, a, a-b
        if self.word == MIDDLE:
            return 2*(1-a-b), 1-2*a, 1-a-2*b
        raise ValueError(self.word)

    def shifts(self):
        return scales(self.word, *self.params(A0, B0)[:2])

    def certificate(self):
        shifts = self.shifts()
        for term in terms(self.word):
            scores = []
            for a in (self.left, self.right):
                t, m, count = self.params(a, B0)
                scores.append(term.power(t, m, shifts)+count)
            yield term, *scores


ROUTES = (Route(SMALL, F(4, 11), A0), Route(MIDDLE, A0, 1-D0))


def many_rows(order, length, b=B0):
    """Two powers in the relative error after summing the height modes."""
    w = D0-2*b
    r = 2**order-2
    return w+(D0+w-order*length)/r, w-(D0+w-order*length)/r-length/2**(order-2)


def check(detail=False):
    for route in ROUTES:
        rows = list(route.certificate())
        shifts = route.shifts()
        if min(shifts) <= 0 or any((h*DEN).denominator != 1 for h in shifts):
            raise ArithmeticError("shift powers")
        print(route.word, "shifts *", DEN, "=", *(h*DEN for h in shifts))
        for term, lo, hi in rows:
            if term.x <= -1 or max(lo, hi) > 0:
                raise ArithmeticError((term, lo, hi))
            if detail:
                print(term.name, term.x, term.y, lo*DEN, hi*DEN)
        neg = [max(lo, hi) for _, lo, hi in rows if max(lo, hi) < 0]
        print("terms", len(rows), "tight", len(rows)-len(neg),
              "largest slack-term exponent *", DEN, "=", max(neg)*DEN)
    for order, left, right in [(8, D0-HALF, F(11, 100)), (6, F(11, 100), 2*D0-1)]:
        powers = (*many_rows(order, left), *many_rows(order, right))
        if max(powers) >= 0:
            raise ArithmeticError(powers)
        print("derivative", order, "max exponent", max(powers))
    print("prefix", 1-B0, "count", 2*B0+D0-1, "distance", B0)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--detail", action="store_true", help="print every endpoint bound")
    check(parser.parse_args().detail)

"""Certify four tangent candidates with prescribed decimal digits, using integers."""
import argparse
from fractions import Fraction
from math import gcd

from cert import I, Logs, Unresolved, power_floor
from study import DATA, serialize


def simplest(lo, hi):
    """Smallest denominator in a nonnegative open rational interval."""
    lo, hi = Fraction(lo), Fraction(hi)
    if not 0 <= lo < hi:
        raise ValueError("require 0 <= lo < hi")
    stack = []
    while True:
        n = int(lo)
        if n + 1 < hi:
            x = Fraction(n + 1)
            break
        stack.append(n)
        if lo == n:
            x = Fraction(int(1 / (hi - n)) + 1)
            break
        lo, hi = 1 / (hi - n), 1 / (lo - n)
    for n in reversed(stack):
        x = n + 1 / x
    return x


def tangent(logs, left, right, M, D):
    """Choose a reduced v/u so p/q = Dv/(Mu) has X in (left,right)."""
    lo = Fraction(M * (left * logs.two.hi - logs.S), D * left * logs.ten.lo)
    hi = Fraction(M * (right * logs.two.lo - logs.S), D * right * logs.ten.hi)
    if lo >= hi:
        raise Unresolved("cannot enclose a slope interval")
    ratio = simplest(lo, hi)
    return ratio.denominator, ratio.numerator


def suffix(s):
    if s and (not s.isascii() or not s.isdigit()):
        raise ValueError("decimal digits required")
    return 10**len(s), int(s or "0")


def construct(d, leading="1", trailing="", m_trailing="", refine=False):
    """Use k = a + M*j, m = b + D*i. Return the brackets and all four floors."""
    if (not leading or not leading.isascii() or not leading.isdigit()
            or leading[0] == "0" or len(leading) >= d or d < 4):
        raise ValueError("require d >= 4 and a shorter positive leading block")
    M, a = suffix(trailing)
    D, b = suffix(m_trailing)
    H = M * D
    width = 10**(d - len(leading))
    start = int(leading) * width
    stop = start + width
    logs = Logs(8*d + (224 if refine else 96))
    S = logs.S
    u, v = tangent(logs, start + width//4, stop - width//4, M, D)
    q, p = M*u, D*v
    L = logs.two*q - logs.ten*p
    X = I(q*S, q*S).floor_ratio(L)
    logx = I(logs.ln(q*S, L.hi).lo, logs.ln(q*S, L.lo).hi)
    offset = q*b - p*a
    height = (I(S, S) - logx)*q - logs.ten*offset
    h = -((height*(-2) - logs.ten*H).floor_ratio(logs.ten*(2*H)))
    C = offset + H*h
    residue = a + M*((-pow(v, -1, u)*h) % u)

    def positive(k):
        return (L*k - logs.ten*C - logs.ln(k)*q).positive()

    first = start + (residue - start) % q
    last = stop - 1 - (stop - 1 - residue) % q
    mid = X - (X - residue) % q
    if not first < mid < mid+q < last:
        raise Unresolved("not enough progression terms in this block")
    if not (positive(first) and positive(last)) or positive(mid) or positive(mid+q):
        raise Unresolved("roots not bracketed in the requested block")

    def outer(inside, outside):
        while abs(outside - inside) > q:
            step = (outside - inside)//q
            k = inside + (step//2)*q
            if positive(k):
                outside = k
            else:
                inside = k
        return outside

    left = outer(mid, first)
    right = outer(mid+q, last)
    candidates = []
    for k in (left, left+q, right-q, right):
        m, rem = divmod(p*k + C, q)
        if rem or m < 0 or m % D != b or k % M != a:
            raise ArithmeticError("invalid progression")
        y = power_floor(k, m, 2*d + (80 if refine else 40))
        if (y >= k) != positive(k):
            raise ArithmeticError("logarithm and power checks disagree")
        if not 10**(d-1) <= y < 10**d:
            raise Unresolved("scaled power outside the requested decade")
        common = next((i for i, (s, t) in enumerate(zip(str(k), str(y)))
                       if s != t), d)
        candidates.append(dict(k=k, m=m, floor_Y=y, common=common))
    # Least power of ten at least 8 sqrt(qH).
    B = 1
    while B*B < 64*q*H:
        B *= 10
    return dict(d=d, leading=leading, trailing=trailing, m_trailing=m_trailing,
                q=q, p=p, floor_X=X, h=h, B=B, candidates=candidates)


CASES = (
    (8, "1", "", ""),
    (16, "9", "", ""),
    (32, "1", "", ""),
    (64, "1", "", ""),
    (100, "1", "", ""),
    (128, "1", "", ""),
    (50, "31", "0", ""),
    (100, "3141", "007", ""),
    (100, "9999", "00", "0"),
    (128, "10000", "3", "14"),
)


def rows(refine=False):
    for args in CASES:
        yield construct(*args, refine=refine)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refine", action="store_true")
    parser.add_argument("--digits", type=int)
    parser.add_argument("--leading", default="1")
    parser.add_argument("--trailing", default="")
    parser.add_argument("--m-trailing", default="")
    out = parser.add_mutually_exclusive_group()
    out.add_argument("--detail", action="store_true")
    out.add_argument("--check", action="store_true")
    out.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.digits is None:
        if (args.leading, args.trailing, args.m_trailing) != ("1", "", ""):
            parser.error("custom blocks require --digits")
        if args.write and args.refine:
            parser.error("write snapshots only with default precision")
        results = list(rows(args.refine))
    else:
        if args.write or args.check:
            parser.error("custom cases cannot replace or check the snapshot")
        results = [construct(args.digits, args.leading, args.trailing,
                             args.m_trailing, args.refine)]
    dest = DATA / "prefix_coset.jsonl"
    if args.detail:
        print("digits leading trailing m_trailing gcd(q,p) d-log10(B) common")
        for r in results:
            print(r["d"], r["leading"], r["trailing"] or "-", r["m_trailing"] or "-",
                  gcd(r["q"], r["p"]), r["d"]+1-len(str(r["B"])),
                  [z["common"] for z in r["candidates"]])
        return
    data = serialize(results)
    if args.write:
        dest.write_text(data, encoding="utf-8", newline="\n")
    elif args.check:
        if data != dest.read_text(encoding="utf-8"):
            raise SystemExit("Snapshot differs")
    else:
        print(data, end="")
        return
    print(f"{len(results)} rows: {dest.name}")


if __name__ == "__main__":
    main()

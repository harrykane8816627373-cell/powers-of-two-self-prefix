"""Check small gaps of real hits and the two negative errors in the block notes."""
import argparse
from math import isqrt
from cert import I, Logs, Unresolved
from study import DATA, serialize

DIGITS = 2000


def offsets(l, L, q):
    """Enclose q times the distances from s to the integers below and above.

    Return the lower distance numerator, upper distance numerator, and ln(10).
    """
    if L.lo <= 0:
        raise Unresolved("X denominator")
    # x0 <= X <= x1. Bound ln(X)-ln(x0) by (x1-x0)/x0.
    x0 = q*l.S//L.hi
    x1 = q*l.S//L.lo+1
    if x0 < 1:
        raise Unresolved("lower endpoint for X")
    z = Logs(q.bit_length()+80)
    log = z.ln(x0)
    bound = I(log.lo, log.hi+(x1-x0)*z.S//x0+1)
    s_num = (I(z.S, z.S)-bound)*q
    h = s_num.floor_ratio(z.ten)+1
    return (s_num-z.ten*(h-1))*q, (z.ten*h-s_num)*q, z.ten


def audit(digits=DIGITS):
    if digits < 1:
        raise ValueError("positive exponent required")
    cap = isqrt(10**digits)
    bits = 3*cap.bit_length()+192
    l = Logs(bits)
    eligible, survivors, close = [], [], []
    pair_count = 0
    last = 0
    # Lower denominators at least double at every second CF step.
    for i, (p, q) in enumerate(l.lowers(cap.bit_length()+3), 1):
        if q > cap:
            return dict(N_power=digits, bits=bits, checked=i-1,
                        last_bits=last, next_bits=q.bit_length(),
                        gap_survivors=close, pair_checked=pair_count,
                        passed_size=eligible, passed_both=survivors)
        last = q.bit_length()
        L = l.two*q-l.ten*p
        below, above, ten = offsets(l, L, q)
        # A pair of genuine hits at distance <= sqrt(u) requires
        # an integer h with -1/2 < q(h-s) < 2.
        if not (below*2-ten).positive() or not (above-ten*2).positive():
            close.append(i)
        if q > cap//10:
            continue
        pair_count = i
        if (L*(50*q)-I(l.S, l.S)).positive():
            continue
        eligible.append(i)
        if not (above*6-ten).positive():
            survivors.append(i)
    raise ArithmeticError("the denominator cutoff was not crossed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--digits", type=int, default=DIGITS, help="upper bound u or N <= 10^digits")
    out = parser.add_mutually_exclusive_group()
    out.add_argument("--write", action="store_true")
    out.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.digits < 1 or ((args.write or args.check) and args.digits != DIGITS):
        parser.error("use a positive exponent and defaults for snapshots")
    result = audit(args.digits)
    data = serialize([result])
    dest = DATA / "pairs.jsonl"
    if args.write:
        dest.write_text(data, encoding="utf-8", newline="\n")
    elif args.check and data != dest.read_text(encoding="utf-8"):
        raise SystemExit("Snapshot differs")
    print(data, end="")


if __name__ == "__main__":
    main()

"""Nested one-sided tests on the right-root layers. Python integers only."""
import argparse
import json

from cert import Logs, Scale, Unresolved, power_floor
from layers import ANCHOR, UNIT, anchor, candidates, domain
from study import DATA, serialize


def first_point(scale, h):
    """Smallest lattice index strictly above r_h (an equality is impossible)."""
    a = -scale.inv*h % scale.q
    floor_r = anchor(scale, h)//ANCHOR
    k = floor_r+1+(a-floor_r-1) % scale.q
    m, rem = divmod(scale.p*k+h, scale.q)
    if rem or m <= 0 or not scale.g(h, k).positive():
        raise Unresolved("right lattice point")
    return k, m


def count(scale, direct=False):
    """C_q(B) counts root layers, not the k-interval with the same endpoints."""
    q, X = scale.q, scale.x
    a, b = domain(scale)
    if b < a:
        raise ValueError("empty window")
    top = (pow(X, 131).bit_length()-1)//416
    cap = 1 << top
    if cap > q:
        raise ValueError("this experiment checks a single point per layer")
    counts = [0]*(top+1)
    checked, least, hits = 0, None, []
    hs = range(a, b+1) if direct else candidates(scale, a, b, lambda: cap*UNIT)
    for h in hs:
        checked += 1
        k, m = first_point(scale, h)
        y = power_floor(k, m, max(96, 2*len(str(k))+40))
        err = y-k
        if err < 0:
            raise ArithmeticError("wrong side")
        if err < cap and (least is None or err < least["error_floor"]):
            least = dict(h=h, k=k, m=m, error_floor=err)
        if not err:
            hits.append(k)
        if err < cap:
            counts[err.bit_length()] += 1
    for i in range(top):
        counts[i+1] += counts[i]
    # Enclose the continuum prediction for the top window, scaled by 2**32.
    l = scale.l
    ratio = l.ln(3, 2)*(cap << 32)
    lo = ratio.floor_ratio(l.ten)
    return dict(p=scale.p, q=q, floor_X=X, layers=b-a+1, cap=cap,
                checked=checked, counts=counts, minimum=least, hits=hits,
                main_lo_32=lo, main_hi_32=lo+1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--count", type=int, default=9)
    parser.add_argument("--direct", action="store_true")
    parser.add_argument("--bits", type=int, default=256)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.count < 1 or (args.check and args.count > 9):
        parser.error("the snapshot covers windows 1 to 9")
    log = Logs(args.bits)
    saved = (DATA/"windows.jsonl").read_text(encoding="utf-8").splitlines() if args.check else []
    for i, (p, q) in enumerate(log.lowers(args.count)):
        row = count(Scale(log, p, q), args.direct)
        if args.check:
            other = json.loads(saved[i])
            if args.direct:
                other.pop("checked")
                if {key: value for key, value in row.items() if key != "checked"} != other:
                    raise SystemExit(f"direct mismatch at {q}")
            elif row != other:
                raise SystemExit(f"snapshot mismatch at {q}")
        print(serialize([row]), end="", flush=True)


if __name__ == "__main__":
    main()

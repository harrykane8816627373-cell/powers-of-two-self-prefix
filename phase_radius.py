"""Certify a hole and a positive common displacement around phase zero."""
import argparse
import json

from absolute_heads import ratio
from cert import Logs, Unresolved
from dual_bounds import Ball, ONE, S, turns
from residual_bands import phases, reconstruct
from study import DATA, serialize

GRID = 1 << 40
MARGIN = 1 << 16


def scaled_sine(z, N):
    return (32*N)*turns(z/(2*N))[1]


def first_weight(z, N):
    denom = scaled_sine(z, N)
    if denom.lo <= 0:
        raise Unresolved("ambiguous center")
    return (ONE-denom**2)*(turns(16*z)[1]/denom)**4


def threshold(N):
    # Upper endpoint in units 1/GRID of the central positive interval.
    low, high = 0, GRID//64
    while high > low+1:
        mid = (low+high)//2
        if (scaled_sine(ONE*mid/GRID, N)-1).positive():
            high = mid
        else:
            low = mid
    return high


def label_data(window, refined):
    j = window["j"]
    N = 1 << j
    logs = Logs(320 if refined else 256)
    values = []
    for row in window["pairs"]:
        d = row["d"]
        _, _, _, _, _, residual, _ = reconstruct(logs, d, 64 if refined else 46)
        m = (residual*2+logs.ten).floor_ratio(logs.ten*2)
        z = ratio((residual-logs.ten*m)*N, logs.ten)
        if row["z"] != z.packed(32):
            raise ArithmeticError("label enclosure changed")
        values.append(z)
    return values


def magnitude(z):
    return z if z.positive() else -z


def bracket(j, values, cutoff=None, omitted=0):
    """Radius for the largest eigenvalue to become positive. All z are signed."""
    N = 1 << j
    if not values or omitted < 0 or (omitted and cutoff is None):
        raise ValueError("missing records or tail bound")
    points = sorted(values, key=lambda z: magnitude(z).lo)
    sign = 1 if points[0].positive() else -1
    r = magnitude(points[0])
    if r.hi >= S*N//2 or r.lo <= S:
        raise ValueError("need an isolated noncentral record")
    rf = (r*GRID).floor()
    loss = Ball(0)
    for other in points[1:]:
        # For any displacement of size <= r, use the circular reverse triangle.
        dist = magnitude(other)-r
        if dist.lo <= S:
            raise Unresolved("nearest magnitudes not separated")
        loss = loss+2*ONE/(scaled_sine(dist, N)**2)
    if omitted:
        if not (cutoff-r-1).positive():
            raise Unresolved("cutoff too close")
        loss = loss+2*omitted*ONE/(scaled_sine(cutoff-r, N)**2)
    high = threshold(N)
    hole = rf-high
    # Keep a positive witness. No assertion that this bisection finds
    # the first crossing of the entire matrix.
    lo, hi = GRID//256, high

    def test(numer):
        point = rf-numer
        z = r-ONE*point/GRID
        lower = 2*first_weight(z, N)-loss
        return (MARGIN*lower-1).positive()

    if not test(lo):
        raise ArithmeticError("could not certify a positive witness")
    while hi > lo+1:
        mid = (lo+hi)//2
        if test(mid):
            lo = mid
        else:
            hi = mid
    witness = rf-lo
    if not 0 < hole < witness < rf or not test(lo):
        raise ArithmeticError("invalid bracket")
    return dict(j=j, records=len(values), omitted=omitted, sign=sign, radius_floor=rf,
                hole=hole, witness=witness, loss_upper=loss.packed(32)[1])


def snapshot(refine=False):
    _, ts = phases(22, 512 if refine else 384, 64 if refine else 46)
    direct = [(t-(t+ONE/2).floor())*(1 << 22) for t in ts]
    rows = [bracket(22, direct)]
    old = (DATA/"residual_labels.jsonl").read_text(encoding="utf-8").splitlines()
    big = (DATA/"absolute_heads_large.jsonl").read_text(encoding="utf-8").splitlines()
    windows = [json.loads(old[-1])]+[json.loads(row)["window"] for row in big]
    for w in windows:
        values = label_data(w, refine)
        rows.append(bracket(w["j"], values, w["Z"], w["angles"]-len(values)))
    return serialize(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refine", action="store_true")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = snapshot(args.refine)
    if args.check:
        if result != (DATA/"phase_radius.jsonl").read_text(encoding="utf-8"):
            raise SystemExit("Phase radius snapshot differs")
        print("Phase radius bounds verified")
    else:
        print(result, end="")


if __name__ == "__main__":
    main()

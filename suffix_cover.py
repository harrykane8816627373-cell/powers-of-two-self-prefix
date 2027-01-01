"""Inner covers for leading digits, simultaneously for every real multiplier phase."""
import argparse
from hashlib import sha256

from cert import I, Logs
from study import DATA, serialize


def log_table(start, stop, logs):
    """Inclusive log bounds, with a second-order expansion on small blocks."""
    a = start
    while a <= stop:
        base = logs.ln(a)
        size = min(stop-a+1, 1+a//1024)
        for h in range(size):
            # t-t^2/2 <= log(1+t) <= t-t^2/2+t^3/3 for t = h/a.
            low, rem = divmod(logs.S*h*(2*a-h), 2*a*a)
            tail = logs.S*h**3//(3*a**3)
            yield base + I(low, low+bool(rem)+tail+1)
        a += size


def base_mask(U, B, stop, cells, logs):
    """Cells contained in the union for suffix zero, by outward integer bounds."""
    if not (2 <= U < stop <= 10*U and B > 0 and cells >= 8 and cells % 8 == 0):
        raise ValueError("invalid prefix or circle range")
    mask = bytearray(cells//8)
    ten, two = logs.ten, logs.two
    step = two*B
    table = log_table(U, stop, logs)
    left = next(table)
    for n in range(U, stop):
        right = next(table)
        a = (left - step*n)*cells
        b = (right - step*n)*cells
        # [i,i+1) is inside if i >= upper(a/ten), i+1 <= lower(b/ten).
        start = -((-a.hi)//(ten.lo if a.hi >= 0 else ten.hi))
        end = b.lo//(ten.hi if b.lo >= 0 else ten.lo)
        left = right
        if end <= start:
            continue
        put(mask, start, end, cells)
    return int.from_bytes(mask, "little")


def put(mask, start, end, cells):
    """Set a run of fewer than 'cells' bits, with cyclic wraparound."""
    n = end-start
    if not 0 < n < cells:
        raise ValueError("invalid run")
    start %= cells
    if start+n > cells:
        put(mask, 0, start+n-cells, cells)
        n = cells-start
    i, j = divmod(start, 8)
    length = (n+j+7)//8
    bits = ((1 << n)-1) << j
    mask[i:i+length] = (int.from_bytes(mask[i:i+length], "little") | bits
                        ).to_bytes(length, "little")


def rotate(x, j, cells):
    """Bit i becomes the previous bit i+j, modulo cells."""
    j %= cells
    return (x >> j) | ((x & ((1 << j)-1)) << (cells-j))


def histogram(base, cells, B, logs):
    """Count certified distinct suffixes on each phase cell, by bit planes."""
    robust = base & rotate(base, 1, cells)
    planes = []
    for j in range(B):
        shift = (logs.two*(j*cells)).floor_ratio(logs.ten)
        carry = rotate(robust, shift, cells) if j else base
        for i, plane in enumerate(planes):
            planes[i], carry = plane ^ carry, plane & carry
        if carry:
            planes.append(carry)
    # Extract the two extremes without expanding the dense cell counters.
    def extreme(largest):
        subset = (1 << cells)-1
        value = 0
        for plane in reversed(planes):
            preferred = subset & (plane if largest else ~plane)
            take = largest if preferred else not largest
            if preferred:
                subset = preferred
            value = 2*value + int(take)
        return value, subset.bit_count()

    return dict(minimum=extreme(False), maximum=extreme(True),
                phase_zero=sum((p & 1) << i for i, p in enumerate(planes)))


def certificate(U, B, stop, bits, refine=False):
    cells = 1 << bits
    logs = Logs(192 if refine else 128)
    mask = base_mask(U, B, stop, cells, logs)
    return dict(U=U, B=B, stop=stop, cells=cells, inner=mask.bit_count(),
                digest=sha256(mask.to_bytes(cells//8, "little")).hexdigest(),
                **histogram(mask, cells, B, logs))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--refine", action="store_true")
    args = parser.parse_args()
    data = serialize(certificate(10**6, 100, 2*10**6, bits, args.refine)
                     for bits in (24, 26))
    if args.check:
        if data != (DATA/"suffix_cover.jsonl").read_text(encoding="utf-8"):
            raise SystemExit("suffix cover differs")
        print("Both circular covers verified")
    else:
        print(data, end="")


if __name__ == "__main__":
    main()

"""Outward bounds with integers only. All intervals share scale 2**bits."""
from dataclasses import dataclass
from math import gcd


class Unresolved(ArithmeticError):
    """Increase the precision. An ambiguous sign is never treated as a miss."""


@dataclass(frozen=True)
class I:
    lo: int
    hi: int

    def __add__(self, b):
        return I(self.lo + b.lo, self.hi + b.hi)

    def __sub__(self, b):
        return I(self.lo - b.hi, self.hi - b.lo)

    def __mul__(self, n):
        return I(self.lo*n, self.hi*n) if n >= 0 else I(self.hi*n, self.lo*n)

    def positive(self):
        if self.lo > 0:
            return True
        if self.hi < 0:
            return False
        raise Unresolved("zero in enclosure")

    def floor_ratio(self, b):
        """Certify floor(self/b) for a positive denominator."""
        if b.lo <= 0:
            raise Unresolved("nonpositive denominator bound")
        a = self.lo // (b.hi if self.lo >= 0 else b.lo)
        z = self.hi // (b.lo if self.hi >= 0 else b.hi)
        if a != z:
            raise Unresolved("floor not certified")
        return a


class Logs:
    def __init__(self, bits=192):
        self.S = 1 << bits
        self.two = self._small(2, 1)
        self.ten = self.two*3 + self._small(5, 4)

    def _small(self, a, b):
        """Enclose S log(a/b) on [1,2] by twice the atanh series."""
        assert b <= a <= 2*b
        if a == b:
            return I(0, 0)
        u, v = a-b, a+b
        power = self.S*u//v
        u, v = u*u, v*v
        low = j = 0
        while power:
            low += 2*(power//(2*j+1))
            power = power*u//v
            j += 1
        # Error of a power < 9/8, of a doubled term < 5, tail < 3.
        return I(low, low + 5*j + 3)

    def ln(self, a, b=1):
        if min(a, b) <= 0:
            raise ValueError("positive arguments required")
        if a < b:
            return self.ln(b, a)*-1
        e = a.bit_length() - b.bit_length()
        if a < b << e:
            e -= 1
        return self.two*e + self._small(a, b << e)

    def lowers(self, count):
        """Common prefix of the two endpoint continued fractions, excluding 0."""
        a, b, c, d = self.two.lo, self.ten.hi, self.two.hi, self.ten.lo
        p0, p, q0, q = 0, 1, 1, 0
        while count > 0:
            if not b or not d or a//b != c//d:
                raise Unresolved("continued fraction ambiguous")
            v = a//b
            a, b, c, d = b, a % b, d, c % d
            p0, p, q0, q = p, v*p+p0, q, v*q+q0
            if p and (self.two*q - self.ten*p).positive():
                yield p, q
                count -= 1


def power_floor(k, m, keep=80):
    """Independently certify floor(2**k / 10**m), without expanding 2**k."""
    if k < 0 or m < 0 or keep < 1:
        raise ValueError("nonnegative k,m and positive keep required")
    if 3*k > 10*(m + keep + 2):
        raise ValueError("output too large for keep")
    cap = 10**keep

    def mul(a, b):
        lo, hi, e = a[0]*b[0], a[1]*b[1], a[2]+b[2]
        if hi >= cap:
            r = max(1, len(str(hi))-keep)
            scale = 10**r
            lo, hi, e = lo//scale, (hi+scale-1)//scale, e+r
        return lo, hi, e

    acc, base = (1, 1, 0), (2, 2, 0)
    while k:
        if k & 1:
            acc = mul(acc, base)
        k >>= 1
        if k:
            base = mul(base, base)
    a, b, e = acc
    if e > m:
        raise Unresolved("increase keep for the requested digits")
    if m-e > keep+1:
        return 0
    div = 10**(m-e)
    if a//div != b//div:
        raise Unresolved("leading digits ambiguous")
    return a//div


class Scale:
    """One rational slope p/q strictly below log10(2)."""
    def __init__(self, logs, p, q):
        if q < 1 or gcd(p, q) != 1:
            raise ValueError("a reduced slope with q > 0 is required")
        self.l, self.p, self.q = logs, p, q
        self.L = logs.two*q - logs.ten*p
        if not self.L.positive():
            raise ValueError("use a lower approximant")
        self.inv = pow(p, -1, q)
        # L encodes q ln 2 - p ln 10. X=q/L in unscaled units.
        self.x = I(q*logs.S, q*logs.S).floor_ratio(self.L)

    def h0(self):
        l, q = self.l, self.q
        logx = I(l.ln(q*l.S, self.L.hi).lo, l.ln(q*l.S, self.L.lo).hi)
        s_num = (I(l.S, l.S) - logx)*q
        return -((s_num*(-2) - l.ten).floor_ratio(l.ten*2))

    def g(self, h, a, b=1):
        """Enclose S*b*q*ln(Y(t)/t), t=a/b."""
        return self.L*a - self.l.ten*(b*h) - self.l.ln(a, b)*(b*self.q)

    def hit(self, h, k):
        t, r = divmod(self.p*k+h, self.q)
        if r or k < 1:
            raise ValueError("k is outside this progression")
        if t < 0 or (t == 0 and k == 1):
            return False
        return (self.g(h, k).positive()
                and (self.l.ln(k+1)*self.q + self.l.ten*h - self.L*k).positive())

    def between(self, h, a, b):
        """First and last progression terms in [a,b]. May return left > right."""
        r = -self.inv*h % self.q
        return a + (r-a) % self.q, b - (b-r) % self.q

    def outer(self, h, inside, outside):
        """Bisect along the progression given a negative and a positive point."""
        while abs(outside-inside) > self.q:
            j = (abs(outside-inside)//self.q)//2
            k = inside + (1 if outside > inside else -1)*j*self.q
            if self.g(h, k).positive():
                outside = k
            else:
                inside = k
        return outside

    def near(self, h, side, distance_bits=32):
        """Nearest positive integer of the class outside the indicated root."""
        if side not in (-1, 1):
            raise ValueError("side must be -1 or 1")
        q = self.q
        if side < 0:
            far, close = self.between(h, 1, self.x)
            if far > close or not self.g(h, far).positive():
                return None
        else:
            close = self.between(h, self.x+1, self.x+q)[0]
            far = close + q
            while not self.g(h, far).positive():
                far = close + 2*(far-close)
        k = close if self.g(h, close).positive() else self.outer(h, close, far)
        # Certify a bracket for distance in units 2**(-distance_bits).
        # Stop at floor(X) on the left, ceil(X) on the right if needed.
        unit = 1 << distance_bits
        inner = min(q, abs(k-(self.x+(side > 0))))
        lo, hi = 0, inner*unit
        if self.g(h, k-side*inner).positive():
            # Extremely close to the minimum. Use an interior rational
            # on the same branch to avoid assuming floor(X) is inside.
            num = self.q*self.l.S*unit
            xb = num//self.L.hi if side < 0 else num//self.L.lo+1
            hi = side*(k*unit-xb)
            if hi <= 0 or self.g(h, xb, unit).positive():
                raise Unresolved("root bracket too close to X")
        while hi-lo > 1:
            mid = (lo+hi)//2
            if self.g(h, k*unit-side*mid, unit).positive():
                lo = mid
            else:
                hi = mid
        m = (self.p*k+h)//q
        return {"k": k, "m": m, "distance_lo": lo, "distance_hi": hi,
                "hit": self.hit(h, k)}

    def scan_right(self, a, b):
        """All exact hits with X < a <= k <= b. Return (low_h, high_h, hits)."""
        if not self.x < a <= b:
            raise ValueError("require X < a <= b")
        q, l = self.q, self.l
        hmin = (self.L*a - l.ln(a+1)*q).floor_ratio(l.ten) + 1
        hmax = (self.L*b - l.ln(b)*q).floor_ratio(l.ten)
        hits = []
        for h in range(hmin, hmax+1):
            first, last = self.between(h, a, b)
            if first > last or not self.g(h, last).positive():
                continue
            if self.g(h, first).positive():
                k = first
            else:
                k = self.outer(h, first, last)
            end = (self.L*k - l.ten*h - l.ln(k+1)*q)
            while k <= last and not end.positive():
                if (self.p*k+h)//q >= 0:
                    hits.append((k, (self.p*k+h)//q, h))
                k += q
                if k <= last:
                    end = self.L*k - l.ten*h - l.ln(k+1)*q
        return hmin, hmax, sorted(hits)

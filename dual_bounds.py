"""Small fixed-point enclosures for the signed dual experiment, integer arithmetic."""
from math import factorial, isqrt
from cert import Logs, Unresolved

BITS = 160
S = 1 << BITS
LOGS = Logs(BITS)


class Ball:
    """Closed interval [lo/S,hi/S] with a common implicit denominator."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = lo
        self.hi = lo if hi is None else hi
        if self.hi < lo:
            raise ValueError("reversed endpoints")

    def __neg__(self):
        return Ball(-self.hi, -self.lo)

    def __add__(self, y):
        if isinstance(y, int):
            return Ball(self.lo + y*S, self.hi + y*S)
        return Ball(self.lo + y.lo, self.hi + y.hi)

    __radd__ = __add__

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return (-self) + y

    def __mul__(self, y):
        a,b = self.lo,self.hi
        if isinstance(y, int):
            return Ball(a*y,b*y) if y >= 0 else Ball(b*y,a*y)
        c,d = y.lo,y.hi
        if a >= 0 and c >= 0:
            return Ball((a*c) >> BITS, -((-b*d) >> BITS))
        vals = a*c,a*d,b*c,b*d
        return Ball(min(vals) >> BITS, -((-max(vals)) >> BITS))

    __rmul__ = __mul__

    def __truediv__(self, y):
        a,b = self.lo,self.hi
        if isinstance(y, int):
            if y <= 0:
                raise ValueError("positive divisor required")
            return Ball(a//y,-((-b)//y))
        if y.lo <= 0:
            raise Unresolved("denominator not certified positive")
        return Ball(a*S//(y.hi if a >= 0 else y.lo),
                    -((-b*S)//(y.lo if b >= 0 else y.hi)))

    def __pow__(self, n):
        if not isinstance(n, int) or n < 0:
            raise ValueError("nonnegative integer exponent required")
        if n == 0:
            return ONE
        if n == 1:
            return self
        den = BITS*(n-1)
        a,b = self.lo**n,self.hi**n
        low = 0 if n % 2 == 0 and self.lo <= 0 <= self.hi else min(a,b)
        return Ball(low >> den, -((-max(a,b)) >> den))

    def sqrt(self):
        if self.lo < 0:
            raise Unresolved("negative square root argument")
        return Ball(isqrt(self.lo*S),isqrt(self.hi*S)+1)

    def floor(self):
        if self.lo//S != self.hi//S:
            raise Unresolved("ambiguous floor")
        return self.lo//S

    def positive(self):
        if self.lo > 0:
            return True
        if self.hi < 0:
            return False
        raise Unresolved("ambiguous sign")

    def packed(self, bits):
        shift = BITS-bits
        return [self.lo >> shift, -((-self.hi) >> shift)]


ZERO = Ball(0)
ONE = Ball(S)
LN2 = Ball(LOGS.two.lo, LOGS.two.hi)
LN10 = Ball(LOGS.ten.lo, LOGS.ten.hi)


def atan_inv(d):
    """Alternating series, including an enclosure of its uncomputed tail."""
    if d < 2:
        raise ValueError("d >= 2 required")
    power, j, out = d,0,ZERO
    while power <= S:
        term = ONE / (power*(2*j+1))
        out = out + term if j % 2 == 0 else out - term
        j += 1
        power *= d*d
    return out + Ball(-1,1)


PI = 16*atan_inv(5)-4*atan_inv(239)


def trig_error():
    # For |x|<=4, recursively bound the integer error in x^j/j!.
    a,b,total = 0,0,0
    for j in range(2,77):
        d = j*(j-1)
        a,b = b,1+(16*a+d-1)//d
        total += b
    # Taylor polynomials through degree 75 for sine and 76 for cosine.
    if 4**76*S >= factorial(76):
        raise ValueError("increase Taylor order for this precision")
    return total+1


TRIG_ERR = trig_error()


def turns(z):
    """Enclose cosine and sine for an angle given in complete turns."""
    n = (z.lo+z.hi+S)//(2*S)
    radians = (z-n)*2*PI
    x = (radians.lo+radians.hi)//2
    if abs(x) > 4*S:
        raise Unresolved("range reduction")
    radius = TRIG_ERR + max(x-radians.lo, radians.hi-x)
    a,b = S,x
    cs,sn = a,b
    factor = -x*x
    for j in range(2,77):
        a,b = b,(a*factor)//((j*(j-1)) << (2*BITS))
        if j % 2:
            sn += b
        else:
            cs += b
    return Ball(cs-radius,cs+radius),Ball(sn-radius,sn+radius)


def log_ratio(n, denominator):
    """Log of a positive integer divided by a positive enclosed real."""
    return Ball(LOGS.ln(n*S,denominator.hi).lo,
                LOGS.ln(n*S,denominator.lo).hi)

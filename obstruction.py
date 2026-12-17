"""Check the six rows in the three-phase obstruction with rational intervals."""
from fractions import Fraction as Q
from math import isqrt, factorial


class Interval:
    def __init__(self, lo, hi=None):
        self.lo, self.hi = Q(lo), Q(hi if hi is not None else lo)
        if self.lo > self.hi:
            raise ValueError("empty interval")

    def __add__(self, other):
        y = interval(other)
        return Interval(self.lo + y.lo, self.hi + y.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        y = interval(other)
        p = [x * z for x in (self.lo, self.hi) for z in (y.lo, y.hi)]
        return Interval(min(p), max(p))

    __rmul__ = __mul__


def interval(x):
    return x if isinstance(x, Interval) else Interval(x)


def root(x):
    if x < 0:
        raise ValueError("negative argument")
    scale = 10**18
    a = isqrt((x * scale**2).__floor__())
    return Interval(Q(a, scale), Q(a+1, scale))


def trig(angle, parity):
    if abs(angle) > 1:
        raise ValueError("angle out of range")
    # Consecutive partial sums of the alternating series.
    a = sum((-1)**i * angle**(2*i+parity) / factorial(2*i+parity) for i in range(7))
    b = a - angle**(14+parity) / factorial(14+parity)
    return Interval(min(a, b), max(a, b))


def point(u, v=0):
    u, v = Q(u, 10**6), Q(v, 10**6)
    return root(1-u*u-Q(4, 3)*v*v), v*root(Q(1, 3)), u, -v


def F(x, y, h=Q(0)):
    w, z, u, v = x
    W, Z, U, V = y
    c, s = trig(h, 0), trig(h, 1)
    k = (2*c + root(Q(5))*s)*Q(1, 3)
    l = (root(Q(5))*c - 2*s)*Q(1, 3)
    return k*(w*W-z*Z)-l*(w*Z+z*W)+u*V+v*U-M


H = Q(139627, 10**6)
M = Q(50000, 30943) - 1
A = point(178800, 101764)
B = point(-165200)
gaps = [F(A, B), -F(A, A, H), -F(B, B, -H)]
data = [
    (381688, 30473, 110763),
    (355993, 150380, 293917),
    (307272, 239773, 500000),
    (239773, 307272, 706083),
    (150380, 355993, 889237),
    (30473, 381688, 1000000),
]
lo = Q(0)
for a, b, end in data:
    hi = Q(end, 10**6)
    if not lo < hi <= 1:
        raise ValueError("invalid subdivision")
    X, Y = point(a), point(b)
    gaps.extend((F(X, Y), -F(A, Y, hi*H), -F(X, A, (1-lo)*H),
                 -F(X, B, -lo*H), -F(B, Y, -(1-hi)*H)))
    lo = hi
if lo != 1 or len(gaps) != 33 or min(g.lo for g in gaps) <= Q(27, 10**6):
    raise ArithmeticError("failed margin check")
print("PASS all 33 signed bounds exceed 27/1000000")

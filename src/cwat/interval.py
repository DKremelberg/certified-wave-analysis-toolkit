"""Exact rational interval arithmetic and outward dyadic bounds."""
from dataclasses import dataclass
from fractions import Fraction
from math import isqrt


def rational(value):
    """Convert integers, Fractions and rational/decimal strings exactly.

    Reject binary floats and booleans; callers must choose their own exact
    representation of measured or rounded data.
    """
    if type(value) is int or isinstance(value, Fraction) or type(value) is str:
        return Fraction(value)
    raise TypeError("use an integer, Fraction, or rational string (not float or bool)")


def precision(bits):
    if type(bits) is not int or not 1 <= bits <= 256:
        raise ValueError("bits must be an integer in [1, 256]")
    return 1 << bits


def ceil_dyadic(x, bits=48):
    x, scale = rational(x), precision(bits)
    return Fraction(-((-x.numerator * scale) // x.denominator), scale)


def sqrt_bounds(x, bits=48):
    """Enclose sqrt(x) using integer square roots; no floating arithmetic."""
    x, scale = rational(x), precision(bits)
    if x < 0:
        raise ValueError("negative radicand")
    n = isqrt(x.numerator * scale**2 // x.denominator)
    lower = Fraction(n, scale)
    return Interval(lower, lower if lower * lower == x else Fraction(n + 1, scale))


def exp_upper(x, bits=48):
    """Rational upper bound on exp(x), x >= 0, by range reduction.

    For 0 <= y <= 1/2, e^y <= 1/(1-y). Repeated squaring preserves
    the upper bound; each rounding is upward. A range limit prevents
    accidental enormous certificates. This is deliberately conservative.
    """
    x = rational(x)
    precision(bits)
    if not 0 <= x <= 1024:
        raise ValueError("exponent outside supported range [0,1024]; split panel")
    if x == 0:
        return Fraction(1)
    k = 0
    while x > Fraction(1, 2):
        x /= 2
        k += 1
    u = ceil_dyadic(1 / (1 - x), bits)
    for _ in range(k):
        u = ceil_dyadic(u * u, bits)
    return u


@dataclass(frozen=True)
class Interval:
    lo: Fraction
    hi: Fraction

    def __post_init__(self):
        object.__setattr__(self, "lo", rational(self.lo))
        object.__setattr__(self, "hi", rational(self.hi))
        if self.lo > self.hi:
            raise ValueError("reversed interval")

    @classmethod
    def point(cls, x):
        x = rational(x)
        return cls(x, x)

    def __add__(self, other):
        other = as_interval(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-as_interval(other))

    def __rsub__(self, other):
        return as_interval(other) - self

    def __mul__(self, other):
        other = as_interval(other)
        products = [a * b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(min(products), max(products))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = as_interval(other)
        if other.lo <= 0 <= other.hi:
            raise ZeroDivisionError("divisor interval contains zero")
        return self * Interval(1 / other.hi, 1 / other.lo)

    def __rtruediv__(self, other):
        return as_interval(other) / self

    def square(self):
        low = 0 if self.lo <= 0 <= self.hi else min(self.lo**2, self.hi**2)
        return Interval(low, max(self.lo**2, self.hi**2))

    def sqrt(self, bits=48):
        return Interval(sqrt_bounds(self.lo, bits).lo, sqrt_bounds(self.hi, bits).hi)

    def intersect(self, other):
        other = as_interval(other)
        return Interval(max(self.lo, other.lo), min(self.hi, other.hi))

    def contains(self, other):
        other = as_interval(other)
        return self.lo <= other.lo <= other.hi <= self.hi

    def decimal(self, digits=12):
        """Outward decimal endpoints as strings, including negative values."""
        if type(digits) is not int or not 0 <= digits <= 100:
            raise ValueError("digits must be an integer in [0,100]")
        scale = 10**digits
        low = self.lo.numerator * scale // self.lo.denominator
        high = -((-self.hi.numerator * scale) // self.hi.denominator)
        def fmt(n):
            s = str(abs(n)).zfill(digits + 1)
            return ("-" if n < 0 else "") + (s[:-digits] + "." + s[-digits:] if digits else s)
        return fmt(low), fmt(high)


def as_interval(x):
    return x if isinstance(x, Interval) else Interval.point(x)

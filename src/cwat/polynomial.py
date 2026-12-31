"""Power-basis polynomials with exact Bernstein range enclosures."""
from dataclasses import dataclass
from fractions import Fraction
from math import comb
from .interval import Interval, rational


@dataclass(frozen=True)
class Polynomial:
    coefficients: tuple

    def __post_init__(self):
        c = [rational(x) for x in self.coefficients]
        if not c:
            raise ValueError("polynomial needs at least one coefficient")
        while len(c) > 1 and not c[-1]:
            c.pop()
        object.__setattr__(self, "coefficients", tuple(c))

    @classmethod
    def constant(cls, x):
        return cls((rational(x),))

    def __add__(self, other):
        other = as_polynomial(other)
        a, b = self.coefficients, other.coefficients
        return Polynomial(tuple((a[k] if k < len(a) else 0) + (b[k] if k < len(b) else 0)
                                for k in range(max(len(a), len(b)))))

    __radd__ = __add__

    def __neg__(self):
        return Polynomial(tuple(-x for x in self.coefficients))

    def __sub__(self, other):
        return self + (-as_polynomial(other))

    def __rsub__(self, other):
        return as_polynomial(other) - self

    def __mul__(self, other):
        other = as_polynomial(other)
        a, b = self.coefficients, other.coefficients
        c = [Fraction(0)] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                c[i+j] += x*y
        return Polynomial(tuple(c))

    __rmul__ = __mul__

    def __truediv__(self, other):
        return self * (1 / rational(other))

    def __call__(self, x):
        x = rational(x)
        y = Fraction(0)
        for c in reversed(self.coefficients):
            y = y*x + c
        return y

    def derivative(self):
        return Polynomial(tuple(k*c for k, c in enumerate(self.coefficients) if k) or (0,))

    def integral(self, lo=0, hi=1):
        lo, hi = rational(lo), rational(hi)
        return sum((c * (hi**(k+1) - lo**(k+1)) / (k+1)
                    for k, c in enumerate(self.coefficients)), Fraction(0))

    def compose_affine(self, lo, hi):
        """Return p(lo+(hi-lo)*x)."""
        lo, hi = rational(lo), rational(hi)
        u = Polynomial((lo, hi-lo))
        out = Polynomial.constant(0)
        for c in reversed(self.coefficients):
            out = out*u + c
        return out

    def range(self, lo=0, hi=1):
        lo, hi = rational(lo), rational(hi)
        if lo > hi:
            raise ValueError("reversed polynomial domain")
        c = self.compose_affine(lo, hi).coefficients
        n = len(c)-1
        b = [sum((c[j]*Fraction(comb(k,j), comb(n,j)) for j in range(k+1)), Fraction(0))
             for k in range(n+1)]
        return Interval(min(b), max(b))


def as_polynomial(x):
    return x if isinstance(x, Polynomial) else Polynomial.constant(x)


def dot(a, b):
    if len(a) != len(b):
        raise ValueError("vector length mismatch")
    return sum((x*y for x, y in zip(a, b)), 0)


def matvec(a, b):
    return tuple(dot(row, b) for row in a)

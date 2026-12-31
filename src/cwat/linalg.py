"""Dense exact linear algebra for small certification problems."""
from fractions import Fraction
from .interval import rational


def matrix(rows, n=None):
    a = tuple(tuple(rational(x) for x in row) for row in rows)
    if n is None:
        n = len(a)
    if n == 0 or len(a) != n or any(len(row) != n for row in a):
        raise ValueError("matrix must be nonempty and square, with matching dimension")
    return a


def symmetric(a):
    return all(a[i][j] == a[j][i] for i in range(len(a)) for j in range(i))


def skew(a):
    return all(a[i][j] == -a[j][i] for i in range(len(a)) for j in range(i+1))


def norm_inf(a):
    return max(sum(abs(x) for x in row) for row in a)


def inverse_spd(a):
    """Exact LDL^T positivity test, followed by triangular solves.

    Positive pivots are necessary and sufficient for a symmetric matrix
    to be positive definite. No floating-point eigensolver is used.
    """
    a = matrix(a)
    n = len(a)
    if not symmetric(a):
        raise ValueError("mass matrix must be symmetric")
    l = [[Fraction(int(i == j)) for j in range(n)] for i in range(n)]
    d = []
    for j in range(n):
        pivot = a[j][j] - sum(l[j][k]**2*d[k] for k in range(j))
        if pivot <= 0:
            raise ValueError("mass matrix is not positive definite")
        d.append(pivot)
        for i in range(j+1,n):
            l[i][j] = (a[i][j] - sum(l[i][k]*l[j][k]*d[k] for k in range(j)))/pivot
    cols = []
    for j in range(n):
        y = []
        for i in range(n):
            y.append(Fraction(int(i == j)) - sum(l[i][k]*y[k] for k in range(i)))
        z = [y[i]/d[i] for i in range(n)]
        x = [Fraction(0)]*n
        for i in reversed(range(n)):
            x[i] = z[i] - sum(l[k][i]*x[k] for k in range(i+1,n))
        cols.append(x)
    inv = tuple(tuple(cols[j][i] for j in range(n)) for i in range(n))
    # The witness is checked using exact arithmetic, even under python -O.
    if any(sum(a[i][k]*inv[k][j] for k in range(n)) != int(i == j)
           for i in range(n) for j in range(n)):
        raise ArithmeticError("inverse identity failed")
    return inv

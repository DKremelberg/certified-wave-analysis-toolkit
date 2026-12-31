"""Convenient midpoint trial histories. These proposals carry no proof status."""
from fractions import Fraction
from .interval import rational, precision
from .polynomial import matvec


def _solve(a,b):
    n=len(b)
    rows=[list(row)+[rhs] for row,rhs in zip(a,b)]
    for j in range(n):
        i=next((i for i in range(j,n) if rows[i][j]),None)
        if i is None:
            raise ValueError("singular midpoint trial system")
        rows[i],rows[j]=rows[j],rows[i]
        p=rows[j][j]
        rows[j]=[v/p for v in rows[j]]
        for i in range(j+1,n):
            p=rows[i][j]
            rows[i]=[v-p*w for v,w in zip(rows[i],rows[j])]
    x=[Fraction(0)]*n
    for i in reversed(range(n)):
        x[i]=rows[i][-1]-sum(rows[i][j]*x[j] for j in range(i+1,n))
    return tuple(x)


def _combine(a,b,k):
    return tuple(tuple(x+k*y for x,y in zip(i,j)) for i,j in zip(a,b))


def _mid(a,b):
    return tuple(tuple((x+y)/2 for x,y in zip(i,j)) for i,j in zip(a,b))


def midpoint_trials(panels, initial, *, bits=40):
    """Generate dyadic-rounded continuous primal and adjoint trials.

    Midpoint steps use the conservative mass equation. Certification must
    be performed separately by certify(), even for these generated trials.
    """
    scale=precision(bits)
    panels=tuple(panels)
    if not panels:
        raise ValueError("at least one panel required")
    n=len(panels[0].mass_left)
    initial=tuple(rational(x) for x in initial)
    if len(initial)!=n or any(len(p.mass_left)!=n for p in panels):
        raise ValueError("dimension mismatch")
    def quantize(v):
        return tuple(Fraction(round(x*scale),scale) for x in v)
    z=[initial]
    for p in panels:
        j=_mid(p.skew_left,p.skew_right)
        h=p.duration
        rhs=matvec(_combine(p.mass_left,j,h/2),z[-1])
        rhs=tuple(x+h*f(Fraction(1,2)) for x,f in zip(rhs,p.forcing))
        z.append(quantize(_solve(_combine(p.mass_right,j,-h/2),rhs)))
    lam=[(Fraction(0),)*n]
    for p in reversed(panels):
        m,j=_mid(p.mass_left,p.mass_right),_mid(p.skew_left,p.skew_right)
        h=p.duration
        rhs=matvec(_combine(m,j,-h/2),lam[-1])
        rhs=tuple(x+h*f(Fraction(1,2)) for x,f in zip(rhs,p.goal))
        lam.append(quantize(_solve(_combine(m,j,h/2),rhs)))
    return tuple(z),tuple(reversed(lam))

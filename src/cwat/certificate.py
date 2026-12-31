"""A posteriori certificates for finite conservative linear wave systems.

The continuous time equation on each panel is (M z)' = J z + F.
M is affine, symmetric positive definite and continuous across panels;
J is affine and skew-symmetric; F and goal coefficients are polynomials.
All data and piecewise-affine trial histories are exact rationals.
"""
from dataclasses import dataclass
from fractions import Fraction
from .interval import Interval, rational, sqrt_bounds, exp_upper, ceil_dyadic, precision
from .polynomial import Polynomial, dot, matvec
from .linalg import matrix, inverse_spd, skew, norm_inf


def _polys(values, n):
    if len(values) != n:
        raise ValueError("polynomial vector length mismatch")
    return tuple(p if isinstance(p, Polynomial) else Polynomial(tuple(p)) for p in values)


def _affine(a, b):
    return Polynomial((a, b-a))


def _affine_matrix(a, b):
    return tuple(tuple(_affine(x,y) for x,y in zip(i,j)) for i,j in zip(a,b))


def _history(values, count, n):
    if len(values) != count or any(len(v) != n for v in values):
        raise ValueError("history must have one matching vector at each knot")
    return tuple(tuple(rational(x) for x in v) for v in values)


@dataclass(frozen=True)
class Panel:
    duration: Fraction
    mass_left: tuple
    mass_right: tuple
    skew_left: tuple
    skew_right: tuple
    forcing: tuple
    goal: tuple

    def __post_init__(self):
        h = rational(self.duration)
        if h <= 0:
            raise ValueError("panel duration must be strictly positive")
        object.__setattr__(self, "duration", h)
        m = matrix(self.mass_left)
        n = len(m)
        object.__setattr__(self, "mass_left", m)
        for name in ("mass_right", "skew_left", "skew_right"):
            object.__setattr__(self, name, matrix(getattr(self, name), n))
        for name in ("skew_left", "skew_right"):
            if not skew(getattr(self, name)):
                raise ValueError("coupling matrix must be exactly skew-symmetric")
        for name in ("forcing", "goal"):
            object.__setattr__(self, name, _polys(getattr(self, name), n))


@dataclass(frozen=True)
class PanelBound:
    mass_floor: Fraction
    growth_rate: Fraction
    primal_dual_norm: Fraction
    adjoint_dual_norm: Fraction
    final_error_energy: Fraction
    remainder: Fraction


@dataclass(frozen=True)
class Certificate:
    trial: Fraction
    correction: Fraction
    remainder: Fraction
    goal_interval: Interval
    forward_interval: Interval
    final_error_energy: Fraction
    panels: tuple


def _norm_poly(v, inv, mu):
    if inv is None:
        return dot(v,v) / mu
    return dot(v, matvec(inv,v))


def _upper_norm(p, lo, hi, bits):
    upper = p.range(lo, hi).hi
    if upper < 0:
        raise ArithmeticError("negative upper bound for squared norm")
    return sqrt_bounds(upper,bits).hi


def certify(panels, initial, primal, adjoint, *, subdivisions=4, bits=48):
    """Return an exact enclosure of integral a(t)^T z(t) dt.

    Inputs: sequence of Panel; exact initial vector; continuous affine
    primal/adjoint histories (one vector per knot). Initial primal must
    equal initial data; terminal adjoint must be zero. The verifier checks
    positive mass, skew coupling and mass joins, and independently computes
    all residuals. Coefficients within each panel use x in [0,1], not t.

    This certificate applies to the specified finite ODE only. It does not
    establish PDE error, mesh convergence or continuum causality.
    """
    precision(bits)
    if type(subdivisions) is not int or not 1 <= subdivisions <= 4096:
        raise ValueError("subdivisions must be an integer in [1,4096]")
    panels = tuple(panels)
    if not panels or any(not isinstance(p,Panel) for p in panels):
        raise ValueError("at least one Panel is required")
    n = len(panels[0].mass_left)
    initial = tuple(rational(x) for x in initial)
    z = _history(primal,len(panels)+1,n)
    lam = _history(adjoint,len(panels)+1,n)
    if initial != z[0] or any(lam[-1]):
        raise ValueError("primal initial value and zero terminal adjoint required")
    if any(len(p.mass_left)!=n for p in panels):
        raise ValueError("dimension must remain fixed")
    if any(p.mass_right!=q.mass_left for p,q in zip(panels,panels[1:])):
        raise ValueError("mass must be continuous at each join")
    E = rem = direct = trial = corr = Fraction(0)
    rows = []
    inverses = {}
    for k,p in enumerate(panels):
        h=p.duration
        for a in (p.mass_left,p.mass_right):
            if a not in inverses:
                inverses[a]=inverse_spd(a)
        mu=min(1/norm_inf(inverses[a]) for a in (p.mass_left,p.mass_right))
        inv=inverses[p.mass_left] if p.mass_left==p.mass_right else None
        md=tuple(tuple((b-a)/h for a,b in zip(i,j)) for i,j in zip(p.mass_left,p.mass_right))
        theta=norm_inf(md)/(2*mu)
        M=_affine_matrix(p.mass_left,p.mass_right)
        J=_affine_matrix(p.skew_left,p.skew_right)
        Z=tuple(_affine(a,b) for a,b in zip(z[k],z[k+1]))
        L=tuple(_affine(a,b) for a,b in zip(lam[k],lam[k+1]))
        mz=matvec(M,Z); jz=matvec(J,Z)
        ml=matvec(M,tuple(x.derivative()/h for x in L)); jl=matvec(J,L)
        r=tuple(a.derivative()/h-b-c for a,b,c in zip(mz,jz,p.forcing))
        d=tuple(-a+b-c for a,b,c in zip(ml,jl,p.goal))
        trial += h*dot(p.goal,Z).integral()
        corr -= h*dot(L,r).integral()
        rp,dp,ap=(_norm_poly(v,inv,mu) for v in (r,d,p.goal))
        local=Rmax=Dmax=Fraction(0)
        dt=h/subdivisions
        growth=exp_upper(theta*dt,bits)
        for j in range(subdivisions):
            lo,hi=Fraction(j,subdivisions),Fraction(j+1,subdivisions)
            R=_upper_norm(rp,lo,hi,bits)
            D=_upper_norm(dp,lo,hi,bits)
            A=_upper_norm(ap,lo,hi,bits)
            # E(s) <= growth*(E_start+s*R), for 0<=s<=dt.
            integral_E=growth*(dt*E+R*dt**2/2)
            local += D*integral_E
            direct += A*integral_E
            E=ceil_dyadic(growth*(E+dt*R),bits)
            Rmax,Dmax=max(Rmax,R),max(Dmax,D)
        rem+=local
        rows.append(PanelBound(mu,theta,Rmax,Dmax,E,local))
    centered=trial+corr
    goal_interval=Interval(centered-rem,centered+rem)
    forward=Interval(trial-direct,trial+direct)
    # A disagreement would be a certificate failure, not something to mask.
    if goal_interval.hi<forward.lo or forward.hi<goal_interval.lo:
        raise ArithmeticError("forward and adjoint certificates do not intersect")
    return Certificate(trial,corr,rem,goal_interval.intersect(forward),forward,E,tuple(rows))

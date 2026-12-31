"""Manufactured polynomial solution with a positive affine time-varying mass."""
from fractions import Fraction as Q
from cwat import Panel, Polynomial, certify
from cwat.polynomial import matvec
from cwat.proposal import midpoint_trials


def make_problem(steps=32):
    # Exact solution z=(t^2, t-t^2), M=diag(1+t,2-t/2), J=[[0,1],[-1,0]].
    # Goal integral of z[0]+z[1] = 1/2.
    J=((0,1),(-1,0))
    p=[]
    def mass(t):return ((1+t,0),(0,2-t/2))
    for k in range(steps):
        lo,hi=Q(k,steps),Q(k+1,steps)
        t=Polynomial((lo,hi-lo))
        z=(t*t,t-t*t)
        m=(1+t,2-t/2)
        f=tuple((m[i]*z[i]).derivative()/(hi-lo)-j for i,j in enumerate(matvec(J,z)))
        p.append(Panel(hi-lo,mass(lo),mass(hi),J,J,f,((1,),(1,))))
    z0=(0,0)
    z,l=midpoint_trials(p,z0)
    return p,z0,z,l


if __name__=='__main__':
    c=certify(*make_problem())
    if not c.goal_interval.contains(Q(1,2)):
        raise ArithmeticError('known exact objective not enclosed')
    print('Certified variable-mass objective:',c.goal_interval.decimal(12))
    print('Exact objective: 1/2')

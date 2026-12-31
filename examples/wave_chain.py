"""A three-node discrete acoustic chain with an independent exact series check."""
from fractions import Fraction as Q
from math import factorial
from cwat import Panel, certify, Interval
from cwat.proposal import midpoint_trials
from cwat.polynomial import matvec
from cwat.io import problem_dict, compute
import json
import argparse
from pathlib import Path


def make_problem(steps=64):
    # (velocity_1, velocity_2, velocity_3, flux_1, flux_2)
    # A first-order lossless chain with reflecting end conditions.
    n=5
    M=tuple(tuple(int(i==j) for j in range(n)) for i in range(n))
    D=((-1,0),(1,-1),(0,1))
    J=[[0]*n for _ in range(n)]
    for i in range(3):
        for j in range(2):
            J[i][3+j]=D[i][j]
            J[3+j][i]=-D[i][j]
    z0=(1,0,0,0,0)
    a=((0,),(0,),(1,),(0,),(0,))
    panels=[Panel(Q(1,steps),M,M,J,J,((0,),)*n,a) for _ in range(steps)]
    z,l=midpoint_trials(panels,z0)
    return panels,z0,z,l,J


def independent_series(J,z0,degree=36):
    # integral_0^1 (exp(tJ)z0)_2 dt = sum (J^k z0)_2/(k+1)!
    # ||J||_infinity=2. Bound remainder by geometric comparison of terms.
    x=tuple(Q(v) for v in z0)
    total=Q(0)
    for k in range(degree+1):
        total+=x[2]/factorial(k+1)
        x=matvec(J,x)
    tail=Q(2**(degree+1),factorial(degree+2))/(1-Q(2,degree+3))
    return Interval(total-tail,total+tail)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--write-problem',type=Path)
    args=parser.parse_args()
    p,z0,z,l,J=make_problem()
    c=certify(p,z0,z,l)
    reference=independent_series(J,z0)
    if not c.goal_interval.contains(reference):
        raise ArithmeticError('independent analytic series not enclosed')
    print('Goal-oriented enclosure:',c.goal_interval.decimal(12))
    print('Forward-only enclosure: ',c.forward_interval.decimal(12))
    print('Independent series:     ',reference.decimal(12))
    if args.write_problem:
        args.write_problem.write_text(json.dumps(problem_dict(p,z0,z,l),indent=2)+'\n')


if __name__=='__main__':
    main()

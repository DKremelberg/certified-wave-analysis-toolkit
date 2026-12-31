import unittest
from fractions import Fraction as Q
from random import Random
from cwat import Panel, Polynomial, certify, Interval
from cwat.linalg import inverse_spd
from cwat.proposal import midpoint_trials
from cwat.polynomial import matvec


def scalar(m0=1,m1=1,f=(1,),g=(1,),h=1):
    return Panel(h,((m0,),),((m1,),),((0,),),((0,),),(f,),(g,))


class CertificateTests(unittest.TestCase):
    def test_exact_primal(self):
        c=certify([scalar()],(0,),[(0,),(1,)],[(0,),(0,)])
        self.assertEqual(c.goal_interval,Interval.point(Q(1,2)))
        self.assertEqual(c.final_error_energy,0)

    def test_exact_adjoint_recovers_bad_primal(self):
        c=certify([scalar()],(0,),[(0,),(0,)],[(1,),(0,)])
        self.assertEqual(c.correction,Q(1,2))
        self.assertEqual(c.remainder,0)
        self.assertEqual(c.goal_interval,Interval.point(Q(1,2)))

    def test_bad_both_trials_still_encloses(self):
        c=certify([scalar()],(0,),[(0,),(5,)],[(3,),(0,)])
        self.assertTrue(c.goal_interval.contains(Q(1,2)))

    def test_mass_derivative_is_not_omitted(self):
        c=certify([scalar(1,2,(1,2))],(0,),[(0,),(1,)],[(0,),(0,)])
        self.assertEqual(c.goal_interval,Interval.point(Q(1,2)))

    def test_varying_mass_nonpolynomial_solution(self):
        # (1+t)z=1, hence integral (1+t)z=1.
        p=scalar(1,2,(0,),(1,1))
        c=certify([p],(1,),[(1,),(Q(1,2),)],[(1,),(0,)])
        self.assertTrue(c.goal_interval.contains(1))

    def test_time_ordered_bound(self):
        # z'=1 for two panels, z(0)=0. integral z dt=2.
        p=[scalar(),scalar()]
        c=certify(p,(0,),[(0,),(0,),(0,)],[(0,),(0,),(0,)],subdivisions=1)
        self.assertEqual(c.remainder,2)
        self.assertEqual(c.final_error_energy,2)
        self.assertTrue(c.goal_interval.contains(2))

    def test_rational_midpoint(self):
        p=[scalar(),scalar()]
        z,l=midpoint_trials(p,(0,))
        self.assertEqual(z,((0,),(1,),(2,)))
        self.assertEqual(l,((2,),(1,),(0,)))
        self.assertEqual(certify(p,(0,),z,l).goal_interval,Interval.point(2))

    def test_jump_in_forcing_allowed(self):
        p=[scalar(f=(1,)),scalar(f=(-1,))]
        z,l=midpoint_trials(p,(0,))
        self.assertEqual(certify(p,(0,),z,l).goal_interval,Interval.point(1))

    def test_manufactured_offdiagonal_affine_mass_and_skew(self):
        rng=Random(13)
        for _ in range(12):
            z=tuple(Polynomial(tuple(Q(rng.randrange(-3,4),4) for _ in range(3))) for _ in range(2))
            m0=((2,Q(1,4)),(Q(1,4),3));m1=((3,Q(-1,5)),(Q(-1,5),2))
            j0=((0,1),(-1,0));j1=((0,-2),(2,0))
            M=tuple(tuple(Polynomial((a,b-a)) for a,b in zip(i,j)) for i,j in zip(m0,m1))
            J=tuple(tuple(Polynomial((a,b-a)) for a,b in zip(i,j)) for i,j in zip(j0,j1))
            h=Q(2,3)
            f=tuple(a.derivative()/h-b for a,b in zip(matvec(M,z),matvec(J,z)))
            g=(Polynomial((1,1)),Polynomial((2,-1)))
            p=Panel(h,m0,m1,j0,j1,f,g)
            z0=tuple(v(0) for v in z)
            trial=[z0,tuple(v(1) for v in z)]
            adjoint=[(Q(1,2),Q(-1,5)),(0,0)]
            exact=h*sum((a*b).integral() for a,b in zip(g,z))
            c=certify([p],z0,trial,adjoint)
            self.assertTrue(c.goal_interval.contains(exact))

    def test_non_skew(self):
        with self.assertRaises(ValueError):Panel(1,((1,),),((1,),),((1,),),((0,),),((0,),),((1,),))

    def test_zero_mass(self):
        with self.assertRaises(ValueError):certify([scalar(0,1)],(0,),[(0,),(1,)],[(1,),(0,)])

    def test_indefinite_mass(self):
        with self.assertRaises(ValueError):inverse_spd(((1,2),(2,1)))

    def test_asymmetric_mass(self):
        with self.assertRaises(ValueError):inverse_spd(((2,1),(0,2)))

    def test_invalid_mass_endpoint(self):
        with self.assertRaises(ValueError):certify([scalar(1,-1)],(0,),[(0,),(1,)],[(1,),(0,)])

    def test_mass_join(self):
        with self.assertRaises(ValueError):certify([scalar(),scalar(2,2)],(0,),[(0,),(1,),(2,)],[(1,),(1,),(0,)])

    def test_initial_boundary(self):
        with self.assertRaises(ValueError):certify([scalar()],(0,),[(1,),(1,)],[(1,),(0,)])

    def test_terminal_boundary(self):
        with self.assertRaises(ValueError):certify([scalar()],(0,),[(0,),(1,)],[(1,),(1,)])

    def test_history_length(self):
        with self.assertRaises(ValueError):certify([scalar()],(0,),[(0,)],[(1,),(0,)])

    def test_history_dimension(self):
        with self.assertRaises(ValueError):certify([scalar()],(0,),[(0,0),(1,)],[(1,),(0,)])

    def test_duration(self):
        for h in (0,-1):
            with self.assertRaises(ValueError):scalar(h=h)

    def test_dimension(self):
        with self.assertRaises(ValueError):Panel(1,((1,),),((1,0),(0,1)),((0,),),((0,),),((0,),),((1,),))

    def test_subdivisions(self):
        for s in (0,True,4097,1.5):
            with self.assertRaises(ValueError):certify([scalar()],(0,),[(0,),(1,)],[(1,),(0,)],subdivisions=s)

    def test_empty_panels(self):
        with self.assertRaises(ValueError):certify([],(),[],[])

    def test_inverse_rational(self):
        self.assertEqual(inverse_spd(((2,1),(1,2))),((Q(2,3),Q(-1,3)),(Q(-1,3),Q(2,3))))

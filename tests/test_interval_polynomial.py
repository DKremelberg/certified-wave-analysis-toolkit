import unittest
from fractions import Fraction as Q
from random import Random
from math import factorial
from cwat import Interval, Polynomial, rational, sqrt_bounds
from cwat.interval import ceil_dyadic, exp_upper


class IntervalTests(unittest.TestCase):
    def test_exact_strings(self):
        self.assertEqual(rational('0.125'), Q(1,8))
        self.assertEqual(rational('-2/3'), Q(-2,3))

    def test_float_bool_rejected(self):
        for x in (0.1,True,False,None):
            with self.assertRaises(TypeError):rational(x)

    def test_reversed(self):
        with self.assertRaises(ValueError):Interval(2,1)

    def test_sum_sub(self):
        a,b=Interval(-2,3),Interval(1,4)
        self.assertEqual(a+b,Interval(-1,7))
        self.assertEqual(a-b,Interval(-6,2))
        self.assertEqual(1-a,Interval(-2,3))

    def test_product(self):
        self.assertEqual(Interval(-2,3)*Interval(-4,5),Interval(-12,15))
        self.assertEqual(-2*Interval(-2,3),Interval(-6,4))

    def test_division(self):
        self.assertEqual(Interval(1,2)/Interval(-4,-2),Interval(-1,Q(-1,4)))
        self.assertEqual(2/Interval(2,4),Interval(Q(1,2),1))

    def test_zero_divisor(self):
        for b in (Interval(-1,1),Interval(0,1),Interval(-1,0),Interval(0,0)):
            with self.assertRaises(ZeroDivisionError):Interval(1,2)/b

    def test_squares(self):
        self.assertEqual(Interval(-3,2).square(),Interval(0,9))
        self.assertEqual(Interval(-3,-2).square(),Interval(4,9))

    def test_sqrt_exact(self):
        self.assertEqual(sqrt_bounds(Q(9,16)),Interval.point(Q(3,4)))
        self.assertEqual(sqrt_bounds(0),Interval.point(0))

    def test_sqrt_random_integer_witness(self):
        rng=Random(17)
        for _ in range(100):
            x=Q(rng.randrange(100000),rng.randrange(1,10000))
            s=sqrt_bounds(x,24)
            self.assertLessEqual(s.lo*s.lo,x)
            self.assertGreaterEqual(s.hi*s.hi,x)
            self.assertLessEqual(s.hi-s.lo,Q(1,2**24))

    def test_negative_sqrt(self):
        with self.assertRaises(ValueError):sqrt_bounds(-1)

    def test_outward_round(self):
        for x in (Q(-1,3),Q(1,3),Q(-1),Q(7,8)):
            u=ceil_dyadic(x,8)
            self.assertGreaterEqual(u,x)
            self.assertLess(u-x,Q(1,256))

    def test_decimal_negative(self):
        self.assertEqual(Interval(Q(-1,3),Q(2,3)).decimal(3),('-0.334','0.667'))
        self.assertEqual(Interval(Q(-1,3),Q(2,3)).decimal(0),('-1','1'))

    def test_intersection(self):
        self.assertEqual(Interval(-2,3).intersect(Interval(2,4)),Interval(2,3))
        with self.assertRaises(ValueError):Interval(0,1).intersect(Interval(2,3))

    def test_exp_independent_series(self):
        for x in (Q(0),Q(1,10),Q(1,2),Q(1),Q(3),Q(8)):
            n=64
            s=sum((x**k/factorial(k) for k in range(n+1)),Q(0))
            upper=s+x**(n+1)/factorial(n+1)/(1-x/Q(n+2))
            self.assertGreaterEqual(exp_upper(x),upper)

    def test_bad_precision(self):
        for b in (0,257,True,1.5):
            with self.assertRaises(ValueError):sqrt_bounds(2,b)

    def test_exp_range(self):
        for x in (-1,1025):
            with self.assertRaises(ValueError):exp_upper(x)


class PolynomialTests(unittest.TestCase):
    def test_algebra(self):
        p=Polynomial((1,2,3));q=Polynomial((-1,1))
        self.assertEqual((p*q).coefficients,(-1,-1,-1,3))
        self.assertEqual((p-p).coefficients,(0,))
        self.assertEqual(p.derivative().coefficients,(2,6))
        self.assertEqual(p.integral(),3)

    def test_bernstein_range(self):
        p=Polynomial((0,1,-1))
        self.assertEqual(p.range(),Interval(0,Q(1,2)))
        self.assertEqual(p.range(0,Q(1,2)),Interval(0,Q(1,4)))

    def test_ranges_random_exact_points(self):
        rng=Random(99)
        for _ in range(60):
            p=Polynomial(tuple(Q(rng.randrange(-8,9),rng.randrange(1,5)) for _ in range(rng.randrange(1,8))))
            lo=Q(rng.randrange(-5,0),7);hi=Q(rng.randrange(1,6),7)
            bounds=p.range(lo,hi)
            for k in range(21):
                self.assertTrue(bounds.contains(p(lo+(hi-lo)*Q(k,20))))

    def test_degenerate_and_reversed_domain(self):
        p=Polynomial((1,2,3))
        self.assertEqual(p.range(Q(1,2),Q(1,2)),Interval.point(Q(11,4)))
        with self.assertRaises(ValueError):p.range(2,1)

    def test_float_rejected(self):
        with self.assertRaises(TypeError):Polynomial((1,0.1))

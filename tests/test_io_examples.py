import copy
import json
import tempfile
import subprocess
import sys
import unittest
from pathlib import Path
from fractions import Fraction as Q
from cwat import Panel, certify
from cwat.io import read_json, compute, verify, problem_dict
from cwat.proposal import midpoint_trials

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'examples'))
from wave_chain import make_problem, independent_series
from variable_mass import make_problem as variable_problem


class IOTests(unittest.TestCase):
    def setUp(self):
        p=[Panel(1,((1,),),((1,),),((0,),),((0,),),((1,),),((1,),))]
        z,l=midpoint_trials(p,(0,))
        self.p=problem_dict(p,(0,),z,l)
        self.c=compute(self.p)

    def test_serialization_rejects_float_and_bool(self):
        p=[Panel(1,((1,),),((1,),),((0,),),((0,),),((1,),),((1,),))]
        for invalid in (0.1, True):
            with self.assertRaises(TypeError):
                problem_dict(p,(invalid,),[(0,),(1,)],[(1,),(0,)])

    def test_roundtrip(self):
        self.assertTrue(verify(self.p,self.c))

    def test_mutated_results_and_metadata(self):
        for key,value in [('goal_interval',['0','0']),('trial','17'),('signed_correction','1'),
                          ('remainder_upper','2'),('input_sha256','0'*64),('panel_bounds',[]),
                          ('goal_interval_decimal',['0','0']),('final_error_energy','9'),
                          ('forward_interval',['5','6']),('schema','bad')]:
            bad=copy.deepcopy(self.c);bad[key]=value
            with self.assertRaises(ValueError):verify(self.p,bad)

    def test_mutated_input_with_new_hash(self):
        bad=copy.deepcopy(self.p);bad['panels'][0]['forcing']=[['2']]
        fake=copy.deepcopy(self.c);fake['input_sha256']=compute(bad)['input_sha256']
        with self.assertRaises(ValueError):verify(bad,fake)

    def test_extra_keys(self):
        bad=dict(self.p,unknown=1)
        with self.assertRaises(ValueError):compute(bad)

    def test_json_rejections(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'x.json'
            for data in ['{"x":1,"x":2}','{"x":0.1}','{"x":NaN}','{"x":Infinity}']:
                p.write_text(data)
                with self.assertRaises(ValueError):read_json(p)

    def test_cli_and_optimized_rejection(self):
        with tempfile.TemporaryDirectory() as d:
            p,c=Path(d)/'p.json',Path(d)/'c.json'
            p.write_text(json.dumps(self.p));c.write_text(json.dumps(self.c))
            cmd=[sys.executable,'-m','cwat','verify',str(p),str(c)]
            self.assertEqual(subprocess.run(cmd,capture_output=True).returncode,0)
            bad=dict(self.c,remainder_upper='-1');c.write_text(json.dumps(bad))
            self.assertNotEqual(subprocess.run(cmd,capture_output=True).returncode,0)
            self.assertNotEqual(subprocess.run([sys.executable,'-O']+cmd[1:],capture_output=True).returncode,0)

    def test_example_wave_chain(self):
        p,z0,z,l,J=make_problem(32)
        c=certify(p,z0,z,l)
        self.assertTrue(c.goal_interval.contains(independent_series(J,z0)))
        self.assertLess(c.goal_interval.hi-c.goal_interval.lo,(c.forward_interval.hi-c.forward_interval.lo)/10)

    def test_example_variable_mass(self):
        c=certify(*variable_problem(16))
        self.assertTrue(c.goal_interval.contains(Q(1,2)))

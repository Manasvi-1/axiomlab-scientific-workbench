import copy
from fractions import Fraction as F
import json
from pathlib import Path
import random
import unittest
from axiomlab.core import (calculate, InputError, MissingInput, ProvenanceError,
                           rational, Q, classify_exception)
from axiomlab.runtime import execute,read_json,replay

ROOT=Path(__file__).resolve().parents[1]
def example(name):return json.loads((ROOT/'examples'/f'{name}.json').read_text())


class ArithmeticTests(unittest.TestCase):
    def test_exact_decimal(self):self.assertEqual(rational('0.1'),F(1,10))
    def test_float_refused(self):
        with self.assertRaises(InputError):rational(0.1)
    def test_bool_refused(self):
        with self.assertRaises(InputError):rational(True)
    def test_nonfinite_refused(self):
        for s in ['nan','inf','-inf','1/0','1e9999999']:
            with self.subTest(s=s),self.assertRaises(InputError):rational(s)
    def test_oversized_input(self):
        with self.assertRaises(InputError):rational('1'*65)
    def test_complex_division(self):self.assertEqual(Q(F(1),F(2))/Q(F(3),F(4)),Q(F(11,25),F(2,25)))
    def test_unknown_field_refused(self):
        spec=example('root');spec['candidate']='999'
        with self.assertRaises(InputError):calculate(spec)
    def test_duplicate_json_key(self):
        with self.assertRaises(InputError):read_json('{"tool":"a","tool":"b"}')
    def test_json_nan(self):
        with self.assertRaises(InputError):read_json('{"v":NaN}')


class IntegralTests(unittest.TestCase):
    def test_known_complex_integral(self):
        r=calculate(example('integral'));self.assertEqual(r['status'],'VERIFIED')
        self.assertEqual(r['result']['value'],{'re':'5/2','im':'2'})
    def test_imaginary_mismatch(self):self.assertEqual(calculate(example('rejected_imaginary'))['status'],'REJECTED')
    def test_real_mismatch(self):
        s=example('integral');s['candidate']={'re':'3','im':'2'}
        self.assertEqual(calculate(s)['status'],'REJECTED')
    def test_reverse_bounds(self):
        s=example('integral');s['lower'],s['upper']=s['upper'],s['lower']
        self.assertEqual(calculate(s)['result']['value'],{'re':'-5/2','im':'-2'})
    def test_zero_width(self):
        s=example('integral');s['upper']='0'
        self.assertEqual(calculate(s)['result']['value'],{'re':'0','im':'0'})
    def test_known_monomial_integrals(self):
        # Closed-form expected values for x^n on [0,1], not a mirror of quadrature.
        for degree in range(13):
            with self.subTest(degree=degree):
                r=calculate({'tool':'integrate_polynomial','coefficients':['0']*degree+['1'],'lower':'0','upper':'1'})
                self.assertEqual(r['status'],'VERIFIED');self.assertEqual(r['result']['value']['re'],str(F(1,degree+1)))
    def test_odd_polynomial_symmetry(self):
        self.assertEqual(calculate({'tool':'integrate_polynomial','coefficients':['0','7','0','-3'],'lower':'-4','upper':'4'})['result']['value']['re'],'0')


class LinearTests(unittest.TestCase):
    def test_known_solution(self):self.assertEqual(calculate(example('linear'))['result']['solution'],[{'re':'1','im':'0'},{'re':'-1','im':'0'}])
    def test_singular_refused(self):
        with self.assertRaises(InputError):calculate({'tool':'solve_linear','matrix':[['1','2'],['2','4']],'rhs':['1','2']})
    def test_complex_known_solution(self):
        r=calculate({'tool':'solve_linear','matrix':[[{'re':'1','im':'1'}]],'rhs':[{'re':'0','im':'2'}]})
        self.assertEqual(r['result']['solution'],[{'re':'1','im':'1'}]);self.assertEqual(r['status'],'VERIFIED')
    def test_candidate_wrong_imaginary(self):
        s=example('linear');s['candidate']=[{'re':'1','im':'1'},'-1']
        self.assertEqual(calculate(s)['status'],'REJECTED')
    def test_seeded_planted_solutions(self):
        rng=random.Random(174)
        for n in range(1,7):
            # Strictly diagonally dominant integer matrices, with known planted x.
            a=[[rng.randint(-3,3) for _ in range(n)] for _ in range(n)]
            for i in range(n):a[i][i]=sum(abs(v) for v in a[i])+1
            x=[rng.randint(-9,9) for _ in range(n)];b=[sum(v*t for v,t in zip(row,x)) for row in a]
            with self.subTest(n=n):
                r=calculate({'tool':'solve_linear','matrix':a,'rhs':b})
                self.assertEqual(r['result']['solution'],[{'re':str(v),'im':'0'} for v in x]);self.assertEqual(r['status'],'VERIFIED')


class FitTests(unittest.TestCase):
    def test_known_fit(self):self.assertEqual(calculate(example('fit'))['result']['coefficients'],[{'re':'3','im':'0'},{'re':'2','im':'0'}])
    def test_complex_holdout_regression(self):
        s=example('fit');s['heldout'][0]['y']={'re':'7','im':'8'}
        self.assertEqual(calculate(s)['status'],'REJECTED')
    def test_noisy_real_holdout(self):
        s=example('fit');s['heldout'][0]['y']='7.00000000000000000001'
        self.assertEqual(calculate(s)['status'],'REJECTED')
    def test_shared_ancestor_refused(self):
        s=example('fit');s['parents']={'fit-a':['parent'],'check-b':['parent']}
        with self.assertRaises(ProvenanceError):calculate(s)
    def test_transitive_ancestor_refused(self):
        s=example('fit');s['parents']={'fit-a':['p1'],'p1':['root'],'check-b':['root']}
        with self.assertRaises(ProvenanceError):calculate(s)
    def test_cycle_refused(self):
        s=example('fit');s['parents']={'a':['b'],'b':['a']}
        with self.assertRaises(ProvenanceError):calculate(s)
    def test_numeric_coordinate_alias_refused(self):
        s=example('fit');s['heldout'][0]['x']='0.0'
        with self.assertRaises(ProvenanceError):calculate(s)
    def test_reused_source_refused(self):
        s=example('fit');s['heldout'][0]['source']='fit-a'
        with self.assertRaises(ProvenanceError):calculate(s)
    def test_empty_checks_refused(self):
        s=example('fit');s['heldout']=[]
        with self.assertRaises(InputError):calculate(s)


class RootTests(unittest.TestCase):
    def test_sqrt2_enclosure(self):
        r=calculate(example('root'));lo=F(r['result']['lower']);hi=F(r['result']['upper'])
        self.assertLess(lo*lo,2);self.assertGreater(hi*hi,2);self.assertLessEqual(hi-lo,F(1,2**48))
    def test_endpoint_root(self):
        s=example('root');s['coefficients']=['-1','1'];r=calculate(s)
        self.assertEqual(r['result']['lower'],'1');self.assertEqual(r['result']['width'],'0')
    def test_midpoint_root(self):
        r=calculate({'tool':'root_bracket','coefficients':['-3','2'],'lower':'1','upper':'2'})
        self.assertEqual(r['result']['lower'],'3/2');self.assertEqual(r['result']['width'],'0')
    def test_no_sign_change_refused(self):
        s=example('root');s['coefficients']=['1','0','1']
        with self.assertRaises(InputError):calculate(s)
    def test_zero_polynomial_refused(self):
        s=example('root');s['coefficients']=['0']
        with self.assertRaises(InputError):calculate(s)
    def test_iteration_bound(self):
        s=example('root');s['steps']=1000000
        with self.assertRaises(InputError):calculate(s)


class RuntimeTests(unittest.TestCase):
    def test_error_classification(self):
        for exc,label in [(RuntimeError('unexpected'),'ERROR'),(MissingInput('data'),'MISSING_INPUT'),(ModuleNotFoundError('module'),'MISSING_DEPENDENCY'),(InputError('invalid'),'INPUT_ERROR')]:
            with self.subTest(label=label):self.assertEqual(classify_exception(exc),label)
    def test_actual_worker_missing_input(self):self.assertEqual(execute({'tool':'solve_linear'})['status'],'MISSING_INPUT')
    def test_actual_worker_timeout(self):self.assertEqual(execute(example('integral'),timeout=0.000001)['status'],'TIMEOUT')
    def test_replay(self):
        spec=example('linear');self.assertTrue(replay({'request':spec,'report':execute(spec)})['reproduced'])
    def test_replay_input_tampering(self):
        spec=example('linear');report=execute(spec);spec['rhs']=['3','4']
        self.assertFalse(replay({'request':spec,'report':report})['reproduced'])
    def test_replay_result_tampering(self):
        spec=example('linear');report=execute(spec);report['result']['solution'][0]['re']='900'
        self.assertFalse(replay({'request':spec,'report':report})['reproduced'])
    def test_replay_wrong_code_version(self):
        spec=example('linear');report=execute(spec);report['implementation']['sha256']='bad'
        self.assertFalse(replay({'request':spec,'report':report})['reproduced'])


if __name__=='__main__':unittest.main()

import copy
import importlib
from pathlib import Path
import sys
import unittest
import numpy as np
from scipy.optimize._numdiff import approx_derivative

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
m=importlib.import_module('assay_ranker_v04_models')

def rows():
    rng=np.random.default_rng(49)
    x=np.column_stack([rng.normal(size=(180,3)),np.full(180,9),rng.uniform(size=180),rng.uniform(.08,.12,180)])
    y=(rng.uniform(size=180)<1/(1+np.exp(x[:,0]-x[:,2]-1))).astype(int)
    return [{'species':'human','x':a.tolist(),'label':bool(b)} for a,b in zip(x,y)]

class DevelopmentV04Tests(unittest.TestCase):
    def test_constrained_objective_gradient_matches_finite_difference(self):
        rng=np.random.default_rng(18);z=rng.normal(size=(32,5));y=np.arange(32)%2;t=rng.normal(size=6)
        _,gradient=m.objective(t,z,y,.02)
        numerical=approx_derivative(lambda a:m.objective(a,z,y,.02)[0],t).ravel()
        np.testing.assert_allclose(gradient,numerical,rtol=1e-6,atol=1e-8)

    def test_training_bounds_and_signs_prevent_unbounded_mutation_effect(self):
        spec=next(s for s in m.SPECS if s['name']=='el_ba_expression_bounded_mutation_C0.1')
        a=m.fit(spec,rows());before=copy.deepcopy(a)
        examples=[{'species':'human','x':[0,0,0,9,.3,v]} for v in [.2,1.,1000.]]
        p=m.predict(a,examples)
        np.testing.assert_allclose(p,p[0],rtol=0,atol=1e-14)
        self.assertEqual(a,before);self.assertLess(a['upper'][-1],.13)
        self.assertTrue(all(v<=1e-12 for v in a['coef'][:2]))
        self.assertTrue(all(v>=-1e-12 for v in a['coef'][2:4]))

    def test_binding_and_expression_are_monotonic_with_missing_fixed(self):
        spec=next(s for s in m.SPECS if s['name']=='el_ba_expression_C0.1');a=m.fit(spec,rows())
        base={'species':'human','x':[0,0,0,9,.3,.1]}
        low=copy.deepcopy(base);high=copy.deepcopy(base);low['x'][0]=-1;high['x'][0]=1
        self.assertGreaterEqual(m.predict(a,[low])[0],m.predict(a,[high])[0])
        low=copy.deepcopy(base);high=copy.deepcopy(base);low['x'][2]=-1;high['x'][2]=1
        self.assertLessEqual(m.predict(a,[low])[0],m.predict(a,[high])[0])

    def test_missing_inputs_are_finite_and_canine_is_rejected(self):
        a=m.fit(m.SPECS[-1],rows());p=m.predict(a,[{'species':'human','x':[0,None,None,9,.3,None]}])
        self.assertTrue(np.isfinite(p).all())
        with self.assertRaises(ValueError):m.predict(a,[{'species':'canine','x':[0]*6}])

    def test_baseline_reproduces_the_frozen_baseline_implementation(self):
        data=rows();a=m.fit(m.SPECS[0],data);b=m.legacy.fit(data,'el_only_lr')
        np.testing.assert_allclose(m.predict(a,data),m.legacy.predict(b,data),rtol=0,atol=1e-12)

if __name__=='__main__':unittest.main()

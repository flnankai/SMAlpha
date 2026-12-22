"""Independent check of the published OBES truncated combination for all replications."""
import numpy as np
from obes import obes_adaptive
from simulate import scenarios

def literal(p, q):
    # Direct published formula. At p=0 use its limiting value.
    a = np.where(p < .5, .5*np.tan((.5-p)*np.pi), 0.)
    b = np.where(q < .5, .5*np.tan((.5-q)*np.pi), 0.)
    return np.where((p==0)|(q==0),0.,.5-np.arctan(a+b)/np.pi)

def check():
    a=np.array([0.,1.e-12,.003,.05,.1,.4,.499,.5,.75,1.])
    left,right=np.meshgrid(a,a)
    np.testing.assert_allclose(obes_adaptive(left,right),literal(left,right),atol=5.e-16,rtol=0)
    np.testing.assert_allclose(obes_adaptive(a,a),np.minimum(a,.5),atol=5.e-16)
    assert obes_adaptive(.6,.7)==.5
    assert obes_adaptive(.0,.9)==0.
    count=0
    with np.load('main_scores.npz') as d:
        for j,par in enumerate(scenarios()):
            z=d['cell%02d'%j]
            assert z.shape==(par[-1],16)
            np.testing.assert_allclose(z[:,15],literal(z[:,14],z[:,8]),atol=6.e-16,rtol=0)
            count+=len(z)
    assert count==348000
    print('Verified paired OBES combination for all',count,'replications.')
if __name__=='__main__': check()

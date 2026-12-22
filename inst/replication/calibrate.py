"""Empirical size matching. A smaller score always gives stronger evidence."""
import numpy as np

def critical(null,level=.05):
    """Lower sample quantile and tie fraction that spends level*M rejections."""
    null=np.asarray(null)
    m=len(null)
    i=int(np.ceil(level*m))-1
    c=np.partition(null,i,axis=0)[i]
    rho=(level*m-(null<c).sum(0))/(null==c).sum(0)
    assert np.all((rho>=0)&(rho<=1))
    return c,rho

def rejection(x,c,rho):
    """Average over boundary randomization so that no tie-breaking noise is added."""
    return (x<c).astype(float)+rho*(x==c)

def matched(null,alt):
    c,rho=critical(null)
    assert np.allclose(rejection(null,c,rho).mean(0),.05)
    return rejection(alt,c,rho).mean(0)

def check_calibration():
    n=np.arange(2000)
    test=np.arange(1000)/1000
    x=np.stack([n,np.floor(n/30),n*0],axis=1)
    c,rho=critical(x)
    np.testing.assert_array_equal(c,[99,3,0])
    np.testing.assert_allclose(rho,[1,1/3,.05])
    np.testing.assert_allclose(matched(x,x),.05)
    print("Boundary and size-matching checks passed.")
if __name__=="__main__":
    check_calibration()


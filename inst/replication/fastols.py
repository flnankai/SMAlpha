"""Seven benchmark scores with shared residual cross products.

c++ -O3 -march=native -fno-math-errno -std=c++11 -fPIC -shared fastols.cpp -o _fastols.so
"""
import ctypes as ct
from pathlib import Path
from functools import lru_cache
import numpy as np
from scipy.special import ndtri

lib=ct.CDLL(str(Path(__file__).resolve().with_name('_fastols.so')))
solve=lib.fastols
solve.argtypes=[ct.c_int]*3+[ct.c_double]*2+[ct.c_void_p]*5
solve.restype=ct.c_double
only=lib.fastols_only
only.argtypes=[ct.c_int]*3+[ct.c_double]*2+[ct.c_int]+[ct.c_void_p]*3
only.restype=ct.c_int

@lru_cache(None)
def _threshold(n,v):
    return ndtri(1-.025/n)/np.sqrt(v)

def _ptr(x):
    return x.__array_interface__['data'][0]

class LSBatch:
    """One instance per panel, reusable over successive signed draws."""
    def __init__(self,Q,h):
        self.t,self.p=Q.shape
        self.H=float(h@h)
        if self.t<=self.p+7 or self.H<=0.:
            raise ValueError('Positive residual degrees of freedom and intercept information required')
    def __call__(self,G,a):
        """Input G=E.T@E, a=OLS intercept. Return PY,LS2,LS4,LS6,FLLM,FLY,Wald."""
        G=np.ascontiguousarray(G,dtype=np.float64)
        a=np.ascontiguousarray(a,dtype=np.float64)
        n=a.size
        if G.shape!=(n,n):raise ValueError('Residual cross-product shape')
        out=np.empty(7)
        self.C=solve(self.t,n,self.p,self.H,_threshold(n,self.t-self.p-1),
                     _ptr(G),_ptr(a),_ptr(out),None,None)
        if self.C<=0.:raise ValueError('Invalid residual variances')
        return out
    def update(self,G0,proj,a):
        """G0=Z.T@Z before random signs. proj=Q.T@(S Z), a=h@(S Z)/(h@h)."""
        G0=np.ascontiguousarray(G0,dtype=np.float64)
        proj=np.ascontiguousarray(proj,dtype=np.float64)
        a=np.ascontiguousarray(a,dtype=np.float64)
        n=a.size
        if G0.shape!=(n,n) or proj.shape!=(self.p,n):raise ValueError('Shape mismatch')
        G=np.empty_like(G0)
        out=np.empty(7)
        self.C=solve(self.t,n,self.p,self.H,_threshold(n,self.t-self.p-1),
                     _ptr(G),_ptr(a),_ptr(out),_ptr(G0),_ptr(proj))
        if self.C<=0.:raise ValueError('Invalid dof or residual variances')
        return G,out
    def batch(self,Z,Q,h,S,ls_only=False):
        """Observed row + all signed rows. Return G, intercepts and scores.

        Inputs Z and S are restricted returns and a matrix of Rademacher draws.
        For the observed row, Q.T@Z is zero by definition. In every signed row
        G=(SZ).T@(SZ) - (Q.T@SZ).T@(Q.T@SZ) - H a a.T. Only the projections
        and the intercepts change with the signs. Use ls_only=True to
        return just the scores, omitting the large intermediate array.
        """
        Z=np.ascontiguousarray(Z,dtype=float)
        n=Z.shape[1]
        K=len(S)+1
        if n<2 or Z.shape[0]!=self.t or S.shape[1]!=self.t or Q.shape!=(self.t,self.p) or h.shape!=(self.t,):
            raise ValueError('Shape mismatch')
        A=np.vstack((np.ones(self.t),S))
        P=np.empty((K,self.p+1,n))
        # Flatten the time-by-(factor,asset) array and project all draws together.
        vec=np.column_stack((h/self.H,Q))
        P[:]=(A@(vec[:,:,None]*Z[:,None,:]).reshape(self.t,-1)).reshape(P.shape)
        G0=np.ascontiguousarray(Z.T@Z)
        scores=np.empty((K,7))
        if ls_only:
            flag=only(self.t,n,self.p,self.H,_threshold(n,self.t-self.p-1),
                      K,_ptr(G0),_ptr(P),_ptr(scores))
            if flag<=0:raise ValueError('Invalid dof or residual variances')
            return scores
        G=np.empty((K,n,n))
        for j,u in enumerate(P):
            this=solve(self.t,n,self.p,self.H,_threshold(n,self.t-self.p-1),
                       _ptr(G[j]),_ptr(u),_ptr(scores[j]),_ptr(G0),_ptr(u[1:]))
            if this<=0.:raise ValueError('Invalid dof or residual variances')
        return G,np.ascontiguousarray(P[:,0]),scores

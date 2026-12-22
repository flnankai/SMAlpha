"""Accelerated ordered sums. No change to the model, screening, or penalty."""
from pathlib import Path
import ctypes as ct
import numpy as np
from topk import xz_precision
_impl=ct.CDLL(str(Path(__file__).resolve().with_name('_xz_active.so')))
_fn=_impl.xz_active
_fn.argtypes=[ct.c_int,ct.c_int,ct.c_void_p,ct.c_double,ct.c_double,ct.c_void_p,ct.c_void_p]
_fn.restype=ct.c_int

def solve(r,lam,tol=1.e-6):
    r=np.ascontiguousarray(r,dtype=np.float64)
    assert r.ndim==3 and r.shape[1]==r.shape[2] and lam>0.0
    m,n,_=r.shape
    k=np.empty_like(r)
    st=np.zeros(m,dtype=np.int32)
    nerr=_fn(n,m,r.ctypes.data,lam,tol,k.ctypes.data,st.ctypes.data)
    if nerr:
        for h in np.flatnonzero(st<0):
            k[h]=xz_precision(r[h],lam,tol=tol*.01)
    return k

def top_sums(G,alpha,t,H):
    """G is the stack of Gram matrices for the unrestricted regression residuals."""
    g=G/t
    n=G.shape[-1]
    a=alpha
    threshold=np.log(np.log(t))*np.sqrt(np.log(n))
    omit=a*(np.abs(a)<=threshold*np.sqrt(g.diagonal(axis1=1,axis2=2)/H))
    g+=omit[:,:,None]*omit[:,None,:]
    d=np.sqrt(g.diagonal(axis1=1,axis2=2))
    g/=d[:,:,None]
    g/=d[:,None,:]
    ix=np.arange(n)
    g[:,ix,ix]=1.
    k=solve(g,1.5*np.sqrt(np.log(n)/t))
    z=(k@(a/d)[:,:,None])[:,:,0]
    z=t*z*z/k.diagonal(axis1=1,axis2=2)
    z.partition(n-10,axis=1)
    largest=z[:,-10:]
    largest.sort(axis=1)
    return np.cumsum(largest[:,::-1],axis=1)

def top_scores(Z,Q,h,S):
    """Return the observed and re-estimated signed top sums for bootstrap_size."""
    t,n=Z.shape
    H=h@h
    x=np.column_stack((Q,h/np.sqrt(H)))
    total=np.vstack((np.ones((1,t)),S))
    projections=((total[:,None,:]*x.T[None,:,:]).reshape(-1,t)@Z).reshape(len(total),x.shape[1],n)
    a=projections[:,-1,:]/np.sqrt(H)
    base=Z.T@Z
    stride=max(5,900000//(n*n))
    v=[]
    for j in range(0,len(total),stride):
        vj=projections[j:j+stride]
        G=base[None,:,:]-vj.swapaxes(1,2)@vj
        v.append(top_sums(G,a[j:j+stride],t,H))
    return np.vstack(v)

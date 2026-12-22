"""Optional batched double-precision LFM and OBES routines, one thread per worker."""
import ctypes as ct
from pathlib import Path
import numpy as np
from scipy.linalg import cython_blas as blas

cap=blas.__pyx_capi__['dsyrk']
getname=ct.pythonapi.PyCapsule_GetName
getname.restype=ct.c_char_p
getname.argtypes=[ct.py_object]
getptr=ct.pythonapi.PyCapsule_GetPointer
getptr.restype=ct.c_void_p
getptr.argtypes=[ct.py_object,ct.c_char_p]
syrk=getptr(cap,getname(cap))
lib=ct.CDLL(str(Path(__file__).resolve().with_name('_fast_sign.so')))
a=np.ctypeslib.ndpointer(dtype='float64',flags='C_CONTIGUOUS')
lib.fitqob.argtypes=[ct.c_int]*4+[a]*6+[ct.c_void_p]
lib.fitqob.restype=ct.c_int
class SignMap:
    """Precompute the six regression maps for the full draw matrix."""
    def __init__(self,Q,h):
        self.Q=f=np.ascontiguousarray(Q,dtype='float64')
        self.h=np.ascontiguousarray(h,dtype='float64')
        t,p=self.Q.shape
        if self.h.shape!=(t,) or p<1:raise ValueError('unexpected factor input')
        m=t//2
        self.w=np.empty((3,2,t,p))
        self.maps=np.zeros((3,2,t,t))
        for k,cut in enumerate([m+1,m-1,m]):
            for b,sl in enumerate([slice(0,cut),slice(cut,None)]):
                x=f[sl]
                w=self.w[k,b]
                w[:]=np.linalg.solve(x.T@x,f.T).T
                g=self.maps[k,b]
                g[:,sl]=w@x.T
                g/=1.-np.diag(g)[None,:]
    def __call__(self,z):
        z=np.ascontiguousarray(z,dtype='float64')
        t,n=z.shape[-2:]
        if self.Q.shape[0]!=t:raise ValueError('inconsistent rows')
        out=np.empty(z.shape[:-2]+(3,))
        status=lib.fitqob(out.size//3,t,n,self.Q.shape[1],z,self.Q,self.h,self.w,self.maps,out,syrk)
        if status or not np.isfinite(out).all():raise ArithmeticError('LFM/OB failed: %d'%status)
        return out

def batch(z,Q,h):
    return SignMap(Q,h)(z)

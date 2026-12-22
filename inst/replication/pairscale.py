"""Optional exact pairwise scale accelerator, with the original formula as fallback."""
import numpy as np
import ctypes as ct
from pathlib import Path
path=Path(__file__).resolve().with_name('_quantile.so')
engine=None
if path.exists():
    engine=ct.CDLL(str(path)).pairscale
    a=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    engine.argtypes=[ct.c_int,ct.c_int,a,a]
    engine.restype=ct.c_int
def scale(e,manual):
    if engine is None:return np.array([manual(x) for x in e.T])
    t,n=e.shape
    d=np.empty(n)
    if engine(t,n,np.ascontiguousarray(e,dtype=float),d):raise ArithmeticError('pairwise median search failed')
    return d

import numpy as np,ctypes as ct
from pathlib import Path
p=Path(__file__).resolve().with_name('_fast.so')
ar1=garchpath=None
if p.exists():
    f=ct.CDLL(str(p))
    a=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    ar1=f.ar1
    ar1.argtypes=[a,ct.c_int,ct.c_int]
    ar1.restype=None
    garchpath=f.garchpath
    garchpath.argtypes=[a,ct.c_int,ct.c_int,a,a,a,a]
    garchpath.restype=None

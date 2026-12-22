"""Xia and Zhang (JBES, 2024), sections 2.1--2.4. Fixed and adaptive top-k tests.

Optional acceleration: c++ -O3 -std=c++11 -fPIC -shared xz_glasso.cpp -o _xz_glasso.so
If the shared library is absent, the identical coordinate updates run in NumPy.
"""
import ctypes as ct
from pathlib import Path
import numpy as np

_binary = Path(__file__).resolve().with_name('_xz_glasso.so')
_solve = None
if _binary.is_file():
    _lib = ct.CDLL(str(_binary))
    _solve = _lib.xz_solve
    _matrix = np.ctypeslib.ndpointer(dtype=np.float64, ndim=2, flags='C_CONTIGUOUS')
    _solve.argtypes = [ct.c_int, _matrix, ct.c_double, ct.c_double, _matrix]
    _solve.restype = ct.c_int

def _numpy_glasso(r, lam, tol):
    n = len(r)
    w = (1-lam)*r
    np.fill_diagonal(w,1.)
    beta = np.zeros_like(r)
    for sweep in range(120):
        change = 0.
        for j in range(n):
            b = beta[j]
            v = b @ w
            for _ in range(5000):
                delta = 0.
                for i in range(n):
                    if i == j:
                        continue
                    z = r[j,i]-v[i]+b[i]
                    new = z-lam if z>lam else z+lam if z < -lam else 0.
                    db = new-b[i]
                    if db:
                        v += db*w[i]
                        b[i] = new
                        delta = max(delta,abs(db))
                if delta < .1*tol:
                    break
            else:
                raise RuntimeError('Column lasso did not converge')
            v[j] = 1.
            change = max(change,np.max(np.abs(w[j]-v)))
            w[j,:] = v
            w[:,j] = v
        if change < tol:
            denom = 1.-np.sum(w*beta,axis=1)
            if (denom<=0).any():
                raise RuntimeError('Nonpositive Schur complement')
            k = (np.eye(n)-beta)/denom[:,None]
            return (k+k.T)*.5
    raise RuntimeError('Graphical lasso did not converge')

def _dual_glasso(r,lam,tol):
    """Box-constrained dual for unusually dense estimates."""
    from scipy.optimize import minimize, Bounds
    from scipy.linalg.lapack import dpotrf, dpotri
    n=len(r)
    ij=np.triu_indices(n,1)
    ji=(ij[1],ij[0])
    w=np.eye(n,order='F')
    off=r[ij]
    low=off-lam
    high=off+lam
    def evaluate(x):
        w[ij]=x
        w[ji]=x
        L,info=dpotrf(w,lower=0,clean=0)
        if info:
            # Tangent extension of -log at a small positive eigenvalue.
            d,v=np.linalg.eigh(w)
            cutoff=1.e-4
            safe=np.maximum(d,cutoff)
            return (-np.log(safe)+(safe-d)/safe).sum(), -2*((v/safe)@v.T)[ij]
        val=-2*np.log(np.diag(L)).sum()
        inv,info=dpotri(L,lower=0,overwrite_c=1)
        if info: raise ArithmeticError('Failed to invert the dual matrix')
        return val,-2*inv[ij]
    x0=(1.-lam)*off
    res=minimize(evaluate,x0,method='L-BFGS-B',jac=True,bounds=Bounds(low,high),
                 options={'maxiter':2000,'ftol':1.e-15,'gtol':tol,'maxls':50})
    g=res.jac
    err=np.max(abs(res.x-np.clip(res.x-g,low,high)))
    if err>10*tol:
        raise RuntimeError('Dual graphical lasso did not converge')
    w[ij]=res.x
    w[ji]=res.x
    np.linalg.cholesky(w)
    k=np.linalg.inv(w)
    return (k+k.T)/2


def xz_precision(r,lam,tol=1.e-6):
    """Minimize tr(r K) - logdet(K) + lam sum_{i!=j} |K_ij|."""
    r = np.ascontiguousarray(r,dtype=np.float64)
    n = len(r)
    if lam>=1.:
        return np.eye(n)
    if _solve is None:
        try:
            return _numpy_glasso(r,lam,tol)
        except RuntimeError:
            return _dual_glasso(r,lam,tol)
    k = np.empty_like(r)
    status = _solve(n,r,lam,tol,k)
    if status<=0:
        return _dual_glasso(r,lam,tol)
    return k

def xz_sums(panel, nboot, rng, K=10):
    """Rows of top-k statistics. Row zero is observed, others use Gaussian multipliers."""
    e, a = panel.E,panel.a
    t,n = e.shape
    H = panel.h @ panel.h
    # Screen OLS intercepts using unadjusted T-divisor residual variances.
    cov = (e.T@e)/t
    threshold = np.log(np.log(t))*np.sqrt(np.log(n))
    omitted = a*(np.abs(a)<=threshold*np.sqrt(np.diag(cov)/H))
    cov += np.outer(omitted,omitted)
    sd = np.sqrt(np.diag(cov))
    corr = cov/np.outer(sd,sd)
    np.fill_diagonal(corr,1.)
    prec = xz_precision(corr,1.5*np.sqrt(np.log(n)/t))
    # Gamma=diag(1/sd) prec diag(1/sd). Divide each transformed
    # coordinate by sqrt(Gamma_jj). 1+fbar' cov(f)^(-1) fbar = T/H.
    transform = prec / sd[:,None] / np.sqrt(np.diag(prec))[None,:]
    multipliers = rng.standard_normal((nboot,t))
    z = np.empty((nboot+1,n))
    z[0] = np.sqrt(t)*(a@transform)
    z[1:] = (multipliers @ (e@transform))/np.sqrt(H)
    np.square(z,out=z)
    K = min(K,n)
    z.partition(n-K,axis=1)
    largest = z[:,-K:]
    largest.sort(axis=1)
    return np.cumsum(largest[:,::-1],axis=1)

def topk_both(panel, signs, rng):
    """Return the fixed k=5 and adaptive K=10 p-values, in that order.

    Only the number of sign draws is used. Xia and Zhang use normal multipliers.
    """
    x = xz_sums(panel,len(signs),rng,10)
    boot = x[1:]
    standardized = (x-boot.mean(0))/boot.std(0)
    adaptive = standardized.max(1)
    def p(v):
        return (1+np.count_nonzero(v[1:]>=v[0]))/len(v)
    return p(x[:,min(5,x.shape[1])-1]),p(adaptive)

def topk(panel, signs, rng):
    return topk_both(panel,signs,rng)[1]

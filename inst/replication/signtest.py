"""Liu, Feng & Ma (2023), Statistica Sinica 33, 1389-1410.

Equations (2.3)-(2.4) and the wild bootstrap of p. 1397.
https://doi.org/10.5705/ss.202021.0134
"""
import numpy as np
from scipy.special import ndtr


def _q(z, h, start=None):
    """Diagonal spatial-sign fixed point and off-diagonal quadratic, batched."""
    t, n = z.shape[-2:]
    sq = z*z
    sqt = sq.swapaxes(-2,-1)
    d = sq.mean(axis=-2) if start is None else start
    for _ in range(500):
        invr2 = 1.0/(sq @ (1.0/d)[...,None])
        nxt = (n/t)*(sqt @ invr2)[...,0]
        if np.max(np.abs(nxt/d-1.0)) <= 1.e-7:
            break
        d = nxt
    else:
        raise ArithmeticError("LFM spatial-sign fixed point failed")
    # d is a diagonal scatter (squared scale). invr2 uses this same d.
    v = (z.swapaxes(-2,-1) @ (h[:,None]*np.sqrt(invr2)))[...,0]
    return n*((v*v/d).sum(axis=-1)/(h@h)-1.), d


def _split_trace(z, f, h):
    """Ordered leave-two-out estimator using two prediction-error updates.

    z has already been column-scaled by the full-sample fit. Regression
    equivariance permits the orthonormal factor basis and projected returns.
    Deleting t,u and splitting the remaining dates gives one of three cuts.
    Own-deletion factors are positive and cancel in the spatial signs.
    """
    t, n = z.shape
    m = t//2
    hh = h*h
    def fit(rows):
        # The columns outside the fit are zero in the prediction map.
        x = f[rows]
        w = np.linalg.solve(x.T @ x, f.T).T
        r = z - w @ (x.T @ z[rows])
        g = np.zeros((t,t))
        g[:,rows] = w @ x.T
        return r, g/(1.-np.diag(g))[None,:]

    def block(i, j, cut, both=False):
        a, pa = fit(slice(0,cut))
        b, pb = fit(slice(cut,None))
        ai, bj = a[i], b[j]
        aa = ai @ ai.T
        bb = bj @ bj.T
        ab = ai @ bj.T
        a2 = np.diag(aa)
        b2 = np.diag(bb)
        if both:
            # t in the first half and u in the second half.
            w = (ab*ab)/(a2[:,None]*b2[None,:])
            forward = hh[i] @ w @ hh[j]
            # Reverse the ordered pair. Now t is in the second half.
            i,j = j,i
            ai,aj,bi,bj = a[i],a[j],b[i],b[j]
            aa = ai @ aj.T
            bb = bi @ bj.T
            ab,ba = ai @ bj.T, ab.T
            a2j,b2i = a2,b2
            a2 = np.einsum('ij,ij->i',ai,ai)
            b2 = np.einsum('ij,ij->i',bj,bj)
            abi = np.einsum('ij,ij->i',ai,bi)
            abj = np.einsum('ij,ij->i',aj,bj)
        else:
            forward = 0.
            a2j,b2i = a2,b2
            abi = abj = np.diag(ab)
            ba = ab.T
        # Residuals are proportional to a_t+x*a_u and b_u+y*b_t.
        x,y = pa[i,j],pb[j,i].T
        num = ab + x*abj[None,:] + y*abi[:,None] + x*y*ba
        d1 = a2[:,None]+x*(2*aa+x*a2j[None,:])
        d2 = b2[None,:]+y*(2*bb+y*b2i[:,None])
        w = num*num/(d1*d2)
        if not both:
            np.fill_diagonal(w,0.)
        return forward+hh[i] @ w @ hh[j]

    lo,hi = slice(0,m),slice(m,None)
    value = block(lo,lo,m+1) + block(hi,hi,m-1) + block(lo,hi,m,True)
    H = hh.sum()
    if not (H > 1 and value > 0):
        raise ArithmeticError("Invalid LFM split trace")
    return n*n*value/(H*(H-1))


def _bias(e, f, h, d, rng, reps=100):
    """Entrywise wild signs on unrestricted OLS residuals, followed by M_F."""
    t,n = e.shape
    qstar = np.empty(reps)
    batch = 4 if t*n>12000 else 8
    for k in range(0,reps,batch):
        b = min(batch, reps-k)
        raw = rng.bytes((b*t*n+7)//8)
        bits = np.unpackbits(np.frombuffer(raw,dtype=np.uint8),count=b*t*n)
        v = (bits.reshape(b,t,n)*2.0-1.0)*e
        v -= f @ (f.T @ v)
        qstar[k:k+b] = _q(v,h,d)[0]
    return qstar.mean()


def signtest(panel, signs, rng):
    """Return the one-sided LFM p-value. Row signs are unused by this test."""
    h,f = panel.h, panel.Q
    q,d = _q(panel.Z,h)
    trace = _split_trace(panel.Z/np.sqrt(d),f,h)
    bias = _bias(panel.E,f,h,d,rng)
    return float(ndtr((bias-q)/np.sqrt(2.*trace)))


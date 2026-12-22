"""Direct regression and sign-equation checks for the LFM test."""
import numpy as np
from scipy.special import ndtr
from alpha import Panel
from signtest import _q, _split_trace, signtest

def literal_q(z,h):
    t,n = z.shape
    d = np.ones(n)
    for _ in range(500):
        a = z/np.sqrt(d)
        u = a/np.linalg.norm(a,axis=1)[:,None]
        ratio = n*(u*u).mean(axis=0)
        if np.max(abs(ratio-1)) < 1.e-11:
            break
        d *= ratio
    g = u@u.T
    np.fill_diagonal(g,0.)
    return n*(h@g@h)/(h@h), d

def direct(y,f,h,d):
    t,n = y.shape
    out = 0.
    def residual(i,rows):
        slope = np.linalg.lstsq(f[rows],y[rows],rcond=None)[0]
        z = (y[i]-f[i]@slope)/np.sqrt(d)
        return z/np.linalg.norm(z)
    for i in range(t):
        for j in range(t):
            if i == j:
                continue
            rest = np.delete(np.arange(t),[i,j])
            k = len(rest)//2
            u = residual(i,rest[:k])
            v = residual(j,rest[k:])
            out += (h[i]*h[j]*(u@v))**2
    H = h@h
    return n*n*out/(H*(H-1))

def audit():
    rng = np.random.default_rng(26457)
    for t,n in [(22,32),(25,40),(80,120)]:
        f = rng.normal(size=(t,3))+.22
        y = f@rng.normal(size=(3,n))+rng.normal(size=(t,n))*np.linspace(.5,2.,n)
        p = Panel(y,f)
        h,Q = p.h,p.Q
        q,d = literal_q(p.Z,h)
        q2,d2 = _q(p.Z,h)
        np.testing.assert_allclose(q,q2,rtol=2.e-6,atol=2.e-6)
        tr = direct(y,f,h,d)
        tr2 = _split_trace(p.Z/np.sqrt(d),Q,h)
        np.testing.assert_allclose(tr,tr2,rtol=1.e-11)
        ref = np.random.default_rng(14)
        raw = ref.bytes(t*n*100//8)
        bits = np.unpackbits(np.frombuffer(raw,dtype=np.uint8))
        qstar = []
        for s in 2.*bits.reshape(100,t,n)-1.:
            v = y-p.Z+p.E*s
            z = v-f@np.linalg.lstsq(f,v,rcond=None)[0]
            qstar.append(literal_q(z,h)[0])
        pv = ndtr((np.mean(qstar)-q)/np.sqrt(2*tr))
        np.testing.assert_allclose(signtest(p,None,np.random.default_rng(14)),pv,
                                   rtol=1.e-6,atol=1.e-7)
    print("All LFM checks passed.")
if __name__ == "__main__":
    audit()


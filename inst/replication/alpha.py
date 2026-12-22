"""Spatial median and power-sum tests for joint alpha. Rows are dates."""
import numpy as np
from scipy.spatial.distance import pdist
from pairscale import scale

# Percentage weights in the order L2, L4, L6 and L-infinity.
FOUR_WEIGHTS=(40,25,25,10)

def median_pair(x):
    a=pdist(x[:,None],metric="cityblock")
    k=(a.size-1)//2
    a.partition(k)
    return a[k]

def collinear_fits(Z,x,S):
    """A collinear fit is nonunique or hits a data point. Both give zero scores."""
    active=x!=0
    rows=np.flatnonzero(active)
    if len(rows)<=2: return np.ones(len(S),bool)
    # Rank three for a minor implies affine noncollinearity for every sign vector.
    if Z.shape[1]>=3 and np.linalg.matrix_rank(Z[rows[:3],:3])==3:
        return np.zeros(len(S),bool)
    points=Z[active]/x[active,None]
    if np.linalg.matrix_rank(points)>2: return np.zeros(len(S),bool)
    def collinear(s):
        y=s[active,None]*points
        return np.linalg.matrix_rank(y[1:]-y[0])<2
    return np.array([collinear(s) for s in S])

class Panel:
    def __init__(self,Y,F):
        t,n=Y.shape
        if t<=F.shape[1]+1 or np.linalg.matrix_rank(np.column_stack([np.ones(t),F]))!=F.shape[1]+1:
            raise ValueError("The factor and intercept design must have full rank and positive residual degrees of freedom")
        self.Q=np.linalg.qr(F,mode="reduced")[0]
        Q=self.Q
        self.h=h=np.ones(t)-Q@Q.sum(0)
        self.Z=Z=Y-Q@(Q.T@Y)
        self.a=h@Z/(h@h)
        self.E=E=Z-np.outer(h,self.a)
        self.d=d=scale(E,median_pair)
        if np.min(d)<=0: return  # singular pilot, zero scores
        K=(np.eye(t)-Q@Q.T)**2
        self.m=((Z/d)**2).mean(axis=1)
        try:
            self.v=np.linalg.solve(K,self.m)
        except np.linalg.LinAlgError:
            self.v=self.m.copy()

    def score(self,method="SM"):
        Z,Q,h,d=self.Z,self.Q,self.h,self.d
        if np.min(d)<=0: return np.zeros_like(Z),1.,np.zeros(Z.shape[1])
        a=self.a
        if method=="LS":
            b=h
        else:
            if method not in ("SM","CM"): raise ValueError("method")
            x=np.ones_like(h) if method=="CM" else h
            if collinear_fits(Z,x,np.ones((1,len(x))))[0]:
                return np.zeros_like(Z),1.,np.zeros(Z.shape[1])
            if method=="CM": a=Z.mean(0)
            for iteration in range(500):
                r=np.linalg.norm((Z-np.outer(x,a))/d,axis=1)
                if np.min(r)<=0: return np.zeros_like(Z),1.,np.zeros(Z.shape[1])
                w=x/r
                anew=w@Z/(w@x)
                if np.linalg.norm((a-anew)/d)<1.e-10: break
                a=anew
            else: raise RuntimeError("Iteration failed")
            b=w-Q@(Q.T@w)
        s=b*b
        k=np.sqrt((s@self.m)/(s@self.v)) if s@self.v>0 else 1.
        V=b[:,None]*Z
        den=np.linalg.norm(V,axis=0)
        if np.min(den)<=0: return np.zeros_like(Z),1.,a
        return V/den,k,a

def statistics(X):
    A=X*X
    C=A*A
    return np.stack([A.sum(1),C.sum(1),(A*C).sum(1),A.max(1)],axis=1)

def ranks(X,rng):
    order=np.lexsort((rng.random(X.shape),-X),axis=0)
    return 1+np.argsort(order,axis=0)

def four_scores(C,weights=FOUR_WEIGHTS):
    """One fixed set of weights for all the observed and resampled rows."""
    if (len(weights)!=4 or min(weights)<0 or sum(weights)<=0):
        raise ValueError("Use four nonnegative weights with a positive sum")
    a,b,d,e=np.array(weights,dtype=float)/sum(weights)
    return (a*C[:,0]+b*C[:,1])+(d*C[:,2]+e*C[:,3])

def pvalues(O,D,rng,weights=FOUR_WEIGHTS):
    K=D.shape[0]+1
    R=ranks(np.vstack((O,D)),rng)
    C=1./np.tan(np.pi*((R-.5)/K))
    joint=ranks(np.stack((C[:,[0,3]].mean(1),four_scores(C,weights)),axis=1),rng)
    return np.r_[R[0],joint[0]]/K

def test(panel,S,rng,method="SM",diagnostics=False):
    V,k,a=panel.score(method)
    O=statistics(V.sum(0,keepdims=True))
    D=statistics(S@V)
    p=pvalues(O*k**np.array([2,4,6,2]),D,rng)
    if diagnostics: return p,pvalues(O,D,rng),k
    return p

names=['L2','L4','L6','Linf','L2inf','L246inf']
def refitted(panel,S,common=False):
    """Recompute spatial medians of signed projected returns, keeping the PQR pilot fixed."""
    h,Q,Z,d=panel.h,panel.Q,panel.Z,panel.d
    if common: h=np.ones_like(h)
    if np.min(d)<=0: return np.zeros((len(S),4))
    bad=collinear_fits(Z,h,S)
    if bad.any():
        ans=np.zeros((len(S),4))
        if not bad.all(): ans[~bad]=refitted(panel,S[~bad],common)
        return ans
    D=Z/d
    G=D@D.T
    g=np.diag(G)
    hh=h*h
    sh=S*h
    A=sh/(h@h)
    for j in range(100):
        AG=A@G
        r2=g-2*sh*AG+(A*AG).sum(axis=1,keepdims=True)*hh
        if r2.min()<=0:
            good=np.min(r2,axis=1)>0
            results=np.zeros((len(S),4))
            if np.any(good): results[good]=refitted(panel,S[good],common)
            return results
        W=h/np.sqrt(r2)
        Anew=(W*S)/(W@h)[:,None]
        if np.max(np.abs(Anew-A))<1.e-10: break
        A=Anew
    else: raise RuntimeError("Signed fit failed")
    b=W-(W@Q)@Q.T
    den=np.sqrt((b*b)@(Z*Z))
    den[np.min(den,axis=1)<=0,:]=np.inf
    return statistics(((b*S)@Z)/den)

def refit_test(panel,S,rng,diagnostics=False,weights=FOUR_WEIGHTS):
    V,k,_=panel.score()
    O=statistics(V.sum(0,keepdims=True))
    D=np.vstack([refitted(panel,s) for s in np.array_split(S,(len(S)+499)//500)])
    p=pvalues(O*k**np.array([2,4,6,2]),D,rng,weights)
    if diagnostics: return p,pvalues(O,D,rng,weights),k
    return p

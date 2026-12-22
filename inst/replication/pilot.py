"""Optional sensitivity check for the fixed signal constants in pilot_values.py.

Compute dense crossings in the two correlated designs. These draw-specific
values are diagnostic only. Neither constants nor main results are overwritten."""
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from simulate import sample
from alpha import Panel,refitted

laws=['N','t3','Mix']
def job(x):
    j,i,t=x
    n={80:120,120:240}[t]
    rng=np.random.default_rng([594791,t,j,i])
    F,Y,d=sample(t,n,laws[j],("SAR" if i%2 else "AR"),rng,3+2*((i//2)%2))
    Q=np.linalg.qr(F)[0]
    H=t-np.sum(Q.sum(0)**2)
    u=rng.choice([-1.,1.],n)*d/np.sqrt(np.sqrt(n)*H)
    S=rng.choice([-1.,1.],size=(199,t))
    p=Panel(Y,F)
    boot=refitted(p,S)[:,0]
    crit=np.sort(boot)[-10]
    _,k,center=p.score()
    r=np.linalg.norm((p.Z-p.h[:,None]*center)/p.d,axis=1)
    w=p.h/r
    b=w-p.Q@(p.Q.T@w)
    a,b0=p.Z*b[:,None],np.outer(p.h*b,u)
    r0,r1=a.sum(0),b0.sum(0)
    a0,a1,a2=(a*a).sum(0),2*(a*b0).sum(0),(b0*b0).sum(0)
    def q(z):
        return (k*k*((r0+z*r1)**2/(a0+z*(a1+z*a2))).sum())
    lo=0.;hi=5.
    for _ in range(15):
        z=(lo+hi)*.5
        if q(z)>crit: hi=z
        else:lo=z
    return z*z
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--workers',type=int,default=6)
    args=parser.parse_args()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        values={80:{},120:{}}
        for t in values:
            for j,law in enumerate(laws):
                vals=np.array(list(pool.map(job,[(j,i,t) for i in range(1500)],chunksize=10)))
                values[t][law]=round(float(np.median(vals)),1)
                print(t,law,'pilot median energy:',float(np.median(vals)),values[t][law],flush=True)
    from pilot_values import multipliers
    print('Current pilot crossings, not used to change the design:',values)
    print('Fixed constants in the main simulations:',multipliers)

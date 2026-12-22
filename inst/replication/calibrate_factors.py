"""Pre-sample Gaussian quasi-likelihood calibration for the two additional factor series."""
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import minimize
from download_data import fetch

def fit(x):
    # Zero-intercept AR(1) with innovation variance targeting.
    def objective(z):
        rho,a,b=z
        e=x[1:]-rho*x[:-1]
        w=np.mean(e**2)
        h=w
        v=0.
        for u in e**2:
            v+=np.log(h)+u/h
            h=w*(1-a-b)+a*u+b*h
        return .5*v
    sols=[minimize(objective,z,method='SLSQP',bounds=[(-.99,.99),(0,.6),(0,.995)],
        constraints={'type':'ineq','fun':lambda z:.995-z[1]-z[2]},options={'ftol':1.e-10})
        for z in [[.1,.1,.7],[.05,.05,.9],[0.,.2,.3]]]
    z=min((q for q in sols if q.success),key=lambda q:q.fun).x
    rho,a,b=z
    return np.array([rho,np.mean((x[1:]-rho*x[:-1])**2),a,b])

if __name__=='__main__':
    import pandas as pd
    root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('data')
    fetch(root)
    df=pd.read_csv(root/'F-F_Research_Data_5_Factors_2x3.csv',index_col=0).loc[196307:200906]
    assert len(df)==552
    for lab in ['RMW','CMA']:
        print(lab,fit(df[lab].values).round(4))

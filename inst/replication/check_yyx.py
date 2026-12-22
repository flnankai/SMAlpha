"""Independent verification of the two analytic p-values."""
import numpy as np
from scipy.stats import norm, chi2
from alpha import Panel
from simulate import sample
from fanpe import fan_components, fanpe
from zhou import zhou, fly_yyx, fly_yyx_scores


def direct(panel):
    T, N = panel.E.shape
    H = panel.h @ panel.h
    df = T - panel.Q.shape[1] - 1
    s = panel.E.T @ panel.E / df
    scale = np.sqrt(np.diag(s))
    c = 2.
    while True:
        shrunk = np.sign(s)*np.maximum(abs(s)-c*np.sqrt(np.log(N)/T)*np.outer(scale,scale),0)
        np.fill_diagonal(shrunk,np.diag(s))
        if np.linalg.eigvalsh(shrunk).min()>0:
            break
        c+=.25
    q = H*(panel.a @ np.linalg.solve(shrunk, panel.a))
    Wald = (q-N)/np.sqrt(2*N)
    t2 = (H*panel.a**2)/np.diag(s)
    m = t2.max()-2*np.log(N)+np.log(np.log(N))
    extreme = -np.expm1(-np.exp(-.5*m)/np.sqrt(np.pi))
    Fisher = -2*(norm.logsf(Wald)+np.log(extreme))
    d = (df - 2.) / df
    Wald_c = (d*q-N)/np.sqrt(2*N*(df-1.)/(df-4.))
    m_c = d*t2.max()-2*np.log(N)+np.log(np.log(N))
    extreme_c = -np.expm1(-np.exp(-.5*m_c)/np.sqrt(np.pi))
    return chi2.sf(Fisher,4), c, norm.logsf(Wald_c) + np.log(extreme_c)


def check():
    rng = np.random.default_rng(286731)
    for law in ['N','t3','Mix']:
        for T,N,dep in [(80,120,'AR'),(80,120,'SAR'),(120,240,'AR'),(120,240,'SAR')]:
            for nf,delta in [(3,0.),(3,.3),(5,0.),(5,.3)]:
                F,Y,d = sample(T,N,law,dep,rng,nf)
                Y[:,2]+=delta*d[2]
                panel = Panel(Y,F)
                y, c, moment = direct(panel)
                a, b, adjusted = fly_yyx_scores(panel)
                np.testing.assert_allclose([norm.cdf(a),chi2.sf(-2*b,4),adjusted],
                                           [fanpe(panel),y,moment],rtol=1.e-10,atol=1.e-13)
                assert c==fan_components(panel)[2]
                np.testing.assert_allclose(fly_yyx(panel), (fanpe(panel), y), rtol=1e-10, atol=1e-13)
                np.testing.assert_allclose(zhou(panel), y, rtol=1e-10, atol=1e-13)
                np.testing.assert_allclose(fly_yyx(Panel(Y/d,F)),fly_yyx(panel),rtol=1e-10,atol=1e-13)
    print("All direct YYX and combined FLY/YYX checks passed.")
if __name__=='__main__':
    check()

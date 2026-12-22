import simulate,factors
import numpy as np
f,g=factors.garchpath,simulate.ar1
for j,par in enumerate(simulate.scenarios()):
    if par[4] not in [0,1,par[1]]: continue
    factors.garchpath,simulate.ar1=f,g
    a=simulate.make_sample(par,j,26)
    factors.garchpath,simulate.ar1=None,None
    b=simulate.make_sample(par,j,26)
    for k in (0,1):np.testing.assert_array_equal(a[k],b[k])
print('Factor and disturbance paths agree exactly.')

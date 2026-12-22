import numpy as np
from pairscale import scale
from alpha import median_pair
rng=np.random.default_rng(90481)
for t in [2,11,25,40,60,80,100,120,180]:
    for e in [rng.standard_normal((t,86)),rng.standard_t(3,(t,86)),rng.integers(-5,5,(t,86)).astype(float),np.ones((t,86)),np.repeat(np.arange(t,dtype=float)[:,None],86,axis=1)]:
        np.testing.assert_array_equal(scale(e,median_pair),np.array([median_pair(x) for x in e.T]))
print('Exact pairwise quantile verification passed.')

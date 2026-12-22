"""Assemble the paired 15-column cell files and compute the 16th test from their joint rows."""
from pathlib import Path
import numpy as np
from simulate import scenarios
from obes import with_adaptive

def load(cells=Path('runs/full'),partial=False):
    out={}
    for j,par in enumerate(scenarios()):
        path=cells/('%02d.npy'%j)
        if partial and not path.exists(): continue
        arr=np.load(path)
        assert arr.shape==(par[-1],15) and np.isfinite(arr).all()
        out['cell%02d'%j]=with_adaptive(arr)
    return out
if __name__=='__main__':
    d=load()
    np.savez_compressed('main_scores.npz',**d)

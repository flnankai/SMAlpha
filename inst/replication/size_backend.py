"""Optional faster evaluation of the same benchmark scores in the null experiment."""
import numpy as np

def run(Z,Q,h,S,part,backend='fast'):
    if part=='top' and backend=='certificate':
        from xz_robust import top_scores
        return top_scores(Z,Q,h,S)
    if backend!='fast':raise ValueError(backend)
    if part=='sign':
        from fast_sign import SignMap
        evaluate=SignMap(Q,h)
        out=np.empty((len(S)+1,3))
        out[0]=evaluate(Z)
        for i in range(0,len(S),8):
            y=S[i:i+8,:,None]*Z
            y-=Q@(Q.T@y)
            out[1+i:1+i+len(y)]=evaluate(y)
        return out
    if part=='ls':
        from fastols import LSBatch
        return LSBatch(Q,h).batch(Z,Q,h,S,ls_only=True)
    if part=='top':
        from xz_active import top_scores
        return top_scores(Z,Q,h,S)
    raise ValueError(part)

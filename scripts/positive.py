"""Positive line-density estimate for a discrete path-transfer spectrum."""
import numpy as np
from scipy.optimize import brentq

def density(W,p,width,r=.5,return_tilt=False):
    w=np.ravel(W);p=np.ravel(p)
    good=p>0
    w=w[good];p=p[good]
    y=np.log(p)-.5*(w/width)**2
    penalty=r**4/width**2
    def derivative(c):
        v=y-c*w
        q=np.exp(v-v.max())
        return penalty*c-np.sum(q*w)/np.sum(q)
    low,high=-1.,1.
    while derivative(low)>0:
        low*=2
    while derivative(high)<0:
        high*=2
    c=brentq(derivative,low,high)
    q=y-c*w+.5*penalty*c*c
    maximum=q.max()
    rate=np.sqrt(2*np.pi)/width*np.exp(maximum)*np.exp(q-maximum).sum()
    return (rate,c) if return_tilt else rate

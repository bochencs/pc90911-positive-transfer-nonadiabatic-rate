"""Positive spectral convolution of harmonic heat-kernel probabilities."""
import numpy as np
from scipy.special import roots_legendre, ive
from drift import A

def probabilities(f,grid=1024):
    x,w=roots_legendre(f)
    omega=-np.log(.5*(x+1))
    S=.5*w*A/omega
    # Omit work outside [-8,32] after each independent mode.
    E=np.arange(-8*grid,32*grid+1)/grid
    arr=np.zeros_like(E)
    arr[8*grid]=1
    shifts=0
    for s,v in zip(S,omega):
        m=s/np.expm1(8*v)
        a=s+m
        z=2*np.sqrt(m*a)
        kmax=int(22*np.sqrt(a+m)+44+a)
        k=np.arange(-kmax,kmax+1)
        with np.errstate(divide='ignore'):
            p=np.exp(np.log(ive(abs(k),z))+4*k*v-(a+m-z))
        assert np.abs(p.sum()-1)<2e-11
        u=k*v*grid
        l=np.floor(u).astype(int)
        t=u-l
        j=np.concatenate([l,l+1])
        P=np.concatenate([(1-t)*p,t*p])
        out=np.zeros_like(arr)
        for i,y in zip(j,P):
            if y<1e-20 or abs(i)>=len(arr):
                continue
            shifts+=1
            if i>0:
                out[i:]+=y*arr[:-i]
            elif i<0:
                out[:i]+=y*arr[-i:]
            else:
                out+=y*arr
        arr=out
    return E,arr,shifts

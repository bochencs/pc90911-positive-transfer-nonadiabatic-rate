"""Ohmic benchmark sensitivity to line resolution and reference time cutoff."""
import numpy as np
from scipy.special import roots_legendre
import drift
from compound import probabilities
from positive import density

target=drift.rate(0)
for length,order in [(12,400),(16,720),(24,1000)]:
    u,w=roots_legendre(order)
    u=(u+1)*length/2
    v=length*np.real(np.exp(1j*drift.epsilon[:,None]*u)@(drift.gr(0,u)*w))
    print("continuum T",length,"nodes",order,"max relative shift",max(abs(v/target-1)),flush=True)

mesh={f:probabilities(f,2048)[:2] for f in (16,64)}
for coeff in (.10,.125,.15,.175,.20,.225,.25,.275):
    results={}
    for f,(E,p) in mesh.items():
        out=[]
        for x in drift.epsilon:
            h=(.125+coeff*x)/f
            i,j=np.searchsorted(E,[x-20*h,x+20*h])
            out.append(density(E[i:j]-x,p[i:j],h))
        results[f]=np.array(out)
    print(coeff,"max relative drift",max(abs(results[16]/results[64]-1)),"max rel error at 16",max(abs(results[16]/target-1)),flush=True)

import numpy as np
from scipy.linalg import eigh
Lambda=2*np.exp(2)
def heat(x,tau,v):
    d=x[1]-x[0]
    return d/np.sqrt(2*np.pi*tau)*np.exp(-(x[:,None]-x[None,:])**2/(2*tau)-tau*(v[:,None]+v[None,:])/2)

def sample(dx=.075, xmax=92.,tau=.0625, nt=36, nw=60):
    x=np.arange(-14,xmax,dx)
    tau0=heat(x,tau,.5*x*x)
    tau1=heat(x,tau,Lambda*np.exp(-.4*x))
    y,U=eigh(tau0,subset_by_value=(np.exp(-tau*nt),np.inf))
    z,V=eigh(tau1,subset_by_value=(np.exp(-tau*(nw+nt)),np.inf))
    E0=-np.log(y[::-1])/tau
    E1=-np.log(z[::-1])/tau
    weights=(U[:,::-1].T@V[:,::-1])**2
    return E0,E1,weights

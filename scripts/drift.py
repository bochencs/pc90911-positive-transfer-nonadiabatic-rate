import numpy as np
from scipy.special import roots_legendre,loggamma
A=50/(.00198720425864083*300*8)
N=500;T=16
u,w=roots_legendre(N);u=.5*(1+u)*T;w=w*.5*T
epsilon=np.linspace(0,2,1001)*A
def gr(f,u):
 if f==0:
  return np.exp(-A*(np.log(1+1j*u)+2*(loggamma(1+1/8)-loggamma(1+1/8+1j*u/8).real)))
 nodes,weights=roots_legendre(f);t=-np.log((1+nodes)/2);weights*=.5
 return np.exp(-A*np.sum(weights/t*(2*np.sin(u[:,None]*t/2)**2/np.tanh(4*t)+1j*np.sin(u[:,None]*t)),axis=-1))
def rate(f):
 out=gr(f,u)
 return 2*np.real(np.exp(1j*epsilon[:,None]*u)@(out*w))

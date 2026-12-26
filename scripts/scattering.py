import numpy as np
from wall import Lambda
def spectral(energy,states,dx=.01,xmin=-8,xmax=50):
    E=np.ravel(energy)
    q=np.arange(xmin,xmax,dx)
    u=np.exp(-.5*q*q)/np.pi**.25
    prev=np.zeros_like(q)
    H=[]
    for n in range(max(states)+1):
        H.append(u)
        prev,u=u,np.sqrt(2/(n+1))*q*u-np.sqrt(n/(n+1))*prev
    H=np.array(H)[np.array(states)]
    potential=Lambda*np.exp(-.4*q)
    d=dx*dx/6
    S=d*(potential[1]-E)
    prev=np.zeros_like(E)
    cur=1-S
    result=H[:,1].copy()
    for j in range(2,len(q)):
        p=d*(potential[j]-E)
        prev,cur=cur,((2+10*S)/(1-S))*cur-prev
        if q[j]<=20:result+=H[:,j]*cur/(1-p)
        S=p
    c=(1-5*d*E)/(1+d*E)
    ampl=(prev*prev+cur*cur-2*prev*cur*c)/((1-c*c)*(1+d*E)**2)
    return 4/np.sqrt(2*E)*dx**2*result*result/ampl
def reference(eps,beta,dx):
    # Solve the energy-normalized real scattering equation independently.
    E=np.arange(52)+.5
    p=np.exp(-np.outer(beta,E)); p/=p.sum(axis=1,keepdims=True)
    b=p@spectral(E,np.arange(len(E)),dx)
    a=0.
    for j in range(12):
        a+=np.exp(-3*j)*(-np.expm1(-3))*spectral(E[j]+eps,[j]*len(eps),dx)
    return a,b

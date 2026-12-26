import numpy as np
from scipy.special import roots_jacobi, eval_legendre
from scipy.linalg import solve_banded
from wall import Lambda

def reference(eps,beta,p=8,num=56):
    t=np.r_[-1,roots_jacobi(p-1,1,1)[0],1]
    leg=eval_legendre(p,t)
    weights=2/(p*(p+1)*leg**2)
    d=leg[:,None]/leg[None,:]/(t[:,None]-t[None,:]+np.eye(p+1))
    d-=np.diag(d.sum(axis=1))
    half=.5*56/num
    kin=d.T@(weights[:,None]*d)/(2*half)
    n=p*num+1
    q=np.empty(n)
    B=np.zeros(n)
    T=np.zeros((2*p+1,n),complex)
    for m in range(num):
        I=m*p+np.arange(p+1)
        q[I]=-8+(2*m+1+t)*half
        B[I]+=weights*half
        T[p+I[:,None]-I[None,:], I[None,:]]+=kin
    V=Lambda*np.exp(-.4*q)
    u=np.exp(-.5*q*q)/np.pi**.25
    prev=np.zeros_like(q)
    H=[]
    for j in range(52):
        H.append((u*B)[1:])
        prev,u=u,np.sqrt(2/(j+1))*q*u-np.sqrt(j/(j+1))*prev
    def spec(j,energy):
        k=np.sqrt(2*energy)
        M=-T[:,1:].copy()
        M[p]+=(B*(energy-V))[1:]
        M[p,-1]+=.5j*k
        u=solve_banded((p,p),M,H[j],check_finite=False,overwrite_ab=True)
        return k*abs(u[-1])**2
    levels=np.arange(52)+.5
    rates=np.array([spec(j,E) for j,E in enumerate(levels)])
    b=np.exp(-np.outer(beta,levels))@rates*2*np.sinh(.5*beta)
    a=np.array([sum(np.exp(-3*j)*(-np.expm1(-3))*spec(j,j+.5+e) for j in range(10)) for e in eps])
    return a,b

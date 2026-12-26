"""Shifted-lattice midpoint samples for an explicitly coupled quartic bath."""
import numpy as np
from positive import density
from scipy.linalg import eigh

def potential(x,y):
    conf=.5*(x*x+y*y)+.15*x*y*y+.08*y**4
    return conf,conf-1.4*x+.2*y+.5

def sample(n,step,repeats,seed):
    # K(step) via a product of two half steps with a positive interior sample.
    dx=12/n
    grid=dx*(np.arange(n)-n/2+.5)
    x,y=np.meshgrid(grid,grid)
    x=x.ravel(); y=y.ravel()
    v=potential(x,y)
    rng=np.random.default_rng(seed)
    a=rng.random((repeats,2))-.5
    F=[np.zeros((len(x),len(x))) for i in range(2)]
    for ax,ay in a:
        nx=grid+ax*dx;ny=grid+ay*dx
        X,Y=np.meshgrid(nx,ny)
        w=potential(X.ravel(),Y.ravel())
        B=dx*np.exp(-(grid[:,None]-nx)**2/step)/np.sqrt(np.pi*step)
        C=dx*np.exp(-(grid[:,None]-ny)**2/step)/np.sqrt(np.pi*step)
        G=np.kron(C,B)
        for i in range(2):
            A=G*np.exp(-.25*step*v[i][:,None]) * np.exp(-.25*step*w[i][None,:])
            F[i]+=A@A.T/repeats
    data=[]
    for f in F:
        s,U=eigh(f,subset_by_value=(np.exp(-step*13),np.inf),check_finite=False)
        data.append((-np.log(s[::-1])/step,U[:,::-1]))
    (E,U),(L,V)=data
    p=np.exp(-2*E);p/=p.sum()
    w=(U.T@V)**2
    sigma=.35
    r=density(L[None,:]-E[:,None],p[:,None]*w,sigma)
    return E[0],L[0],r
def reference(n):
    # Harmonic oscillator Galerkin check, extra four levels for exact polynomials.
    q=np.diag(np.sqrt(.5*np.arange(1,n+4)),1);q=q+q.T
    q2=(q@q)
    y4=(q2@q2)[:n,:n]
    q=q[:n,:n]
    q2=q2[:n,:n]
    I=np.eye(n);H=np.diag(np.arange(n)+.5)
    base=np.kron(H,I)+np.kron(I,H)+.15*np.kron(q2,q)+.08*np.kron(y4,I)
    shift=-1.4*np.kron(I,q)+.2*np.kron(q,I)+.5*np.eye(n*n)
    E,U=eigh(base);L,V=eigh(base+shift)
    p=np.exp(-2*E);p/=p.sum()
    a=E<20;b=L<20
    w=(U[:,a].T@V[:,b])**2
    r=density(L[b][None,:]-E[a,None],p[a,None]*w,.35)
    return float(E[0]),float(L[0]),float(r)

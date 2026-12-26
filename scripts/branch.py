from bp import spectrum,exact,np
from scipy.special import gammaln
from scipy.optimize import brentq
from positive import density

def asymptotic(freq,lam,beta=3):
    n=1/np.expm1(beta)
    z=np.log((n+1)/(1+np.sqrt(1+n*(n+1))))
    r=(freq-1)/(freq+1)
    def terms(t):
        a=np.exp(-beta+t);b=np.exp(-t*freq)
        v=1-a*b
        return v-r*(b-a),v+r*(b-a),(freq-1)*a*b+r*(freq*b+a)
    c=brentq(lambda x: terms(x)[0],-2.,0.) if r else -np.inf
    t=max(z,c)
    F=lam*((n+1)*np.expm1(-t)+n*np.expm1(t)+2*t)
    H=(1-np.exp(-beta))*np.sqrt(1-r*r)*np.exp(-.5*(freq-1)*t)
    first,second,deriv=terms(t)
    if z>c:
        denom=lam*((n+1)*np.exp(-z)+n*np.exp(z))
        result=H*np.exp(F)*np.sqrt(2*np.pi/(denom*first*second))
    else:
        denom=lam*(-(n+1)*np.exp(-c)+n*np.exp(c)+2)
        result=H*np.exp(F)*np.sqrt(4*np.pi/(denom*deriv*second))
    return result,z,c

def measure(freq,s=1,n=24):
    lam=32*s
    width=.75*(1+np.log(s)/5)
    # Group the second oscillator's lines on a quarter-unit mesh.
    E,w=spectrum(freq,n=n,m=int(200+120*s),beta=3.)
    j=np.rint(4*E).astype(int)
    p=np.bincount((j-j.min()).ravel(),weights=w.ravel())
    y=np.flatnonzero(p)
    k=np.arange(-128,96*s+80)
    m=np.arange(144+12*s)
    b=lam/np.expm1(3.);a=lam+b
    i=k[:,None]+m[None,:]
    mask=i>=0
    i=np.maximum(i,0)
    P=(mask*np.exp(i*np.log(a)-gammaln(1+i)+m*np.log(b)-gammaln(1+m)-a-b)).sum(axis=1)
    W=(y[:,None]+j.min())/4+k[None,:]-2*lam
    prob=p[y,None]*P
    return density(W,prob,width,return_tilt=True)

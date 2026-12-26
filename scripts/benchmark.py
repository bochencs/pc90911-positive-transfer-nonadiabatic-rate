"""Run the four benchmark calculations. Frequencies in the units of each test."""
import sys
import numpy as np
import wall,wall_eval,lobatto,scattering
import compound,drift
import branch,bath
from positive import density

def predissociation():
    eps=np.linspace(0,2*wall.Lambda,501)
    beta=np.linspace(.5,6.,221)
    a,b=lobatto.reference(eps,beta,p=11)
    c,d=scattering.reference(eps,beta,.01)
    print("Lobatto vs Numerov",np.max(abs(c/a-1)),np.max(abs(d/b-1)))
    for dx,xmax,step,H in [(.075,92,.0625,.10),(.06,120,.04,.10),(.05,160,.032,.08)]:
        print('mesh',dx,xmax,step,H,flush=True)
        data=wall.sample(dx,xmax,step)
        y=np.array([wall_eval.measure(data,e,3,H) for e in eps])
        z=np.array([wall_eval.measure(data,0,t,H) for t in beta])
        print('drive',len(y),min(y/a),max(y/a),'samples',y[::100])
        print('temperature',len(z),min(z/b),max(z/b),'samples',z[::44],flush=True)

def spin():
    target=drift.rate(0)
    print('reference',target[::200])
    print('16:64 (short-time unbroadened)',np.max(abs(drift.rate(16)/drift.rate(64)-1)))
    for grid in (1024,2048):
        rates={}
        for f in (8,16,32,64):
            E,p,_=compound.probabilities(f,grid)
            z=[]
            for x in drift.epsilon:
                h=(.125+x/5)/f
                i,j=np.searchsorted(E,[x-20*h,x+20*h])
                z.append(density(E[i:j]-x,p[i:j],h))
            y=rates[f]=np.array(z)
            print('mesh',grid,'modes',f,'ratio range',min(y/target),max(y/target),'samples',y[::200],flush=True)
        print('drift 16:64',np.max(abs(rates[16]/rates[64]-1)),flush=True)

def harmonics():
    for f in (1.,1.5,2.,3.,4.):
        exact=branch.exact(f,32)
        print('frequency',f,'short-time',exact,'comparison',branch.measure(f)[0]/exact)
        for s in (1,2,4,8):
            a,z,c=branch.asymptotic(f,32*s)
            y,t=branch.measure(f,s)
            refined=branch.measure(f,s,n=48)[0]
            print(f's={s}, estimated {y:.10g}, tilt {t:.7g}, instanton {a:.10g}, ratio {y/a:.8g}, a={z:.7g}, b={c:.7g}, variation {y/refined-1:.2e}',flush=True)

def coupled():
    for n in (12,20,28):
        print("Galerkin order",n,bath.reference(n))
    for n,t in [(24,2/3),(30,.5),(36,.4),(42,1/3),(48,.25)]:
        vals=np.array([bath.sample(n,t,2,j) for j in (11,37,85)])
        print("mesh",n,t,"averages",vals.mean(axis=0),"range",np.ptp(vals,axis=0),flush=True)

def spectators():
    # Discrete quartic oscillator Gibbs draws, same initial and final Hamiltonian.
    Q=np.diag(np.sqrt(.5*np.arange(1,44)),1);Q=Q+Q.T
    H=np.diag(np.arange(44)+.5)+.08*np.linalg.matrix_power(Q,4)
    E,U=np.linalg.eigh(H[:40,:40]);prob=np.exp(-3*E);prob/=prob.sum()
    L,V=np.linalg.eigh(H[:40,:40]);cdf=np.cumsum((U.T@V)**2,axis=1)
    rng=np.random.default_rng(20261226)
    # Conditional MC with 1000 spectator labels per replicate.
    ids=rng.choice(len(E),p=prob,size=(100,1000))
    dest=(cdf[ids]<rng.random(ids.shape)[...,None]).sum(axis=2)
    delta=(L[dest]-E[ids]).sum(axis=1)
    data=wall.sample(.06,120,.04)
    tests=[(data[1][None,:]-data[0][:,None],np.exp(-3*data[0][:,None])*data[2]/np.exp(-3*data[0]).sum(),.1)]
    f=4
    G,p=branch.spectrum(f,24,320)
    k=np.arange(-100,260)
    from scipy.special import gammaln
    m=np.arange(160);b=32/np.expm1(3.);a=32+b;i=k[:,None]+m
    w=(np.exp(i*np.log(a)-gammaln(1+i)+m*np.log(b)-gammaln(1+m)-a-b)*(i>=0)).sum(axis=1)
    tests.append((G[p>0][:,None]+k-64,p[p>0][:,None]*w,.75))
    for g,p,h in tests:
        base=density(g,p,h)
        augmented=np.array([density(g+v,p,h) for v in np.unique(delta)])
        print('spectators',ids.shape,'levels used',len(np.unique(ids)),'base',base,'augmented',augmented,'max relative shift',max(abs(augmented/base-1)))

if __name__=='__main__':
    tasks={'wall':predissociation,'spin':spin,'branch':harmonics,'coupled':coupled,'spectators':spectators}
    for k in sys.argv[1:] or tasks:
        print(k,flush=True)
        tasks[k]()

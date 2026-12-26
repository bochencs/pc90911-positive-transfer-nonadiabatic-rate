import numpy as np
from positive import density

def measure(data,eps,beta,H):
    initial,final,overlap=data
    p=np.exp(-beta*initial);p/=p.sum()
    W=final[None,:]-initial[:,None]-eps
    return density(W,p[:,None]*overlap,H)

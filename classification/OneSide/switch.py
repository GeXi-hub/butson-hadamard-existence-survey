"""Exact example checks. The assertions do not need floating point arithmetic."""
import numpy as np
import itertools as it
from collections import Counter
from math import gcd

def matrix(p,h):
    V=np.array(list(it.product(range(p),repeat=3)),dtype=int)
    u,v,x=V.T[:,:,None]
    y,b,j=V.T[:,None,:]
    G=(v+y*u*u)%p
    F=np.where((y!=0)&(G==0),-u,u)
    return (x*y+b*F+j*G+((u==0)&(x==0))*h[j])%p

def check(E,p):
    n=len(E)
    E=((E-E[:,0,None])%p).astype(np.int16)
    mult=Counter()
    for row in E:
        diff=(E-row)%p
        assert (np.sort(diff[diff.any(axis=1)],axis=1)==np.repeat(np.arange(p),n//p)).all()
        mult.update(map(bytes,diff))
    hist=Counter(mult.values())
    assert hist[n]==1
    del hist[n]
    return max(hist),hist[max(hist)]

def count(p):
    t=p**(p-2)+(p-1)*p+p*sum(p**gcd(i,p-1) for i in range(1,p-1))
    assert t%(p*(p-1))==0
    return t//(p*(p-1))-1

if __name__=='__main__':
    for p in [3,5,7,11,13]:
        print(p,count(p))
    for p in [3,5,7]:
        for c in (1,2):
            E=matrix(p,c*np.arange(p)**2)
            r,s=check(E,p),check(E.T,p)
            print('p, c, row statistics, column statistics:',p,c,r,s)
            assert r==(p**3-2*p,p-1)
            if p==3:
                np.savetxt('example'+str(c)+'.txt',E,fmt='%d')

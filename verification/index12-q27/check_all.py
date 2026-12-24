"""Build and verify matrices of index 12 in prime and extension fields.
Requires Python 3.9+ and NumPy. Run without -O so assertions are active.
"""
import json
from pathlib import Path
import numpy as np
root=Path(__file__).resolve().parent

def tables(q):
    # Reduction coefficients for X^e, lowest degree first.
    p,red={25:(5,[2,0]),27:(3,[-1,1,0]),49:(7,[-1,0])}.get(q,(q,[0]))
    e=len(red)
    w=p**np.arange(e)
    u=(np.arange(q)[:,None]//w)%p
    A=((u[:,None,:]+u[None,:,:])%p)@w
    N=(-u%p)@w
    M=np.zeros((q,q),int)
    for i in range(q):
        for j in range(q):
            t=np.convolve(u[i],u[j])
            for k in range(2*e-2,e-1,-1):
                t[k-e:k]+=t[k]*np.array(red)
            M[i,j]=(t[:e]%p)@w
    assert np.all(np.sort(M[1:],axis=1)==np.arange(q))
    inv=(M==1).argmax(axis=1)
    chi=np.full(q,-1,int);chi[M.diagonal()]=1;chi[0]=0
    return p,A,N,M,inv,chi

def build(q,data):
    p,A,N,M,I,C=tables(q)
    B=np.array([[1 if i==0 or j==0 or (i-j)%11 in (1,3,4,5,9) else -1 for j in range(12)] for i in range(12)])
    B*=np.array(data['row_signs'])[:,None]
    assert np.array_equal(B@B.T,12*np.eye(12,dtype=int))
    a=data['a']
    assert len(a)==12 and sorted(k for pair in data['pairs'] for k in pair[:2])==list(range(12))
    x,y=np.arange(q)[:,None],np.arange(q)[None,:]
    E=np.zeros((12*q,12*q),int)
    for j,k,plus,minus in data['pairs']:
        assert sum(e*f*C[A[w,N[v]]] for v,w,e,f in [plus,minus])==0
        for i in range(12):
            v,w,e,f=plus if B[i,j]==B[i,k] else minus
            d=A[w,N[v]]
            assert d and e*C[A[a[i],v]]==f*C[A[a[i],w]]==B[i,j]
            for l,t,r,s in [(j,v,1,N[I[d]]),(k,w,d,d)]:
                z=A[x,M[r,y]]
                block=M[I[2],A[M[s,M[y,y]],N[M[M[z,z],I[A[a[i],t]]]]]]
                E[q*i:q*(i+1),q*l:q*(l+1)]=block
    # taking the constant coefficient is a nonzero F_p-linear functional
    return E,E%p,p,A,N

def check(E,level,count,A=None,N=None):
    n=len(E)
    assert n==level*count and E.min()>=0 and E.max()<level
    for i in range(1,n):
        diff=(E[:i]-E[i])%level if A is None else A[E[:i],N[E[i]]]
        hist=np.bincount((diff+level*np.arange(i)[:,None]).ravel(),minlength=i*level)
        assert (hist==count).all(),(level,i)
    return n*(n-1)//2

def save(name,E):
    path=root/name
    if not path.exists():
        np.savetxt(path,E,fmt='%d',delimiter=',')
    assert np.array_equal(E,np.loadtxt(path,dtype=int,delimiter=','))

if __name__=='__main__':
    assert __debug__
    for key,data in json.loads((root/'parameters.json').read_text()).items():
        q=int(key)
        E,H,p,A,N=build(q,data)
        n=check(E,q,12,A,N)
        check(H,p,12*q//p)
        save(f'E_{12*q}_{p}.csv',H)
        if p!=q:
            save(f'GH_{12*q}_{q}.csv',E)
        print(f'q={q}  BH({12*q},{p})  row pairs={n}  field count=12  phase count={12*q//p}  PASS',flush=True)

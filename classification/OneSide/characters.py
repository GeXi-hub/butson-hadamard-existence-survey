"""Exact enumeration using the dual of V and the lattice of common periods."""
import itertools as it
import collections as co
import math
import numpy as np

def parts(n, m=9):
    if not n:
        yield ()
    for k in range(min(n,m),0,-1):
        for tail in parts(n-k,k):
            yield (k,)+tail

def representative(p):
    s=[]
    for j in p:
        start=len(s)
        s.extend(list(range(start+1,start+j))+[start])
    return s

def mult(p):
    return math.factorial(9)//math.prod(k**n*math.factorial(n) for k,n in co.Counter(p).items())

def encode(t):
    return tuple(sorted(((t-t[:,0,None])%3 @ powers).tolist()))

powers=3**np.arange(9)
shapes=[]; kinds=[]; lookup={}; lines={}; kernels=[]
b,j=np.indices((3,3)).reshape(2,9,1)
for I in it.combinations(range(1,9),2):
    idx0=[0,*I]
    left=sorted(set(range(9))-set(idx0))
    for J in it.combinations(left[1:],2):
        idx1=[left[0],*J]
        idx2=sorted(set(left)-set(idx1))
        a=np.zeros(9,int);a[idx1]=1;a[idx2]=2
        lines[int(a@powers)]=len(lines)
        for s,t in it.product([1,-1],repeat=2):
            x=np.zeros(9,int)
            for group,scale in zip((idx0,idx1,idx2),(1,s,t)):
                x[group]=np.arange(3)*scale
            for lam,c in ((0,0),(0,1),(0,2),(1,0),(-1,0)):
                T=(b*a+j*(x+c*a*a)+lam*j*j*a*a)%3
                key=encode(T)
                if key in lookup:
                    assert lam==0
                    continue
                k=len(shapes)
                shapes.append(T);kinds.append(lam)
                kernels.append([a] if lam else [a,x+c*a*a,x+c*a*a+a,x+c*a*a-a])
                for v in T:
                    lookup.setdefault(encode(T-v),(k,v.copy()))
print(co.Counter(kinds),len(lookup),len(lines))
assert co.Counter(kinds)=={0:840,1:1120,-1:1120}
assert len(lookup)==7560 and len(lines)==280
shapes=np.array(shapes);kinds=np.array(kinds)
def line(v):
    v=v%3
    return lines[int(((v*v[np.flatnonzero(v)[0]])%3)@powers)]
K=[set(line(v) for v in basis) for basis in kernels]
linevec=np.array([[(n//i)%3 for i in powers] for n in lines])
idx=np.array([[*(sorted(k)),*([min(k)]*(4-len(k)))] for k in K])
N=len(shapes); ids=np.arange(N)
# Each character is a sum-zero vector in F_3^9, constant on cycles.
def characters(p):
    w=co.Counter()
    for vals in it.product(range(3),repeat=len(p)):
        if sum(x*n for x,n in zip(vals,p))%3:continue
        # Centralizer of sigma permutes cycles of the same length.
        u=tuple(x for n in sorted(set(p),reverse=True) for x in sorted(vals[i] for i,r in enumerate(p) if r==n))
        w[u]+=1
    for u,m in w.items():
        yield np.repeat(u,p),m

# Z[omega], stored as (a,b) for a+b*omega.
def product(x,y):
    a,b=x; c,d=y
    return (a*c-b*d,a*d+b*c-b*d)

def cycle_data(perm):
    perm=np.asarray(perm)
    offsets=[]; maps=[]
    for T in shapes:
        k,v=lookup[encode(T[:,perm])]
        maps.append(k); offsets.append(-v)
    maps=np.array(maps); offsets=np.array(offsets)
    assert np.array_equal(np.sort(maps),ids)
    assert (kinds==kinds[maps]).all()
    current=ids; total=0; common=K.copy()
    for length in (1,2,3):
        common=[s & K[i] for s,i in zip(common,current)]
        total=total+offsets[current]
        current=maps[current]
        fixed=ids[current==ids]
        inc=[(r,L) for r,i in enumerate(fixed) for L in common[i]]
        ii,ll=np.array(inc,dtype=int).reshape(-1,2).T
        yield fixed,total[fixed],ii,ll

def solve(p):
    cycles=list(cycle_data(representative(p)))
    result=np.zeros((3,2),dtype=np.int64)
    for w,m in characters(p):
        allowed=((linevec@w)%3==0)[idx].all(1)
        vals=[]
        for fixed,offsets,ii,ll in cycles:
            ok=allowed[fixed]
            exponent=(offsets@w)%3
            # Bucket 0 counts all choices, bucket 1+L choices containing L
            # at each position in the cycle.
            mask=ok[ii]
            codes=np.r_[exponent[ok],3*(1+ll[mask])+exponent[ii[mask]]]
            Z=np.bincount(codes,minlength=3*281).reshape(281,3).T
            vals.append((Z[0]-Z[2],Z[1]-Z[2]))
        P,Q,R=vals
        # Correct the all-equal Fourier-plane case in the Mobius sum.
        extra=3*np.sum(allowed[cycles[0][0]] & (kinds[cycles[0][0]]==0))
        for i,pair in enumerate((product(P,product(P,P)),product(P,Q),R)):
            a,b=pair
            result[i]+=m*np.array([a[0]-a[1:].sum()+extra,b[0]-b[1:].sum()])
    assert not result[:,1].any()
    return result[:,0]

if __name__=='__main__':
    totals=np.zeros(3,dtype=np.int64)
    for p in parts(9):
        counts=solve(p)
        print(''.join(map(str,p)),mult(p),*counts,flush=True)
        totals+=mult(p)*counts
    print('Weighted sums',totals)
    den=math.factorial(9)*6
    num=totals@[1,3,2]
    print('Burnside',num,den,divmod(num,den))
    assert num%den==0

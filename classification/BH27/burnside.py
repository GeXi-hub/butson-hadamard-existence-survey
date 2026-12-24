"""Burnside count for the stratum with both projective kernels of size 3. See README.md."""
import numpy as np,itertools as it,collections
def rank(A):
 A=A.copy()%3; r=0
 for v in A.T:
  e=np.flatnonzero(v[r:])
  if not len(e):continue
  t=e[0]+r;A[[r,t]]=A[[t,r]];A[r]*=v[r]; A[r]%=3
  v=v.copy();v[r]=0;A[:]=(A-v[:,None]*A[r])%3;r+=1
 return r
perms=list(it.permutations(range(3)))
I=np.eye(6,dtype=int)
def group(C):
 for p,q in it.product(perms,repeat=2):
  perm=list(p)+[3+i for i in q]
  B=C[list(p),:][:,list(q)]
  W=B*C
  u=W[:,0]; v=W[0,:]*W[0,0]
  if not np.array_equal(W,u[:,None]*v[None,:]):continue
  for s in (1,-1):
   yield perm,s*np.r_[u,v][:,None]*I[perm]
def count(h):
 C=np.ones((3,3),int)
 for i in range(h): C[i,i]=-1
 G=list(group(C));tot=0;T=collections.Counter();nh=collections.Counter()
 for perm,g in G:
  z=0
  for l in it.product(range(3),repeat=6):
   if any(l[i]!=l[perm[i]] for i in range(6)):continue
   B=2*np.diag(l);B[:3,3:]=C;B[3:,:3]=C.T
   A=np.vstack([B,g-I]); n=3**(6-rank(A))
   bad1=(h==0 and not any(l[:3]));bad2=(h==0 and not any(l[3:]))
   if not bad1 and not bad2: n+=2
   else:
    U=I[:3].sum(0);V=I[3:].sum(0)
    if bad1: n-=3**(4-rank(np.column_stack([B,(g-I)@U,(g-I)[:,3:]])))
    if bad2: n-=3**(4-rank(np.column_stack([B,(g-I)@V,(g-I)[:,:3]])))
    if bad1 and bad2:n+=3**(2-rank(np.column_stack([B,(g-I)@U,(g-I)@V])))
   z+=n
   if np.array_equal(g,I):
    nh[6-rank(B)]+=1
  tot+=z; T[z]+=1
 assert tot == (370,1209,559)[h]*len(G)
 print(h,nh,len(G),tot,tot//len(G),T,flush=True)
for i in range(3):count(i)

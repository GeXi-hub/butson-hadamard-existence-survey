# Exact finite-field verification of the matrices in the paper.
import numpy as np
from itertools import combinations, product
import re, pathlib
def field(p, n=None):
 q=p if n is None else p*p
 if n is None:
  a=np.arange(p);add=(a[:,None]+a)%p; mul=(a[:,None]*a)%p
 else:
  a=np.arange(q);u=a%p;v=a//p
  add=(u[:,None]+u)%p+p*((v[:,None]+v)%p)
  mul=(u[:,None]*u+n*v[:,None]*v)%p+p*((v[:,None]*u+u[:,None]*v)%p)
 neg=np.argmax(add==0,axis=1);sub=add[:,neg]
 inv=np.argmax(mul==1,axis=1);sq=mul[a,a]
 chi=np.full(q,-1);chi[sq[1:]]=1;chi[0]=0
 assert np.all(mul[a[1:],inv[1:]]==1)
 return q,add,mul,sub,inv,sq,chi
def verify(E,q):
 n=len(E);assert E.shape==(n,n)
 for i in range(n-1):
  d=SUB[E[i+1:],E[i]]
  counts=np.bincount((d+q*np.arange(n-i-1)[:,None]).ravel(),minlength=(n-i-1)*q)
  assert np.all(counts==n//q),(q,i)
 print(f'GH({n}; EA({q})): verified {n*(n-1)//2} row pairs',flush=True)
def initialize(p,n=None):
 global q,ADD,MUL,SUB,INV,SQ,CHI,X,Y,H
 q,ADD,MUL,SUB,INV,SQ,CHI=field(p,n)
 X=np.arange(q)[:,None];Y=np.arange(q)[None,:];H=INV[2]
def pair(p,n,a,rho,rows):
 initialize(p,n)
 S=np.ones((12,12),dtype=int)
 for i,j in product(range(1,12),repeat=2): S[i,j]=1 if (i-j)%11 in {1,3,4,5,9} else -1
 assert np.array_equal(S@S.T,12*np.eye(12,dtype=int))
 B=np.array(rho)[:,None]*S;E=np.zeros((12*q,12*q),dtype=int)
 assert sorted(c for j,k,*_ in rows for c in (j,k))==list(range(12))
 for j,k,plus,minus in rows:
  assert sum(e*f*CHI[SUB[w,v]] for v,w,e,f in [plus,minus])==0
  for i in range(12):
   v,w,e,f=plus if B[i,j]*B[i,k]==1 else minus;d=SUB[w,v]
   av,aw=ADD[a[i],v],ADD[a[i],w]
   assert d and av and aw and e*CHI[av]==f*CHI[aw]==B[i,j]
   E[i*q:(i+1)*q,j*q:(j+1)*q]=MUL[H,SUB[0,ADD[MUL[SQ[Y],INV[d]],MUL[SQ[ADD[X,Y]],INV[av]]]]]
   E[i*q:(i+1)*q,k*q:(k+1)*q]=MUL[H,SUB[MUL[d,SQ[Y]],MUL[SQ[ADD[X,MUL[d,Y]]],INV[aw]]]]
 verify(E,q)
def weigh(p,n,A,B,eps,T):
 initialize(p,n);A=np.array(A);B=np.array(B);T=np.array(T);eps=np.array(eps)
 assert np.array_equal(T@T.T,3*np.eye(4,dtype=int))
 for I,J,r,s in product(range(4),range(4),range(2),range(2)):
  if I!=J: assert CHI[SUB[B[J,s],A[I,r]]]==T[I,J]*eps[I]**r*eps[J]**s
 ra=eps*CHI[SUB[A[:,1],A[:,0]]];rb=eps*CHI[SUB[B[:,1],B[:,0]]]
 assert ra[0]+ra[2]==ra[1]+ra[3]==rb[0]+rb[3]==rb[1]+rb[2]==0
 E=np.zeros((12*q,12*q),dtype=int)
 def hf(P,r,x):
  d=SUB[P[1],P[0]]
  return (x,SUB[0,MUL[SQ[x],INV[d]]]) if r==0 else (MUL[d,x],MUL[d,SQ[x]])
 for t,i,r,u,j,s in product(range(3),range(2),range(2),range(3),range(2),range(2)):
  L={t:i,(t+1)%3:2+i};R={u:j,(u+1)%3:3-j}
  C=[(L[k],R[k]) for k in L.keys()&R.keys() if L[k]!=R[k]];assert len(C)==1
  I,J=C[0];h1,f1=hf(A[I],r,X);h2,f2=hf(B[J],s,Y);d=SUB[B[J,s],A[I,r]]
  assert d
  ii=(t*4+i*2+r)*q;jj=(u*4+j*2+s)*q
  E[ii:ii+q,jj:jj+q]=MUL[H,SUB[SUB[f2,f1],MUL[SQ[SUB[h2,h1]],INV[d]]]]
 verify(E,q)
def field27():
 # GF(3)[t]/(t^3+2t+1), t^3=t+2. The polynomial has no root.
 p=3;q=27
 assert all((x**3+2*x+1)%3 for x in range(3))
 digits=np.array([[(a//3**i)%3 for i in range(3)] for a in range(q)])
 add=np.empty((q,q),dtype=int);mul=np.empty_like(add)
 for a,b in product(range(q),repeat=2):
  add[a,b]=sum(int(c)*3**i for i,c in enumerate((digits[a]+digits[b])%3))
  c=np.convolve(digits[a],digits[b])
  for i in (4,3):
   c[i-2]+=c[i];c[i-3]+=2*c[i]
  mul[a,b]=sum(int(c[i]%3)*3**i for i in range(3))
 neg=np.argmax(add==0,axis=1);sub=add[:,neg]
 inv=np.argmax(mul==1,axis=1);sq=mul[np.arange(q),np.arange(q)]
 chi=np.full(q,-1);chi[sq[1:]]=1;chi[0]=0
 assert np.all(mul[np.arange(1,q),inv[1:]]==1)
 return q,add,mul,sub,inv,sq,chi

def onefactor(q0):
 # Verify the actual difference distribution, not just the proof's identities.
 global q,ADD,MUL,SUB,INV,SQ,CHI,X,Y,H
 if q0==27:
  q,ADD,MUL,SUB,INV,SQ,CHI=field27()
  X=np.arange(q)[:,None];Y=np.arange(q)[None,:];H=INV[2]
 else: initialize(q0)
 assert q%4==3
 n=q*(q+1);E=np.empty((n,n),dtype=int)
 for i,j in product(range(q+1),repeat=2):
  if i==j: z=SQ[SUB[X,Y]]
  else:
   c=j if i==q else i if j==q else MUL[H,ADD[i,j]]
   four=ADD[2,2] # field element 4; not integer label 4 in GF(27)
   z=SUB[MUL[c,SUB[X,Y]],MUL[SQ[c],INV[four]]]
  E[i*q:(i+1)*q,j*q:(j+1)*q]=z
 # Translation covariance is verified for a generating set of the additive group.
 for t in ([1,3,9] if q==27 else [1]):
  perm=(q*np.arange(q+1)[:,None]+ADD[np.arange(q),t]).ravel()
  assert np.array_equal(E[np.ix_(perm,perm)],E)
 # Normalize the second row inner coordinate to zero.
 reps=0
 for k in range(q+1):
  r=k*q;indices=np.delete(np.arange(n),r)
  d=SUB[E[indices],E[r]]
  counts=np.bincount((d+q*np.arange(n-1)[:,None]).ravel(),minlength=(n-1)*q)
  assert np.all(counts==q+1),(q,k)
  reps+=len(indices)
 print(f'GH({n}; EA({q})): {reps} normalized ordered row pairs, covering {n*(n-1)//2} unordered row pairs',flush=True)
if __name__=='__main__':
    for q0 in (3,7,11,19,23,27,31,43): onefactor(q0)
    pair(7,3,[29,48,3,18,11,37,43,20,44,41,35,38],[-1,-1,-1,1,-1,-1,-1,1,-1,1,-1,-1],[(0,2,(31,43,1,1),(3,27,-1,1)),(1,5,(41,48,-1,-1),(18,24,-1,-1)),(3,9,(39,40,1,1),(10,40,-1,-1)),(4,6,(0,21,-1,-1),(28,33,1,-1)),(7,8,(29,44,-1,1),(6,17,1,-1)),(10,11,(5,25,-1,-1),(30,32,1,-1))])
    weigh(17,None,[(0,13),(6,7),(9,4),(8,5)],[(10,3),(1,12),(16,14),(11,2)],[-1,-1,-1,-1],[[0,1,1,-1],[1,0,-1,-1],[1,1,0,1],[1,-1,1,0]])
    weigh(19,None,[(0,10),(1,2),(18,3),(6,11)],[(7,16),(1,9),(8,4),(6,14)],[-1,1,-1,-1],[[0,1,-1,1],[1,0,1,1],[-1,-1,0,1],[1,-1,-1,0]])
    weigh(5,2,[(4,0),(16,15),(9,19),(8,24)],[(22,2),(5,18),(11,9),(21,20)],[-1,-1,-1,-1],[[0,1,1,-1],[1,0,-1,-1],[1,1,0,1],[-1,1,-1,0]])
    pair(23,None,[0, 1, 6, 21, 2, 8, 7, 13, 9, 17, 12, 11],[1, -1, -1, 1, 1, 1, -1, -1, 1, -1, -1, 1],[(0, 7, (16, 18, 1, 1), (19, 4, -1, 1)), (1, 2, (20, 8, -1, 1), (20, 22, -1, 1)), (3, 8, (13, 5, 1, -1), (13, 5, -1, -1)), (4, 10, (21, 10, -1, -1), (14, 17, -1, 1)), (5, 6, (2, 3, 1, 1), (1, 3, -1, 1)), (9, 11, (7, 6, -1, 1), (0, 9, -1, 1))])
    pair(29,None,[0, 1, 16, 15, 14, 19, 26, 25, 10, 3, 13, 21],[-1, 1, -1, 1, -1, -1, -1, -1, -1, 1, 1, -1],[(0, 6, (28, 24, -1, -1), (26, 21, -1, 1)), (1, 2, (4, 18, -1, 1), (19, 3, -1, 1)), (3, 5, (25, 17, -1, 1), (20, 10, -1, -1)), (4, 8, (7, 2, -1, 1), (7, 2, 1, 1)), (7, 9, (13, 1, -1, -1), (15, 0, -1, 1)), (10, 11, (22, 27, -1, 1), (16, 11, 1, 1))])
    pair(31,None,[0, 1, 7, 12, 27, 19, 17, 6, 15, 26, 18, 4],[1, 1, -1, 1, 1, -1, 1, 1, -1, -1, -1, -1],[(0, 2, (8, 2, 1, 1), (21, 8, -1, 1)), (1, 4, (5, 10, 1, 1), (27, 24, -1, 1)), (3, 10, (3, 14, -1, 1), (1, 20, 1, -1)), (5, 8, (28, 16, 1, 1), (28, 17, 1, -1)), (6, 7, (9, 25, 1, 1), (15, 7, -1, -1)), (9, 11, (11, 4, -1, 1), (19, 30, 1, 1))])
    pair(37,None,[0, 1, 23, 33, 7, 5, 35, 4, 10, 6, 15, 14],[1, 1, 1, -1, 1, -1, 1, -1, -1, -1, -1, -1],[(0, 6, (32, 9, -1, 1), (31, 16, -1, -1)), (1, 11, (34, 26, 1, 1), (5, 30, 1, 1)), (2, 5, (28, 12, 1, 1), (1, 15, 1, 1)), (3, 10, (17, 21, -1, 1), (21, 17, -1, -1)), (4, 8, (25, 11, 1, 1), (6, 19, -1, 1)), (7, 9, (23, 18, -1, -1), (2, 8, -1, 1))])
    pair(41,None,[0, 1, 29, 35, 38, 10, 6, 25, 13, 4, 2, 36],[-1, -1, -1, -1, 1, -1, 1, 1, -1, 1, 1, -1],[(0, 10, (10, 34, -1, 1), (22, 14, -1, 1)), (1, 3, (32, 26, -1, 1), (38, 19, 1, 1)), (2, 5, (17, 30, 1, 1), (24, 20, 1, 1)), (4, 9, (2, 6, -1, 1), (1, 23, 1, -1)), (6, 8, (27, 29, 1, 1), (7, 27, 1, -1)), (7, 11, (28, 39, 1, -1), (36, 31, -1, 1))])
    pair(43,None,[0, 1, 27, 17, 41, 5, 25, 8, 18, 23, 40, 19],[-1, 1, -1, 1, -1, 1, 1, -1, 1, 1, -1, -1],[(0, 2, (42, 17, 1, -1), (35, 27, 1, -1)), (1, 8, (28, 40, 1, -1), (13, 0, -1, -1)), (3, 7, (22, 21, 1, -1), (34, 8, 1, -1)), (4, 5, (9, 10, -1, -1), (32, 12, -1, 1)), (6, 11, (30, 6, 1, -1), (29, 39, 1, -1)), (9, 10, (31, 7, -1, 1), (37, 7, 1, -1))])

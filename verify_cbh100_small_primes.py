"""Python 3 with NumPy and SymPy. Exact finite checks for the general theorem."""
if not __debug__: raise RuntimeError("Assertions must be enabled")
import collections
import itertools as it
import numpy as np
from collections import Counter
assert pow(5,9,361)!=1 and pow(2,18,361)!=1
# f = X^9-2X^7+2X^6+2X^5+2X^4-X^3+2X^2-X-1
P=[]; x=np.eye(9,dtype=int)[0]
for _ in range(19):
 P.append(x)
 x=(np.roll(x,1)+x[-1]*np.array([0,1,-2,1,-2,-2,-2,2,0]))%5
P=np.array(P)
assert np.array_equal(x,P[0]) and len(set(map(tuple,P)))==19
# Test all supports of size 5, using translation to contain 0.
L=np.array([(1,)+s for s in it.product(range(1,5),repeat=4)])
for w in range(1,6):
 for I in it.combinations(range(1,19),w-1):
  assert not np.any(np.all(L[:,:w]@P[[0]+list(I)]%5==0,axis=1))
print("Independent through 5")
for sign in [1,-1]:
 D={}
 for a,b in it.combinations_with_replacement(range(19),2):
  for c,d in it.combinations_with_replacement(range(19),2):
   t=tuple((P[a]+P[b]+sign*(P[c]+P[d]))%5)
   u=np.zeros(19,dtype=int)
   for j,g in [(a,1),(b,1),(c,sign),(d,sign)]:u[j]+=g
   assert D.setdefault(t,tuple(u))==tuple(u)
 print("Distinct coefficient vectors:",sign,len(D))
import sympy as s
x=s.Symbol("x")
P=[x,x-1,x-2,x*x-3*x+1,x*x-4*x+2,x**3-5*x*x+6*x-1,x**3-6*x*x+9*x-3]
W=[380,266,76,110,24,33,20]
D=s.prod(P)
R=s.Poly(s.cancel(500*D-sum(w*s.diff(p,x)*D/p for w,p in zip(W,P))),x)
roots=R.intervals(eps=s.Rational(1,10**7))
assert R.degree()==len(roots)==13
for (l,r),n in roots:
 a=int(l*10**5);l=s.Rational(a,10**5);r=l+s.Rational(1,10**5)
 assert R.eval(l)*R.eval(r)<0
 T=500*l-1010
 # need exp(T)> prod /5^95
 M=s.prod(sum(abs(s.diff(p,x,k).subs(x,l))*(r-l)**k/s.factorial(k) for k in range(4))**w for p,w in zip(P,W))/5**95
 assert (1+T/100000)**100000>M
 print(a)
"""Python 3 + NumPy. Exact F5 certificate for the second moment.
For each point (t,c) the unknown polynomial in k has three coefficients.
On each line c+kt=l the sums weighted by 1 and t must vanish.
Rows are padded to two points and row 0 normalized to {0,1}.
Run with assertions enabled. No floating-point computations.
"""
if not __debug__: raise RuntimeError('Assertions must be enabled')
import itertools as it,numpy as np
from collections import Counter
P=list(it.combinations(range(5),2))
C=Counter()
def ker(A):
 A=np.array(A,dtype=int)%5;B={};i=0
 for j in range(A.shape[1]):
  L=np.nonzero(A[i:,j])[0]
  if not len(L): continue
  v=A[i+L[0]].copy();A[i+L[0]]=A[i];v=v*pow(int(v[j]),-1,5)%5;A=(A-A[:,j,None]*v)%5; A[i]=v;B[j]=i;i+=1
 R=np.eye(A.shape[1],dtype=int)[:,[i for i in range(A.shape[1]) if i not in B]]
 for j,i in B.items():R[j]=-A[i]@R%5
 return R
allpts=list(it.product(range(5),repeat=2))
A=[[int((c+k*t-l)%5==0)*t**i*k**j for t,c in allpts for j in range(3)] for k,l,i in it.product(range(5),range(5),range(2))]
B=ker(A);print(B.shape)
for z in it.product(P,repeat=4):
 S=[(i,j) for i,v in enumerate(((0,1),)+z) for j in v]
 R=B@ker(B[[3*i+j for i,x in enumerate(allpts) if x not in S for j in range(3)]])%5
 if R.shape[1]:
  assert R.shape[1]==1
  U=R.reshape(5,5,3)
  assert np.count_nonzero(np.any(U,axis=2))==10
  L=[len({(j+k*i)%5 for i,j in S if U[i,j]@[1,k,k*k]%5}) for k in range(5)]
  C[tuple(sorted(L))]+=1
print(C)
assert C=={(1,2,2,3,3):100,(2,2,2,2,3):50,(2,2,2,2,2):35}
print("Zero kernels:",10000-sum(C.values()))
# Check the multiplicity step for the third moment.
profiles=set()
for v in it.combinations_with_replacement(range(5),10):
 if sum(v)%5 or sum(i*i for i in v)%5 or sum(i**3 for i in v)%5==0: continue
 profiles.add(tuple(sorted(v.count(i) for i in range(5))))
assert profiles=={(0,1,2,3,4)}
print("Third moment profiles:",profiles)
# Powers of a root of T^5-T^4-T^3+T^2-2T-1 in F_3125
U=[1,0,0,0,0];P=[]
for _ in range(11):
 P.append(U);a,b,c,d,e=U;U=[e,(a+2*e)%5,(b-e)%5,(c+e)%5,(d+e)%5]
assert U==P[0] and len(set(map(tuple,P)))==11
for w in range(1,5):
 L=np.array(list(it.product(range(1,5),repeat=w)))
 for I in it.combinations(range(11),w):
  assert not np.any(np.all(L@np.array([P[i] for i in I])%5==0,axis=1))
def S(v):return tuple(sum(P[i][j] for i in v)%5 for j in range(5))
for n in range(1,4):
 V=list(it.combinations_with_replacement(range(11),n))
 assert len(set(map(S,V)))==len(V)
for sign in [1,-1]:
 D=collections.defaultdict(set)
 for v in it.combinations_with_replacement(range(11),2):
  for w in it.combinations_with_replacement(range(11),2):
   D[tuple((a+sign*b)%5 for a,b in zip(S(v),S(w)))].add(tuple(v.count(i)+sign*w.count(i) for i in range(11)))
 print(sign,collections.Counter(map(len,D.values())))
 for z in D.values():
  if len(z)<2:continue
  V=[tuple(sum(t*P[-i][j] for i,t in enumerate(a))%5 for j in range(5)) for a in z]
  for x in it.product(range(5),repeat=len(z)-1):
   W=tuple(sum((v[j]-V[0][j])*e for e,v in zip(x,V[1:]))%5 for j in range(5))
   assert W not in map(tuple,P)
print("Eleventh roots: passed")

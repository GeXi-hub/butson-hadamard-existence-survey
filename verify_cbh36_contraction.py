"""Finite 3x3 affine carry check used in the p=3 contraction proof."""
from itertools import permutations,product,combinations
from math import gcd
import numpy as np
def rank_mod(A,p):
 A=np.asarray(A,dtype=int).copy()%p
 r=0
 for j in range(A.shape[1]):
  inds=np.flatnonzero(A[r:,j])
  if len(inds)==0: continue
  i=r+inds[0]; A[[r,i]]=A[[i,r]]; A[r]=A[r]*pow(int(A[r,j]),-1,p)%p
  for i in range(A.shape[0]):
   if i!=r:A[i]=(A[i]-A[i,j]*A[r])%p
  r+=1
  if r==len(A):break
 return r
T=[pow(t,3,9) for t in range(3)]
P=list(product(range(3),repeat=2))
L=[];rhs0=[]
for k,l in P:
 points=[(t,(l-k*t)%3) for t in range(3)]
 L.append([int(v in points) for v in P])
 rhs0.append(sum((T[c]+T[k]*T[t]-T[l])//3 for t,c in points)%3)
rank=rank_mod(L,3)
for V in product(list(permutations(range(3))),repeat=3):
 rhs=[(-r-k*sum(V[t][(l-k*t)%3] for t in range(3)))%3 for (k,l),r in zip(P,rhs0)]
 assert rank_mod(np.column_stack([L,rhs]),3)>rank
print("Nonzero constant: all 216 permutation assignments inconsistent; rank",rank)
# After zero moment, support <=3, each row at most one point.
# A nonzero first moment would meet all 3 nonvertical lines through it;
# an affine line with a nonzero value needs >=2 nonzero values, hence >=4 distinct points.
# Verify all 3-point nonzero coefficient functions over F3; point argument also works over extensions.
for n in range(1,4):
 for S in combinations(P,n):
  if len({t for t,c in S})!=n:continue
  for vs in product([1,2],repeat=n):
   assert any(sum(v for (t,c),v in zip(S,vs) if (c+k*t)%3==l)%3 for k,l in P)
print("First moment: all sparse F3 supports ruled out")
# Weight-four sequence in cyclic C12 with odd phase 3^a7^b:
# a nonempty directed difference that occurs once, twice or four times cannot vanish.
# Count supports and show every one has a shift of one of these multiplicities.
for S in combinations(range(12),4):
 counts=[sum((x+d)%12 in S for x in S) for d in range(1,12)]
 assert any(c in (1,2,4) for c in counts)
print("Weight four in C12: 495 supports ruled out")

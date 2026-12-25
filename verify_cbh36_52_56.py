"""Exact necessary-condition check for CBH(36,52) and CBH(36,56).
Run python CBH36_52_56.py with numpy and sympy. No external data.
Bit s selects the inverse entry and negative frequency. The first mask
is normalized by modulation, reflection and conjugation. The second
mask ranges over every nonconstant choice. All exponents are integers.
"""
import tempfile, os
tmp=tempfile.TemporaryDirectory()
base=tmp.name+'/'
import numpy as np,itertools
p=3; deg=6; size=p**deg
# choose irreducible via sympy; polynomial x^6+x+2? check
import sympy as s
x=s.Symbol('x')
for tail in itertools.product(range(3), repeat=6):
 f=s.Poly(x**6+sum(a*x**i for i,a in enumerate(tail)),x, modulus=3)
 if f.is_irreducible:
  print('poly',f,flush=True); break
digits=np.array([[(a//3**j)%3 for j in range(6)] for a in range(size)],dtype=np.int16)
pow3=3**np.arange(6)
add=np.sum((digits[:,None,:]+digits[None,:,:])%3*pow3,axis=2).astype(np.int16)
neg=np.sum((-digits)%3*pow3,axis=1)
def mult(a,b):
 c=np.convolve(digits[a],digits[b])%3
 for i in range(10,5,-1):
  c[i-6:i]=(c[i-6:i]-c[i]*np.array(tail))%3
 return int(sum(c[:6]*pow3))
def power(a,e):
 b=1
 while e:
  if e&1:b=mult(a,b)
  a=mult(a,a);e//=2
 return b
g=next(a for a in range(2,size) if all(power(a,(size-1)//q)!=1 for q in (2,7,13)))
print('gen',g,flush=True)
# Check the two residue embeddings on all normalized ordered pairs.
from math import gcd
for h in [52,56]:
 u=next(i for i in range(1,h,4) if gcd(i,h)==1 and i not in {a*pow(3,j,h)%h for j in range(6) for a in (1,-1)})
 print(h,u)
 R=np.array([power(g,(size-1)//h*a) for a in range(h)],dtype=np.int16)
 def key(m,t,X):
  K=0
  for s in range(4):
   Z=R[((X+np.arange(4)[:,None]*s*(h//4))*t*(-1 if m>>s&1 else 1))%h]
   w=add[add[Z[0],Z[1]],add[Z[2],Z[3]]]
   K+=w.astype('int64')*729**s
  return K
 X=np.indices((1,h,h,h),dtype=np.int32).reshape(4,-1)
 for m in (1,3,5):
  a=key(m,1,X);ii=a.argsort();aa=a[ii];pairs=[]
  for b in range(h):
   z=key(m,1,X+b)
   l,r=aa.searchsorted(z),aa.searchsorted(z,'right')
   for v in np.where(l<r)[0]:
    for j in ii[l[v]:r[v]]:
     if b or j!=v:pairs.append((j,v+b*h**3))
  print('mask',m,len(pairs),flush=True)
  A,B=np.array(pairs).T
  def mat(v):return np.array([v//h**3%h,(v//h**2+v//h**3)%h,(v//h+v//h**3)%h,(v+v//h**3)%h])
  Y,W=mat(A),mat(B)
  for n in range(1,15):
   q=key(n,u,Y)==key(n,u,W)
   if q.any():
    assert h==56
    print(n,q.sum(),np.unique((Y[:,q]-W[:,q])%h),flush=True)
    np.savez(base+'p%d_%d_%d'%(h,m,n),Y=Y[:,q],W=W[:,q])
# Build ordered triples from pair intersections. Constant triples are
# added as the zero energy vector later. Cyclic order is restored below.
import glob,numpy as np,collections
for f in sorted(glob.glob(base+'p56_*.npz')):
 data=np.load(f);Y,W=data['Y'].T,data['W'].T
 G=collections.defaultdict(set)
 for a,b in zip(Y,W):G[tuple(a)].add(tuple(b))
 def others(b):return {tuple((np.array(c)+b[0])%56) for c in G[tuple((np.array(b)-b[0])%56)]}
 T=[]
 for a in G:
  for b in G[a]:
   T.append((a,a,b))
   for c in G[a]&others(b):T.append((a,b,c))
 print(f,len(G),len(T),collections.Counter(map(len,G.values())).most_common(5),flush=True)
 np.save(f[:-4],np.array(T,dtype=np.int16))
# Reduce triples by cyclic shifts and a common phase. Both orientations
# are included, so repeated entries may occur in any two positions.
import sympy as sp
for f in sorted(glob.glob(base+'p56_*.npy')):
 T=np.load(f)
 # normalize cyclic shifts of j and y, and common phase
 T=np.concatenate([T,T[:,[0,2,1]]])
 if len(T)>10000:
  for axis in (2,1):
   def norm(T):
    return ((T-T[:,0:1,0:1])%56).reshape(-1,12)
   vs=norm(T)
   for j in range(1,T.shape[axis]):
    w=norm(np.roll(T,j,axis))
    q=(vs!=w).argmax(1);k=np.arange(len(vs))
    mask=vs[k,q]>w[k,q];vs[mask]=w[mask]
   T=np.unique(vs,axis=0).reshape(-1,3,4)
 print(f,len(T),flush=True)
 np.save(f[:-4]+'red',T)
# Modular energy and cubic test. Nonzero energies allow division.
# If any one-sided zero occurs, we conservatively skip the zero test
# for that whole prime. Multiplications in the cubic test use Python ints.
import numpy as np,sympy as sp,glob
for f in sorted(glob.glob(base+'p56_*red.npy')):

 T=np.load(f);T=np.concatenate([T,np.zeros((1,3,4),int)])
 V=[];mod=[]
 for P in [2689,3697,337]:
  assert sp.isprime(P) and (P-1)%168==0
  g=pow(int(sp.primitive_root(P)),(P-1)//168,P)
  R=np.array([pow(g,i,P) for i in range(168)],dtype=np.int64)
  bad=0
  for s in range(4):
   for e in [1,-1]:
    U=R[(T*3+np.arange(4)*42*s+np.arange(3)[:,None]*56*e)%168].sum((1,2))%P
    W=R[(-T*3-np.arange(4)*42*s-np.arange(3)[:,None]*56*e)%168].sum((1,2))%P
    bad+=np.sum((U==0)!=(W==0))
    V.append((U*W)%P);mod.append(P)
  A,ix,inv=np.unique(np.array(V).T,axis=0,return_index=True,return_inverse=True)
  if len(V)==8:
   D={tuple(v):i for i,v in enumerate(A)}
   sol=[(i,j,D[tuple(z)]) for i,v in enumerate(A) for j,z in enumerate((36-v-A)%P) if j>=i and D.get(tuple(z),-1)>=j]
  else:
   from itertools import product
   ids=[np.unique(inv[old==i]) for i in range(num)]
   sol=[q for z in sol for q in product(*(ids[i] for i in z)) if np.all((A[list(q),-8:].sum(0)-36)%P==0)]
  old=inv;num=len(A)
  t=np.arange(1,P-1)
  def ok(a,b,c,k):
   a,b,c=map(int,(a,b,c))
   if a*b*c==0:return bad or sum(x!=0 for x in (a,b,c))!=2
   for x in t[((a*b+b*c*t)*(t+1)-c*a*t)%P==0]:
    x=int(x)
    if pow(-int(R[-56 if k%2==0 else 56])*a*b*c*x**2*(x+1)**2,(P-1)//3,P)==1:return True
   return False
  left=[z for z in sol if all(ok(*A[list(z),k-8],k) for k in range(8))]
  print(f,P,g,bad,len(A),len(sol),len(left),flush=True)
  sol=left
  if not left:break
 assert not sol, (f,sol)
assert len(glob.glob(base+'p56_*red.npy'))==17
print("PASS: both orders of phase excluded.")
tmp.cleanup()

"""Exact GF(3^d) pair screen: every mask with <=2 inverse frequencies;
complements reduce by entrywise inversion plus j -> -j.
For each pair normalize a[0]=1; enumerate D0,D1 and solve direct Fourier equations.
"""
import itertools as it
from math import lcm
import sympy as sp
from collections import defaultdict
def paircheck(h):
 n=lcm(4,h);x=sp.Symbol('x');f=sp.Poly(sp.cyclotomic_poly(n,x),x,modulus=3).factor_list()[1][0][0];d=f.degree()
 def pack(v):return (sum(1<<i for i,a in enumerate(v) if a%3==1),sum(1<<i for i,a in enumerate(v) if a%3==2))
 def add(u,v):
  a,b=u;c,e=v
  return ((a&~(c|e))|(c&~(a|b))|(b&e),(b&~(c|e))|(e&~(a|b))|(a&c))
 def neg(u):return u[::-1]
 def sub(u,v):return add(u,neg(v))
 def sm(*xs):
  out=(0,0)
  for v in xs:out=add(out,v)
  return out
 v=[1]+[0]*(d-1);P=[]
 for _ in range(n):
  P.append(pack(v));v=[(a-v[-1]*int(f.nth(j)))%3 for j,a in enumerate([0]+v[:-1])]
 assert pack(v)==P[0] and len(set(P))==n
 # f irreducible, t primitive n-th root
 R=P[::n//h];i=P[n//4]
 # multiplication by i via shift polynomial on pair input represented as differences.
 im={};D=defaultdict(set)
 for a,b in it.product(range(h),repeat=2):
  z=sub(R[a],R[b]); w=sub(R[-a],R[-b]);e=(a-b)%h
  D[z].add((w,e));im[z]=sub(P[(a*n//h+n//4)%n],P[(b*n//h+n//4)%n])
 zero=(0,0); im[zero]=zero
 # GF9 as x+iy, i^2=-1
 def cadd(u,v):return ((u[0]+v[0])%3,(u[1]+v[1])%3)
 def cmul(u,v):return ((u[0]*v[0]-u[1]*v[1])%3,(u[0]*v[1]+u[1]*v[0])%3)
 def cneg(u):return ((-u[0])%3,(-u[1])%3)
 def csub(u,v):return cadd(u,cneg(v))
 def cinv(u):return next(v for v in it.product(range(3),repeat=2) if cmul(u,v)==(1,0))
 ip=[(1,0),(0,1),(2,0),(0,2)]
 def mul(c,z):
  a,b=c
  return add(z if a==1 else neg(z) if a==2 else zero,im[z] if b==1 else neg(im[z]) if b==2 else zero)
 def phase(k,z):
  if k%4==0:return z
  if k%4==1:return im[z]
  if k%4==2:return neg(z)
  return neg(im[z])
 allR=set()
 for k in range(3):
  for S in it.combinations(range(4),k):
   good={0};count=0
   if k==0: print(h,S,good,flush=True);continue
   for b0 in range(h):
    z0=sub(R[0],R[b0]);w0=sub(R[0],R[-b0]);e0=-b0%h
    if k==1:
     ds=[(z0,phase(-S[0],z0),phase(-2*S[0],z0),phase(-3*S[0],z0))]
    else:
     s,t=[j for j in range(4) if j not in S]
     a,b,c,e=ip[2*s%4],ip[3*s%4],ip[2*t%4],ip[3*t%4]
     inv=cinv(csub(cmul(a,e),cmul(b,c)))
     # rhs -D0-i^s D1 and -D0-i^t D1
     a0=cmul(inv,csub(b,e));a1=cmul(inv,csub(cmul(b,ip[t]),cmul(e,ip[s])))
     b0c=cmul(inv,csub(c,a));b1=cmul(inv,csub(cmul(c,ip[s]),cmul(a,ip[t])))
     ds=((z0,z1,add(mul(a0,z0),mul(a1,z1)),add(mul(b0c,z0),mul(b1,z1))) for z1 in D)
    for zs in ds:
     if any(z not in D for z in zs[1:]):continue
     for w_es in it.product(*(D[z] for z in zs[1:])):
      ws=[w0]+[v[0] for v in w_es]
      if any(sm(*(phase(-s*j,w) for j,w in enumerate(ws)))!=zero for s in S):continue
      # assert direct equations too (im defined because zs legal)
      assert all(sm(*(phase(s*j,z) for j,z in enumerate(zs)))==zero for s in range(4) if s not in S)
      good.update([e0]+[v[1] for v in w_es]);count+=1
   print(h,S,count,sorted(good),flush=True);allR.update(good)
 print('ALL',h,sorted(allR),flush=True)
 assert allR<={0} if h==77 else allR<={0,7,21,49,63} if h==70 else allR<=set(range(0,65,5))
for h in [65,70,77]:paircheck(h)

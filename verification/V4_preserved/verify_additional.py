"""Exact checks of exceptional fields and analytic inequalities in V4."""
from itertools import combinations
from fractions import Fraction as F
from math import isqrt,prod

def field(q,p,rel):
 e=1
 while p**e<q:e+=1
 assert p**e==q
 def dec(a):return [(a//p**i)%p for i in range(e)]
 def enc(a):return sum((c%p)*p**i for i,c in enumerate(a))
 def add(a,b):return enc([x+y for x,y in zip(dec(a),dec(b))])
 def neg(a):return enc([-x for x in dec(a)])
 def mul(a,b):
  if e==1:return a*b%p
  c=[0]*(2*e-1)
  for i,x in enumerate(dec(a)):
   for j,y in enumerate(dec(b)):c[i+j]+=x*y
  for i in reversed(range(e,2*e-1)):
   for j,z in enumerate(rel):c[i-e+j]+=c[i]*z
  return enc(c[:e])
 def powr(a,k):
  y=1
  while k:
   if k&1:y=mul(y,a)
   a=mul(a,a);k//=2
  return y
 assert all(powr(a,q-1)==1 for a in range(1,q))
 def chi(a):
  if not a:return 0
  x=powr(a,(q-1)//2);assert x in [1,p-1]
  return 1 if x==1 else -1
 def det(v,w):return add(mul(v[0],w[1]),neg(mul(v[1],w[0])))
 def dot(v,w):return add(mul(v[0],w[0]),mul(v[1],w[1]))
 return add,neg,mul,chi,det,dot
rels={25:(5,[3,0]),27:(3,[1,1,0]),49:(7,[6,0]),81:(3,[1,1,0,0])}
def checks(q,rows,cols,h):
 p,rel=rels.get(q,(q,[]));add,neg,mul,chi,det,dot=field(q,p,rel)
 R=[(0,1) if a==-1 else (1,neg(a)) for a in rows]
 C=[(b,1) for b in cols]
 assert all(det(a,b) for T in [R,C] for a,b in combinations(T,2))
 s=[chi(dot(v,C[0])) for v in R]
 assert all(s[i]*chi(dot(v,w))==(-1 if h==2 and i>=4 and j>=4 else 1) for i,v in enumerate(R) for j,w in enumerate(C))
 if q%4==1:
  for T,signs in [(R,s),(C,[1]*len(C))]:
   for i in range(0,len(T),4):
    a,b,c,d=T[i:i+4];v=prod(signs[i:i+4])
    vals=[v*chi(det(a,b))*chi(det(c,d)),v*chi(det(a,c))*chi(det(b,d)),v*chi(det(a,d))*chi(det(b,c))]
    # For h=1 only mixedness is needed; h=2 small q uses nonsquare determinant for mixed groups.
    assert abs(sum(vals))==1,(q,vals)
for q,t,Y in [(25,7,[12,15,17,24]),(27,3,[6,7,8,19]),(29,2,[4,13,16,20]),(37,2,[7,16,21,25]),(41,3,[2,5,21,40]),(49,9,[2,3,7,8]),(53,2,[7,10,16,25]),(61,2,[5,14,15,16]),(73,5,[2,3,4,9]),(81,3,[2,10,16,21])]:
 checks(q,[-1,0,1,t],Y,1)
checks(73,[-1,0,1,5,21,30,50,70],[12,18,27,48,16,35,61,64],2)
checks(81,[-1,0,1,9,15,29,49,54],[14,16,51,52,26,53,58,68],2)
# q=23, two recursive copies, all coordinate entries nonzero squares.
q=23;Z=[(1,3),(1,9)]
for a,b,c,d in [(3,1,13,20),(16,12,15,7)]:
 assert (a*d-b*c)%q==1 and (a+d)%q==0
 Z+=[((a*x+b*y)%q,(c*x+d*y)%q) for x,y in Z]
assert len(Z)==8 and all(x*y and pow(x,11,q)==pow(y,11,q)==1 for x,y in Z)
assert all((a*d-b*c)%q for (a,b),(c,d) in combinations(Z,2))
# Exact rational upper/lower inequalities, conservative thresholds that match the certificate files.
q=1100000;h=4;l=7
a=F(q-3,q+1);alpha=1-F(q+1,4*(q-2));m=isqrt(q)
B=lambda s:(s-3)*2**(s-2)+1
U=a**(-h*l)*alpha**(-h)*F(1,2**14)*prod(1+F(B(s),m) for s in range(3,7))*(1+F(B(l),m))**16
mu=F(q-15,2**15)
assert F(3,1)/mu < F(3,10)**2
L=F(1,4)*prod(1-F(3,10)-F(i)/mu for i in range(l))
assert 0<U<F(14,10000)<F(75,10000)<L
N=F(98500-7,128)
assert N*(N-1)>6*98500
assert F(2048-7,128)>15
assert F(160**2,128)-F(11,10)*160-F(135,128)>0
assert (F(89-3,8)-1)**2>89
print('13 exceptional field records (GH16: 11, GH32: 2) and exact threshold inequalities passed.')
# Check that the exceptional lists cover every odd prime-power gap.
def pp(q):
 for p in range(2,isqrt(q)+1):
  if q%p==0:
   while q%p==0:q//=p
   return q==1
 return q>1
assert {q for q in range(23,89,2) if pp(q) and (q<31 or q%4==1)}=={23,25,27,29,37,41,49,53,61,73,81}
assert {q for q in range(71,89,2) if pp(q) and q%4==1}=={73,81}
assert {q for q in range(271,307,2) if pp(q)}=={271,277,281,283,289,293}
for p,J,K in [(281,(1,0,0,-1),(15,236-15**2,1,-15)),(293,(0,2,1,0),(60,285-60**2,1,-60))]:
 for a,b,c,d in [J,K]: assert (a*d-b*c)%p
print('All exceptional gap sets and special outer determinants passed.')

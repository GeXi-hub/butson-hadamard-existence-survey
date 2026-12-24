# Pure Python, run without -O
from itertools import combinations, combinations_with_replacement,product
from collections import Counter,defaultdict
from math import gcd
N=128
lines=[]
for line in open('lines.txt'):
 t=list(map(int,line.split()));lines.append((tuple(x*64 for x in t[:16]),tuple(t[16:])))
assert len(lines)==33
R=(0,64,64,0)*4
zero=(0,)*16
def proj(x):return tuple(x[i]-x[4*(i//4)] for i in range(16))
def P(x):return tuple(i%128 for i in proj(x))
def sub(x,y):return tuple((a-b)%N for a,b in zip(x,y))
def at(l,t):return tuple((a+t*b)%N for a,b in zip(*l))
def ort(x):return all((x.count(t)-x.count(t+64))%5==0 for t in set(i%64 for i in x))
def order(x):return N//gcd(N,*x)
def det(r,s):return r[0]*s[1]-s[0]*r[1]
def det3(r,s,t):return r[0]*det(s[1:],t[1:])-s[0]*det(r[1:],t[1:])+t[0]*det(r[1:],s[1:])
def minor(u,v):return next((abs(det(r,s)) for r,s in combinations(list(zip(u,v)),2) if det(r,s)),0)
for a,d in lines:
 assert set(a)<={0,64} and max(d)-min(d)<=2 and 1 in d and max(map(abs,d))<=2
 assert 1 in map(abs,proj(d))
 assert any(n%5 for n in Counter(d).values())
 assert all(not ort(tuple(t*x%128 for x in d)) for t in (32,96))
for (a,u),(b,v) in combinations(lines,2):
 assert minor(u,v) in (1,2,3)
for (a,u),(b,v) in combinations_with_replacement(lines,2):
 m=minor(proj(u),proj(v))
 assert m in (0,1,2,3)
 if not m:assert proj(u) in (proj(v),tuple(-x for x in proj(v)))
low4=range(0,128,32)
raw=Counter(at(l,t) for l in lines for t in low4)
L={v for v in raw if P(v)!=R}
assert sum(raw.values())-len(raw)==51 and len(raw)-len(L)==4
assert all(order(v)<=2 for v in raw if P(v)==R or raw[v]>1)
fib=Counter(map(P,L));assert zero not in fib and max(fib.values())==2
assert sum(t==2 for t in fib.values())==2
# No two projected lines coincide: this also follows from the fiber counts.
print('intersections: 51 duplicate occurrences, 4 row points')
# Three distinct cosets. If three distinct directions are dependent,
# setting the third parameter to zero leaves no solution.
for i,j,k in combinations(range(33),3):
 a,u=lines[i];b,v=lines[j];c,w=lines[k]
 m=next((abs(d) for r,s,t in combinations(list(zip(u,v,w)),3) if (d:=det3(r,s,t))),0)
 assert m<=3
 if m==0:assert not any(sub(at(lines[i],x),at(lines[j],y))==c for x,y in product(low4,repeat=2))
links=[]
for i,(a,d) in enumerate(lines):
 for t in low4:
  x=tuple(t*r%128 for r in d)
  if x in L or P(x)==R:links.append((i,t))
assert links==[(10,64),(16,64),(17,64),(28,64)]
parallel=[]
for i,j in combinations_with_replacement(range(33),2):
 a,u=lines[i];b,v=lines[j]
 if not minor(proj(u),proj(v)):
  for t in low4:
   if P(sub(at(lines[i],t),b))==R:parallel.append((i,j,t))
assert parallel==[(10,10,64),(17,17,64)]
G=L|{sub(v,u) for v in L for u in L if P(sub(v,u))==R}
A={v:{u for u in G if sub(v,u) in G} for v in G}
for B in A.values():
 for x,y in combinations(B,2):assert len(A[x]&A[y])<=3
 for x,y,z in combinations(B,3):
  assert len(A[x]&A[y]&A[z])<=2
  assert y not in A[x] or z not in A[x] or z not in A[y]
print('triangle graph checks passed')
# Low shifts: at least one L-L pair. Parallel high parameters cannot
# interact with finite endpoints of order <=8 (test with order 32).
W={at(l,t) for l in lines for t in range(0,128,4) if P(at(l,t))!=R}
small={v for v in W if order(v)<=8}
Y={sub(v,u) for v in small for u in small if order(sub(v,u))<=4 and P(v)!=P(u) and ort(sub(v,u))}
def clique(V,k):
 if not k:return True
 while len(V)>=k:
  x=V.pop()
  if clique([u for u in V if ort(sub(u,x))],k-1):return True
 return False
for y in Y:
 U={v for v in W if sub(v,y) in W or P(sub(v,y))==R}
 U|={sub(y,v) for v in list(U)}
 assert not clique(list(U),5)
 assert not any(ort(sub(v,u)) for v in U if order(v)==32 for u in U if order(u)<=8)
 assert sum(any(tuple(t*r%128 for r in d)==y for t in low4) for a,d in lines)<=2
print('low shifts checked',len(Y))
for (a,u),(b,v) in combinations(lines,2):
 if not minor(proj(u),proj(v)):
  assert all(P(at((a,u),t))!=P(b) for t in low4)
for a,d in lines:
 assert all(at((a,d),t)!=zero for t in low4)
print('no coincident projected lines or lines through zero')

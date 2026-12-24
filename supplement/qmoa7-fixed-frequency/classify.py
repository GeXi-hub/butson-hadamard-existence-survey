from itertools import combinations,product
from collections import Counter
from math import gcd
P=[set(map(int,line.split())) for line in open('cubes.txt')]
M=[p for p in P if not any(p<q for q in P)]
print(Counter(map(len,P)),Counter(map(len,M)))
def vec(x):return tuple(x>>i&1 for i in range(16))
def de(x):return tuple(x[4*i+j]-x[4*i]-x[j]+x[0] for i in (1,2,3) for j in (1,2,3))
def sub(x,y):return tuple(a-b for a,b in zip(x,y))
def hd(t):
 return all(sum(t[4*i+k]^t[4*j+k] for k in range(4))==2 for i,j in combinations(range(4),2))
H=[vec(x) for x in range(0,65536,2) if x&0x111f==0 and hd(vec(x))]
B=[tuple(int(i in a and j in b) for i in range(4) for j in range(4)) for a,b in product(combinations(range(1,4),2),repeat=2)]
T=[(de(h),de(b)) for h,b in product(H,B) if all(sum(1-2*(h[4*i+k]^h[4*j+k]) for k in range(4) if b[4*i+k]-b[4*j+k]==v)==0 for i,j in combinations(range(4),2) for v in [-1,0,1])]
assert len(H)==6 and len(T)==18
assert all(sum(h0==de(h) for h0,b in T)==3 for h in H)
print(len(H),len(T))
# distinct pairs of dephased Hadamard families
Q=set()
for (h,b),(k,c) in product(T,repeat=2):
 Q.add((tuple(i^j for i,j in zip(h,k)),*sorted((b,c))))
assert len(Q)==162
print(len(Q))
N=128
def norm(L):
 a,d=L
 j=next(j for j,v in enumerate(d) if v)
 if d[j]<0:d=tuple(-v for v in d)
 assert d[j]==1
 return tuple((i-a[j]*v)%N for i,v in zip(a,d)),d
def solve(E,n):
 E=set(tuple(row[:n])+(row[-1]%2,) for row in E)
 if (0,)*n+(1,) in E:return
 E.discard((0,)*(n+1))
 if not E:
  if n==2:raise ValueError('plane')
  yield (0,)*n,(1,)*n
  return
 a=next(iter(E))
 def ok(x):return all((sum(i*j for i,j in zip(x,row))+row[-1]*N//2)%N==0 for row in E)
 if n==1:
  assert abs(a[0])<N
  for i in range(N):
   if ok((i,)):yield (i,),()
  return
 x,y=a[:2]
 D=next((x*v-y*u for u,v,t in E if x*v-y*u),0)
 assert abs(D)<N
 if D:
  L=2*(D&-D)
  for p in product(range(0,N,N//L),repeat=2):
   if ok(p):yield p,()
 else:
  g=gcd(x,y);d=(y//g,-x//g)
  assert g<N
  # primitive direction has an odd coordinate
  j=0 if d[0]%2 else 1
  for i in range(N):
   p=(0,i) if j==0 else (i,0)
   if ok(p):yield p,d
def combine(x,A,p):return tuple((a*N//2+sum(u*v for u,v in zip(b,p)))%N for a,b in zip(x,zip(*A))) if A else tuple(t*N//2 for t in x)
def eq(x,A,h,b,c):
 rows=[tuple(u)+(v-w,) for u,v,w in zip(zip(*map(de,A)) if A else [()]*9,de(x),h)]
 i=next(k for k in range(9) if b[k] and (b==c or not c[k]))
 j=next(k for k in range(9) if c[k] and not b[k]) if b!=c else None
 return [sub(sub(r,rows[i]) if t else r,rows[j]) if u and j!=None else sub(r,rows[i]) if t else r for r,t,u in zip(rows,b,c)]
points=set();lines=set()
for p in M:
 x=min(p);m=[a^x for a in p if a!=x];A=[vec(y) for y in m if not any(z!=y and y&z==z for z in m)]
 if len(A)==3:continue
 for q in Q:
  for u,d in solve(eq(vec(x),A,*q),len(A)):
   base=combine(vec(x),A,u)
   if not d:points.add(base)
   else:lines.add(norm((base,tuple(sum(i*j for i,j in zip(b,d)) for b in zip(*A)))))
print(len(points),len(lines),Counter(max(map(abs,d)) for a,d in lines))
def row(a):return all((a[i]-a[i//4*4])%N==[0,N//2,N//2,0][i%4] for i in range(16))
def at(L,k):return tuple((v+k*w)%N for v,w in zip(*L))
def contains(L,p):
 j=next(i for i,x in enumerate(L[1]) if x)
 return at(L,p[j])==p
lines=sorted(l for l in lines if not(row(l[0]) and row(at(l,1))))
print(len(lines),len([p for p in points if not row(p) and not any(contains(l,p) for l in lines)]))
print(Counter(v for a,d in lines for v in a),Counter(max(map(abs,d)) for a,d in lines))
assert len(lines)==33 and all(set(a)<={0,64} for a,d in lines)
assert all(all(v%16==0 for v in p) and (row(p) or any(contains(l,p) for l in lines)) for p in points)
assert all(any(d[i]!=0 and d[i]!=d[i//4*4] for i in range(16)) for a,d in lines)
with open('lines.txt') as f:
 for a,d in lines:assert list(map(int,f.readline().split()))==[t//64 for t in a]+list(d)
 assert not f.read().strip()
print('PASS: exact list of 33 lines')

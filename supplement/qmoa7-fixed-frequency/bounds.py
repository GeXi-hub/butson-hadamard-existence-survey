# Test coefficient bounds for affine membership in the 33 lines.
from itertools import combinations
rows=[list(map(int,l.split()))[16:] for l in open('lines.txt')]
D=list(zip(*rows))
def sub(x,y):return tuple(a-b for a,b in zip(x,y))
def mul(n,x):return tuple(n*i for i in x)
B={sub(u,v) for u in D for v in D}
def norm(v):return max(map(abs,v))
assert max(map(norm,B))<=2
def test(i,j):
 for r in B:
  if r[i]!=1 or r[j]!=0:continue
  for s in B:
   if s[i]!=0 or s[j]!=1:continue
   if all(norm(sub(sub(v,mul(v[i],r)),mul(v[j],s)))<=3 for v in D):return True
 return False
for i,j in combinations(range(33),2):
 values={(v[i],v[j]) for v in D}
 if (i,j)==(14,19):assert values=={(0,0),(1,1),(0,2)}
 elif (i,j)==(23,27):assert values=={(0,0),(1,1),(-1,1)}
 else:assert test(i,j)
Q=[sub(v,D[4*(k//4)]) for k,v in enumerate(D)]
for i in range(33):
 assert any(all(norm(sub(v,mul(v[i],r)))<=3 for v in Q) for r in [mul(u[i],u) for u in Q if abs(u[i])==1])
print('all 526 regular pairs, 2 exceptional pairs and 33 mixed cases passed')

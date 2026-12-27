from itertools import combinations,product
from collections import Counter
q=11
def sets(k):return list(combinations(range(1,11),k))
def canon(A):return A==min(tuple(sorted(t*x%q for x in A)) for t in range(1,q))
def eqs(A,B,C):return [w for w in product(*[(0,)+x for x in [A,B,C]]) if sum(w)%q==0]
def matr(A,B,C,W):
 ix={(i,x):j for j,(i,x) in enumerate((i,x) for i,S in enumerate([A,B,C]) for x in S)};rows=[]
 for w in W:
  R=[0]*len(ix)
  for i,x in enumerate(w):
   if x:R[ix[(i,x)]]=1
  rows.append(R)
 return rows
def rank(rows,p):
 if not rows:return 0
 a=[list(r)for r in rows];n=len(a[0]);i=0
 for j in range(n):
  pivot=next((k for k in range(i,len(a))if a[k][j]%p),None)
  if pivot is None:continue
  a[i],a[pivot]=a[pivot],a[i];x=pow(a[i][j],-1,p);a[i]=[(v*x)%p for v in a[i]]
  for k in range(i+1,len(a)):
   x=a[k][j]%p
   if x:a[k]=[(u-x*v)%p for u,v in zip(a[k],a[i])]
  i+=1
  if i==len(a):break
 return i
def degree(A,B,C,W):return all(sum(w[i]==x for w in W)>=2 for i,S in enumerate([A,B,C])for x in S)
assert __debug__
cnt=0
for a in range(1,4):
 for b in range(a,5):
  for c in range(b,10-a-b):
   if c>6:continue
   for A in sets(a):
    if not canon(A):continue
    for B in sets(b):
     sums=Counter((-x-y)%q for x,y in product((0,)+A,(0,)+B));C0=[x for x in range(1,11) if sums[x]>=2]
     for C in combinations(C0,c):
      W=eqs(A,B,C)
      if not degree(A,B,C,W):continue
      M=matr(A,B,C,W);assert rank(M,11)==rank(M,10007);cnt+=1
assert cnt==1419;print('small supports equal rank:',cnt,flush=True)
T=[];c1=c2=0
for A in sets(3):
 if not canon(A):continue
 for B in sets(3):
  for C in sets(4):
   if len(set(A)&{-x%11 for x in C})<2 or len(set(B)&{-x%11 for x in C})<2:continue
   c1+=1;W=eqs(A,B,C)
   if not degree(A,B,C,W):continue
   c2+=1;M=matr(A,B,C,W)
   if rank(M,11)<rank(M,10007):T.append((A,B,C,W))
assert (c1,c2,len(T))==(33600,1022,24);print('support counts:',c1,c2,len(T),flush=True)
sol=[]
for A,B,C,W in T:
 S=[(0,)+x for x in [A,B,C]];z=[3,3,2];req={(i,x):13+11*z[i] if x==0 else 11 for i,U in enumerate(S)for x in U};keys=[list(enumerate(w))for w in W];N=[0]*len(W)
 def dfs(rem,ix):
  if not ix:
   if any(rem.values()):return
   actual=[w for w,n in zip(W,N)if n];M=matr(A,B,C,actual)
   if rank(M,11)==rank(M,10007):return
   D=dict(zip(W,N))
   mm=[sum(min(1,D.get(tuple(0 if e==i else u if e==(i+1)%3 else (-u)%11 for e in range(3)),0))for u in S[(i+1)%3]if u and (-u)%11 in S[(i+2)%3])for i in range(3)]
   for t in product(*(range(x+1)for x in z)):
    L=[max(0,13-t[(i+1)%3]-t[(i+2)%3]-mm[i])for i in range(3)];U=[min(z[(i+1)%3]*z[(i+2)%3],13-t[(i+1)%3]-t[(i+2)%3])for i in range(3)]
    if any(L[i]>U[i] or t[i]+L[(i+1)%3]+L[(i+2)%3]>11*z[i]for i in range(3)) or D.get((0,0,0),0)<sum(t)+sum(L):continue
    sol.append((A,B,C,D,t,L))
   return
  ub={j:min(rem[k]for k in keys[j])for j in ix};caps={k:sum(ub[j]for j in ix if k in keys[j])for k in req}
  if any(rem[k]>caps[k]for k in req):return
  lb={j:max(0,*(rem[k]-(caps[k]-ub[j])for k in keys[j]))for j in ix};j=min(ix,key=lambda j:ub[j]-lb[j]);ix=ix-{j}
  for n in range(lb[j],ub[j]+1):
   for k in keys[j]:rem[k]-=n
   N[j]=n;dfs(rem,ix)
   for k in keys[j]:rem[k]+=n
  N[j]=0
 dfs(req,set(range(len(W))))
assert len(sol)==20 and len({x[:3]for x in sol})==16 and all(min(x[5][:2])>=5 for x in sol);print('count tables:',len(sol),'distinct support triples:',len({x[:3]for x in sol}),flush=True)
arr=survivors=0
for A,B,C,D,t,L in sol:
 z=(3,3,2);cells=[(w.index(0),N) for w,N in D.items()if w.count(0)==1 and N]
 def one_zero(k,res,marks,eps):
  if k<len(cells):
   i,N=cells[k]
   for e in range(min(1,N)+1):
    n=N-e
    for b in (range(z[i]) if n else [None]):
     if n and (res[i][b]<n or (e and b in marks[i])):continue
     if n:res[i][b]-=n
     if n and e:marks[i].add(b)
     eps[i]+=e;one_zero(k+1,res,marks,eps);eps[i]-=e
     if n and e:marks[i].remove(b)
     if n:res[i][b]+=n
   return
  d=[13-t[(i+1)%3]-t[(i+2)%3]-eps[i]for i in range(3)]
  if any(v<0 or v>z[(i+1)%3]*z[(i+2)%3]for i,v in enumerate(d)):return
  for pp in product(*(combinations(range(z[i]),t[i])for i in range(3))):
   rr=[[res[i][b]-(b in pp[i])for b in range(z[i])]for i in range(3)]
   if min(map(min,rr))<0:continue
   opts=[list(combinations(list(product(range(z[(i+1)%3]),range(z[(i+2)%3]))),d[i]))for i in range(3)]
   for pairs in product(*opts):
    left=[x[:]for x in rr]
    for i,ps in enumerate(pairs):
     for b,c in ps:left[(i+1)%3][b]-=1;left[(i+2)%3][c]-=1
    if min(map(min,left))<0:continue
    arr_count[0]+=1;available=[set()for _ in range(3)]
    for bs in product(*(range(z[i])for i in range(3))):
     if any(not left[i][bs[i]] for i in range(3)):continue
     if any(bs[i] in marks[i] and (bs[(i+1)%3],bs[(i+2)%3]) in pairs[i]for i in range(3)):continue
     for i,b in enumerate(bs):available[i].add(b)
    if all(not v or b in available[i]for i,x in enumerate(left)for b,v in enumerate(x)):survivor_count[0]+=1
 arr_count=[0];survivor_count=[0];one_zero(0,[[11]*v for v in z],[set()for _ in range(3)],[0]*3);arr+=arr_count[0];survivors+=survivor_count[0]
assert (arr,survivors)==(32112,0);print('label arrangements:',arr,'survivors:',survivors)
assert all(1093%d for d in range(2,34))
for N,target in [(11,5),(121,55)]:assert next(i for i in range(1,target+1)if pow(1093,i,N)==1)==target
s=[(x,y,z)for x in range(80)for y in range(16)for z in range(y+1) if x+5*(y+z)==79 and x*x+5*(y*y+z*z)==1561]
assert s==[(34,9,0)];print('unique phase counts:',s)
for e in (0,1):
 out=[]
 for d in range(7):
  if d+e==0:out.append(None);continue
  L=11*d+e;vals=[]
  for f in range(L+1):
   for z in range(min(f,d+e)+1):
    if d==0 and z!=f:continue
    u,v=divmod(L-f,5);V0=f*(f-1)-(L-1)*z;V1=(5-v)*u*(u-1)+v*(u+1)*u-(L-1)*(d+e-z);vals.append(2*V0+V1+45*d+3*e-14*f+11*z)
  out.append(min(vals))
 assert out==([None,7,40,72,104,136,168] if e==0 else [0,0,12,24,36,48,60]);print('weighted bound row:',e,out)
assert 78*(-45*6-3*13+14*34)-11*34*33==684
print('all exact finite checks passed; contradiction 684')

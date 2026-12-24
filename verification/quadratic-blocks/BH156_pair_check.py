"""Check the finite tables for the paired-row obstruction in F_13.
Run with Python 3.8+ and assertions enabled. No external packages needed.
This script checks auxiliary finite lemmas, not all BH(156,13) matrices.
"""
from itertools import permutations, combinations
from functools import lru_cache
if not __debug__:
    raise RuntimeError("Use Python without -O.")
S = sorted({x*x % 13 for x in range(1,13)})
def chi(x):
    return {0:0, 1:1, 12:-1}[pow(x,6,13)]
def scale(L,a):
    return tuple(a*L[S.index(t*pow(a,-1,13)%13)]%13 for t in S)
@lru_cache(None)
def allowed(t,u,h):
    E=set()
    for z,w in combinations(range(1,13),2):
        if any(chi((x-t)*(x-u))!=h for x in (z,w)):continue
        R=(u-w)*(t-z)*pow((u-z)*(t-w),-1,13)%13
        assert chi(R)==1
        assert chi(1-R)==chi((z-w)*(t-u)*(t-z)*(u-w))
        if chi(1-R)==-1:E.add((z,w))
    return E
def edges(L,i,j,h):
    t,u=S[i],L[i]
    s,v=S[j],L[j]
    return {e for e in allowed(t,u,h)&allowed(s,v,h)
            if all(chi((x-t)*(x-s))==-1 for x in e)}

def matching_number(E):
    return max(k for k in range(4)
               if any(len(set(sum(m, ()))) == 2*k for m in combinations(E,k)))

reps={}
for L in permutations(S):
    if all(chi(t-u)==-1 for t,u in zip(S,L)):
        R=min(scale(L,a) for a in S)
        reps[R]=reps.get(R,0)+1
assert len(reps)==7 and sum(reps.values())==20
table=[
    (3,'222222','333333'),(2,'111111','222222'),
    (6,'222222','222222'),(1,'111111','333333'),
    (6,'222222','223322'),(1,'111111','333333'),
    (1,'222222','333333')]
for n,(L,count) in enumerate(sorted(reps.items()),1):
    row=[count]
    for h in (1,-1):
        d=[]
        for i in range(6):
            E=set().union(*(edges(L,i,j,h) for j in range(6) if i!=j))
            d.append(matching_number(E))
        row.append(''.join(map(str,d)))
    print(n,L,*row)
    assert tuple(row)==table[n-1]
    if n==7:
        assert all(not edges(L,i,j,-1) or S[i]+S[j]==13
                   for i,j in combinations(range(6),2))
    if n==1:
        positive={(0,1):(2,8),(0,2):(4,9),(1,2):(5,11)}
        negative={(1,4):(7,10),(3,9):(7,10),(1,9):(6,12),(3,4):(6,12),
                  (4,10):(3,6),(9,12):(3,6),(4,12):(1,7),(9,10):(1,7)}
        for i,j in combinations(range(6),2):
            g=(i//2,j//2)
            assert edges(L,i,j,1)==({positive[g]} if g in positive else set())
            if g[0]!=g[1]:
                col=(S[i],S[j])
                assert edges(L,i,j,-1)==({negative[col]} if col in negative else set())
        for t,u in [(4,9),(9,4)]:
            X={x for x in range(1,13) if chi((x-t)*(x-u))==-1}
            assert X=={1,3,6,7,10,12}
            for a in [(7,10),(6,12)]:
                for b in [(3,6),(1,7)]:
                    rest=tuple(sorted(X-set(a+b)))
                    if len(rest)==2:
                        assert rest not in allowed(t,u,-1)

# Independent check of the path argument. Enumerate the 90 labelled
# pairs of disjoint three-vertex paths and all possible negative edges.
from itertools import product
def completions(L,e):
    rest=sorted(set(range(6))-set(e))
    i=rest[0]
    for j in rest[1:]:
        f=(i,j)
        g=tuple(sorted(set(rest)-set(f)))
        for x,y,z in product(edges(L,*e,1),edges(L,*f,-1),edges(L,*g,-1)):
            yield [(e,x),(f,y),(g,z)]

def feasible(L,paths):
    choices=[list(completions(L,e)) for e in paths]
    for layout in product(*choices):
        used=[set() for _ in S]
        mult={}
        good=True
        for triple in layout:
            for e,pts in triple:
                mult[e]=mult.get(e,0)+1
                if mult[e]>2:good=False
                for i in e:
                    if used[i].intersection(pts):good=False
                    used[i].update(pts)
        if not good:continue
        for i,t in enumerate(S):
            last=tuple(sorted(set(range(1,13))-used[i]-{t,L[i]}))
            if last not in allowed(t,L[i],1)|allowed(t,L[i],-1):
                good=False
        if good:return True
    return False
all_paths=set()
for a,b,c,d,e,f in permutations(range(6)):
    all_paths.add(tuple(sorted(tuple(sorted(p)) for p in
                               [(a,b),(b,c),(d,e),(e,f)])))
assert len(all_paths)==90
for L in sorted(reps):
    assert not any(feasible(L,p) for p in all_paths)
print("All tables and 7 x 90 path configurations verified.")

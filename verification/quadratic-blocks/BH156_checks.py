"""Independent small checks for BH156_SL2.pdf. Standard Python 3.8+.
This does not search all arrays and does not decide BH(156,13)."""
from itertools import product, combinations
from collections import Counter
I=(1,0,0,1)
def mul(a,b,p):
    x,y,z,w=a
    r,s,t,u=b
    return ((x*r+y*t)%p,(x*s+y*u)%p,(z*r+w*t)%p,(z*s+w*u)%p)
def inv(a,p):
    x,y,z,w=a
    return w,-y%p,-z%p,x
def closure(gens,p):
    G={I}
    stack=[I]
    while stack:
        x=stack.pop()
        for y in gens:
            z=mul(x,y,p)
            if z not in G:
                G.add(z)
                stack.append(z)
    return G
def sign(x,p):
    if not x%p:return 0
    return 1 if pow(x,(p-1)//2,p)==1 else -1
def check_small():
    p=5
    A=[[1,2,3,4],[2,1,4,3],[3,1,4,2],[4,2,3,1]]
    B=[[1,1,1,1],[1,1,3,2],[1,2,4,3],[1,3,2,4]]
    C=[[3,4,1,2],[4,3,3,4],[1,2,2,1],[2,1,4,3]]
    def g(i,j):
        a,b,c=A[i][j],B[i][j],C[i][j]
        return tuple(v*pow(b,-1,p)%p for v in (a,a*c-b*b,1,c))
    for i,k in combinations(range(4),2):
        D=Counter()
        for j in range(4):
            D[mul(g(i,j),inv(g(k,j),p),p)]+=sign(B[i][j]*B[k][j],p)
        assert not any(D.values())
    def X(i,j):
        return mul(mul(g(0,0),inv(g(i,0),p),p),mul(g(i,j),inv(g(0,j),p),p),p)
    G=closure([X(i,j) for i,j in product(range(4),repeat=2)],p)
    E=[[(A[i][j]*x*x+2*B[i][j]*x*y+C[i][j]*y*y)%p for j,y in product(range(4),range(p))] for i,x in product(range(4),range(p))]
    for r,s in combinations(E,2):
        assert Counter((a-b)%p for a,b in zip(r,s))=={x:4 for x in range(5)}
    print("BH(20,5): 6 signed group comparisons and 190 row pairs passed; subgroup order",len(G))
    print("Nonidentity normalized matrices:",sorted(set(X(i,j) for i,j in product(range(4),repeat=2))-{I}))
def check_thirteen():
    p=13
    assert len(closure([(1,1,0,1),(1,0,1,1)],p))==2184
    # Enumerate norm-one multiplication maps on F_13[sqrt(2)].
    T=[(a,2*b%p,b,a) for a,b in product(range(p),repeat=2) if (a*a-2*b*b)%p==1]
    assert len(T)==14
    K=closure(T+[(5,0,0,8)],p)
    assert len(K)==28
    def act(M,v):
        a,b,c,d=M
        x,y=v
        return ((a*x+b*y)%p,(c*x+d*y)%p)
    def point(v):
        x,y=v
        return x*pow(y,-1,p)%p if y else p
    V={}
    parts=[]
    for seed in [(1,0),(0,1)]+[(x,1) for x in range(1,p)]:
        if point(seed) in V:continue
        orbit={}
        for M in T:
            v=act(M,seed)
            orbit[point(v)]=v
        V.update(orbit)
        parts.append(sorted(orbit))
    assert list(map(len,parts))==[7,7]
    for M in K:
        for x,v in V.items():
            w=act(M,v)
            r=V[point(w)]
            assert sign(w[0]*r[0] if r[0] else w[1]*r[1],p)==(1 if M in T else -1)
    def P(i,j):
        a,b=V[i]
        c,d=V[j]
        return sign(a*d-b*c,p)
    pairs=set((sum(P(i,j) for j in parts[0]),sum(P(i,j) for j in parts[1])) for i in parts[0])
    assert len(pairs)==1
    a,b=pairs.pop()
    assert a*a+b*b==13 and all(a*a+(b+e)**2!=12 for e in (-1,1))
    print("PSL2(13) nonsplit normalizer: orbits",parts,"Paley sums",a,b)
if __name__=='__main__':
    if not __debug__: raise RuntimeError("Run without -O")
    check_small()
    check_thirteen()

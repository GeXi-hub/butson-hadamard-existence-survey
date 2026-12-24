"""Check the six prime powers in [271,307)."""
from verify import check,expected
assert __debug__
import math
for line in [
    [271,0,3,1,152,0,256,121,99,223,106,85,7],
    [277,0,2,29,44,0,93,26,18,247,113,79,10],
    [283,0,2,30,2,0,282,163,77,271,227,85,44],
    [289,24,17,10,129,0,33,200,78,70,146,227,160]]:
    q,*data=line
    check(q,*( (17,2) if q==289 else (q,1) ),*data)
    print(q,'passed')

def special(p,rows,cols,J,K,rs,cs):
    def chi(a):
        return 0 if a%p==0 else 1 if pow(a,(p-1)//2,p)==1 else -1
    def det(a,b):
        return chi(a[0]*b[1]-a[1]*b[0])
    for i,(x,y) in enumerate(rows):
        for j,(z,w) in enumerate(cols):
            assert chi(x*z+y*w)==rs[i]*cs[j]
    for side,signs,T in [(rows,rs,J),(cols,cs,K)]:
        assert all(det(a,b) for i,a in enumerate(side) for b in side[:i])
        a,b,c,d=T
        for i,(x,y) in enumerate(side):
            v=(a*x+b*y,c*x+d*y)
            j,= [j for j,u in enumerate(side) if det(v,u)==0]
            l=0 if side[j][0]%p else 1
            assert chi(v[l]*side[j][l])*signs[i]*signs[j]==(-1)**(i//4)
        for i in (0,4):
            u,v,w,z=side[i:i+4]
            s=math.prod(signs[i:i+4])
            M=[s*det(u,v)*det(w,z),s*det(u,w)*det(v,z),s*det(u,z)*det(v,w)]
            assert (abs(sum(M))==1 if p==281 else M==[-1]*3)
    print(p,'passed')

def col(k,m,y):
    return k+(m-k*k)*y,1-k*y
k,m=15,236
rows=[(1,x) for x in [1,-1,41,-41,3,-3,140,-140]]
cols=[]
for a,b in [(9,164),(58,207)]:
    cols.extend([(1,a),(1,b),col(k,m,a),col(k,m,b)])
special(281,rows,cols,(1,0,0,-1),(k,m-k*k,1,-k),
        [1,1,-1,-1,1,-1,1,-1],[1,1,1,1,1,-1,-1,1])
k,m=60,285
X=[0,177,166,52]
Y=[152,57,49,17]
special(293,[(1,x) for x in X]+[(2*x,1) for x in X],
        [(1,y) for y in Y]+[col(k,m,y) for y in Y],
        (0,2,1,0),(k,m-k*k,1,-k),[1,-1,1,1]*2,[1]*8)

from itertools import product
def mult(x,y,M):
    a,b=x
    c,d=y
    return ((a*c-b*d)%M,(a*d+b*c-b*d)%M)
def power(x,r,M):
    ans=(1,0)
    for _ in range(r): ans=mult(ans,x,M)
    return ans
for n,p,v in [(25,7,(16,9,0)),(40,13,(27,13,0)),
              (68,29,(52,13,3)),(31,13,(24,4,3))]:
    s=(n-p)//3
    W=[(u,b,c) for c in range(n//3+1)
       for b in range(c,(n-c)//2+1) for u in [n-b-c]
       if u*b+u*c+b*c==s*(n-1)]
    assert W==[v]
    u,b,c=v
    print(n,v,power((u-c,b-c),6*(p-1),p*p))
A,X,Y=[power(t,168,841) for t in [(49,10),(4,1),(3,-1)]]
assert (A,X,Y)==((30,174),(126,102),(24,739))
for i in range(68):
    z=mult(power(X,i,841),power(Y,67-i,841),841)
    assert mult(A,z,841)[1]!=0
print('All 68 choices excluded.')

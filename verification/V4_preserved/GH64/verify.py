"""Verify GH(64q;EA(q)) point certificates. Python 3.10+, standard library."""
from pathlib import Path
from math import isqrt
import sys

def expected(limit):
    prime = bytearray([1]) * limit
    for i in range(2,isqrt(limit)+1):
        if prime[i]:
            prime[i*i::i] = bytes((limit-1-i*i)//i+1)
    result = {}
    for p in range(3,limit,2):
        if not prime[p]:
            continue
        q,degree = p,1
        while q < limit:
            if q >= 307 and (q%4 == 1 or q < 98500):
                result[q] = (p,degree)
            q,degree = q*p,degree+1
    return result

def field(p,e,code):
    q=p**e
    if e==1:
        assert code==0
        return (lambda a,b:(a+b)%p, lambda a,b:a*b%p, lambda a:-a%p,
                lambda a:pow(a,(p-1)//2,p) if a%p else 0)
    assert 0 < code < q
    def coefficients(a):
        return [(a//p**i)%p for i in range(e)]
    def encode(v):
        return sum((c%p)*p**i for i,c in enumerate(v))
    def add(a,b):
        return encode([x+y for x,y in zip(coefficients(a),coefficients(b))])
    def neg(a):
        return encode([-x for x in coefficients(a)])
    relation=coefficients(code)
    def mul(a,b):
        v=[0]*(2*e-1)
        for i,x in enumerate(coefficients(a)):
            for j,y in enumerate(coefficients(b)):
                v[i+j]+=x*y
        for i in reversed(range(e,2*e-1)):
            for j,z in enumerate(relation):
                v[i-e+j]+=v[i]%p*z
        return encode(v[:e])
    def power(x,k):
        y=1
        while k:
            if k&1:
                y=mul(y,x)
            k//=2
            x=mul(x,x)
        return y
    # The residue of X has order q-1, so every nonzero residue is a unit.
    assert power(p,q-1)==1
    r=q-1
    for d in range(2,isqrt(r)+1):
        if r%d==0:
            assert power(p,(q-1)//d)!=1
            while r%d==0:
                r//=d
    if r>1:
        assert power(p,(q-1)//r)!=1
    return add,mul,neg,lambda x:power(x,(q-1)//2)

def check(q,p,e,code,n,k,m,*coords):
    assert len(coords)==8 and all(0<=i<q for i in [n,k,m,*coords])
    add,mul,neg,power=field(p,e,code)
    def sub(a,b):
        return add(a,neg(b))
    def chi(x):
        if x==0:
            return 0
        t=power(x)
        assert t in (1,p-1)
        return 1 if t==1 else -1
    def det(v,w):
        return sub(mul(v[0],w[1]),mul(v[1],w[0]))
    def valid(points):
        assert all(det(a,b) for i,a in enumerate(points) for b in points[:i])
        if q%4==1:
            a,b,c,d=points[:4]
            signs=[chi(mul(det(a,b),det(c,d))),chi(mul(det(a,c),det(b,d))),
                   chi(mul(det(a,d),det(b,c)))]
            assert abs(sum(signs))==1
    assert chi(n)==chi(m)==-1
    X,Y=coords[:4],coords[4:]
    h=sub(m,mul(k,k))
    rows=[(1,x) for x in X]+[(mul(n,x),1) for x in X]
    cols=[(1,y) for y in Y]+[(add(k,mul(h,y)),sub(1,mul(k,y))) for y in Y]
    valid(rows)
    valid(cols)
    for a,b in rows:
        values=[chi(add(mul(a,c),mul(b,d))) for c,d in cols]
        assert abs(sum(values))==8 and sum(values[:4])==sum(values[4:])
    # X starts with 0 and row signs can be adjusted, but paired row signs
    # must agree to use the labels d=0 and d=1 without reordering.
    assert X[0]==0
    for x in X:
        assert chi(add(1,mul(x,Y[0])))==chi(add(mul(n,x),Y[0]))

def main():
    assert __debug__, "Run without -O"
    target=expected(1100000)
    count=len(target)
    for line in Path(__file__).with_name('points.txt').read_text().splitlines():
        q,*args=map(int,line.split())
        try:
            check(q,*target.pop(q),*args)
        except Exception as exc:
            raise ValueError(f'Invalid record for {q}') from exc
    assert not target, list(target)[:10]
    print(f'All {count} finite fields passed.')

if __name__=='__main__':
    main()

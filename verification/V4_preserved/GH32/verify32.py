"""Run python verify32.py with SymPy. Each line gives q, modulus code,
7 finite row labels (prepend infinity), then two sets of 4 column labels.
Digits in base p are coefficients in increasing degree, modulus is monic.
Checks only the point conditions used in the proof. No search required.
"""
from pathlib import Path
from math import prod
import sympy as sp

def check(q, code, labels):
    (p,e), = sp.factorint(q).items()
    assert len(labels)==len(set(labels))==15 and all(0<=a<q for a in labels)
    def digits(a):
        return [(a//p**i)%p for i in range(e)]
    if e>1:
        x=sp.Symbol('x')
        def poly(a):
            return sum(b*x**i for i,b in enumerate(digits(a)))
        modulus=sp.Poly(x**e+poly(code),x,modulus=p)
        assert modulus.is_irreducible
        def multiply(a,b):
            return (a*b).rem(modulus)
    def character(a,b):
        if a==-1 or b==-1:
            return 1 if a==-1 or q%4==1 else -1
        if e==1:
            return 1 if pow(a-b,(p-1)//2,p)==1 else -1
        base=sp.Poly(poly(a)-poly(b),x,modulus=p)
        value=sp.Poly(1,x,modulus=p)
        for bit in bin((q-1)//2)[2:]:
            value=multiply(value,value)
            if bit=='1':
                value=multiply(value,base)
        assert value.degree()==0
        return int(value.LC())
    rows=[-1]+labels[:7]
    cols=labels[7:]
    signs=[character(a,cols[0]) for a in rows]
    for i,a in enumerate(rows):
        for j,b in enumerate(cols):
            assert signs[i]*character(a,b)==(-1)**((i//4)*(j//4)),q
    if q%4==1:
        for group,w in [(rows,signs),(cols,[1]*8)]:
            for i in (0,4):
                a,b,c,d=group[i:i+4]
                matches=[character(a,b)*character(c,d),character(a,c)*character(b,d),
                         character(a,d)*character(b,c)]
                assert prod(w[i:i+4])*sum(matches)<0,q

assert __debug__, "Run without -O"
seen=set()
for line in Path(__file__).with_name("points.txt").read_text().splitlines():
    q,code,*labels=map(int,line.split())
    assert q not in seen
    check(q,code,labels)
    seen.add(q)
expected={q for q in range(71,25600,2) if len(sp.factorint(q))==1 and
          ((q%4==1 and q>=89) or (q%4==3 and q<2048))}
assert seen==expected,seen^expected
print(len(seen),"fields passed")

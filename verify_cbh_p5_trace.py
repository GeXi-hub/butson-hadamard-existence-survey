"""Exact rational audit. Only Python standard library; no numerical CAS."""
from fractions import Fraction as Q
from math import comb, prod, factorial
from itertools import combinations
assert __debug__, "Run without -O"
# Coefficients in increasing degree order.
P = [(0,1),(-1,1),(-2,1),(1,-3,1),(2,-4,1),
     (-1,6,-5,1),(-3,9,-6,1)]
W = [380,266,76,110,24,33,20]
A = [15818,25608,45149,53952,65902,141819,161462,
     177303,225095,301094,334282,367979,414332]
N=100000
def val(f,x):
    return sum((a*x**i for i,a in enumerate(f)), Q(0))
def der(f):
    return tuple(i*f[i] for i in range(1,len(f)))
def R(x):
    v = [val(f,x) for f in P]
    return 500*prod(v)-sum(w*val(der(f),x)*
        prod(v[:j]+v[j+1:]) for j,(w,f) in enumerate(zip(W,P)))
assert sum(len(f)-1 for f in P)==len(A)==13
assert A[0]>0 and all(a+1<b for a,b in zip(A,A[1:]))
# 13 disjoint sign changes + degree 13 proves all roots were found.
for a in A:
    l,r=Q(a,N),Q(a+1,N)
    rl,rr=R(l),R(r)
    assert rl*rr<0
    def majorant(f):
        return sum(abs(sum(Q(f[i])*comb(i,k)*l**(i-k)
                           for i in range(k,len(f))))*(r-l)**k
                   for k in range(len(f)))
    B=prod(majorant(f)**w for f,w in zip(P,W))/5**95
    z=(500*l-1010)/1024
    # Taylor degree 11 is a lower bound for exp(z) for all real z:
    # Lagrange remainder exp(theta*z)*z**12/12! is nonnegative.
    E=sum(z**i/factorial(i) for i in range(12))
    assert E>0
    assert E**1024>B
    print(f"interval [{a},{a+1}]/{N}: signs {('+' if rl>0 else '-')}{('+' if rr>0 else '-')}, bound PASS")
# Each nonlinear P is monic degree 2 or 3 and has no rational root.
for f in P[3:]:
    assert len(f) in (3,4) and f[-1]==1
    assert all(val(f,Q(k)) != 0
        for k in range(-abs(f[0]),abs(f[0])+1)
        if k and f[0]%k==0)
# Exceptional p=5 amplitudes.
lU,hU,lV,hV=map(Q,("0.85","0.86","0.52","0.53"))
l5,h5=Q(2236,1000),Q(2237,1000)
assert l5*l5<5<h5*h5
assert lU*lU < (5+l5)/10 < (5+h5)/10 < hU*hU
assert lV*lV < (5-h5)/10 < (5-l5)/10 < hV*hV
assert (1+lU)**2>4*(1-lU*lU)
assert (1+lU)*(1+lV)>Q(167,100)**2
assert (1+hU)*(1-lV)<Q(95,100)**2
assert (1+hV)*(1-lU)<Q(48,100)**2
assert Q(167,100)>Q(95+48,100)
print("p=5 exact amplitude inequalities: PASS")
# Independent finite check of p=5 and p=7 support classification.
def unique_diff(S,p):
    d=[(a-b)%p for a in S for b in S if a!=b]
    return any(d.count(j)==1 for j in d)
for p in (5,7,11,13,17,19,23,29,31):
    for k in (2,3):
        assert all(unique_diff(S,p) for S in combinations(range(p),k))
    bad=[frozenset(S) for S in combinations(range(p),4)
         if not unique_diff(S,p)]
    if p==7:
        orbit={frozenset((u*x+v)%p for x in (0,1,2,4))
               for u in range(1,p) for v in range(p)}
        assert set(bad)==orbit
    elif p==5:
        assert len(bad)==5
    else:
        assert not bad
    print(f"p={p}: four-point sets with no unique difference = {len(bad)}; PASS")
print("All exact checks passed.")

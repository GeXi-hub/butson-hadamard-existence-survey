"""Exact numerical and certificate-coverage audit for BH12p Chinese V7.
Python 3 standard library; all estimates use Fraction, not floating point.
Original full certs can be rechecked independently with
 gh32/verify32.py (SymPy), gh64/verify.py and gh64/small.py.
"""
from fractions import Fraction as F
from math import comb, prod, isqrt
from pathlib import Path
ROOT=Path(__file__).parent

def B(s): return (s-3)*2**(s-2)+1
def V(l): return sum(comb(l-1,s)*(s-1)**2 for s in range(2,l))

def numerical():
    # General 16h interval, h=8 exceptional case and uniform bound constants.
    assert F(541,1000)**2>F(7,24)
    z=F(1,8)*prod(1-F(541,1000)-F(i,24) for i in range(9))
    assert z>F(1,2**22)
    assert F(2,3)-F(1,12)>0 and (F(2,3)-F(1,12))**2>F(1,3)
    assert F(5,7)**2>F(1,2)
    assert F(4*9,2**31)<F(1,16)
    assert (F(9,8))**3<4
    # Cantelli threshold at q=688.
    mu=F(681,128)
    assert (mu-3)**2-mu==F(1041,16384)>0
    for h,l,Q,m,tau,Umax,Lmin in [
        (2,6,2900,F(5385,100),F(21035,100000),F(456,10000),F(472,10000)),
        (4,7,550000,F(7416,10),F(42278,100000),F(254,1000000),F(283,1000000))]:
        assert ((B(l),V(l))==(49,111) if h==2 else (B(l),V(l))==(129,351))
        mu0=F(Q+1-4*h,2**(4*h-1))
        assert m*m<=Q and tau*tau>F(h-1)/mu0
        D=(l-1)*(l-2)//2-1
        alpha=1-F(Q+1,4*(Q-2))
        P=1+F(V(l),B(l)**2)*((1+B(l)/m)**(4*h)-1-4*h*B(l)/m)
        U=F(Q+1,Q-3)**(h*l)*alpha**(-h)*F(1,2**D)*prod(1+B(s)/m for s in range(3,l))*P
        factors=[1-tau-i/mu0 for i in range(l)]
        assert min(factors)>0
        L=F(1,h)*prod(factors)
        assert U<Umax<Lmin<L
        print(f"h={h}, ell={l}, Q={Q}: U<{Umax}, L>{Lmin}")
    print("All rational endpoint checks passed.")

def prime_powers(limit):
    s=bytearray([1])*limit
    s[:2]=b'\0\0'
    for p in range(2,isqrt(limit-1)+1):
        if s[p]: s[p*p::p]=b'\0'*((limit-1-p*p)//p+1)
    out=set()
    for p in range(3,limit,2):
        if s[p]:
            q=p
            while q<limit:
                out.add(q); q*=p
    return out

def coverage():
    qs=prime_powers(1100000)
    for k,lo,lo1,hi3,hi1,extra,oldhi3,oldhi1,total in [
      (32,71,89,688,2900,{73,81},2048,25600,1589),
      (64,307,307,98500,550000,{271,277,281,283,289,293},98500,1100000,47709)]:
        f=ROOT/'verification'/'V4_preserved'/f'GH{k}'/'points.txt'
        ids=[int(s.split()[0]) for s in f.read_text().splitlines()]
        found=set(ids)
        old={q for q in qs if(q%4==3 and lo<=q<oldhi3) or (q%4==1 and lo1<=q<oldhi1)}
        assert len(found)==len(ids)==total and found==old
        need={q for q in qs if(q%4==3 and lo<=q<hi3) or (q%4==1 and lo1<=q<hi1)}
        assert need<=found and not need&extra
        assert len(need|extra)==(272 if k==32 else 27476)
        full_required={q for q in qs if q>=(71 if k==32 else 271) and ((q%4==3 and q<hi3) or(q%4==1 and q<hi1))}
        assert full_required==need|extra
        print(f"GH{k}: {len(need)} standard records + {len(extra)} explicit domains = {len(need|extra)} required; full archive {total}.")

def extra32():
    # Independent direct character checks for q=73,81 (two mixed groups per side).
    # In F81, X^4=X+1, irreducibility by no roots or quadratic divisors over F3.
    p=3; e=4
    def d(n,deg=4): return [(n//3**i)%3 for i in range(deg)]
    def enc(v): return sum((a%3)*3**i for i,a in enumerate(v))
    def poly_rem(a,b):
        a=a[:]
        while len(a)>=len(b):
            c=a[-1]*pow(b[-1],-1,3)%3
            for i,x in enumerate(b): a[len(a)-len(b)+i]=(a[len(a)-len(b)+i]-c*x)%3
            while a and a[-1]==0: a.pop()
        return a
    mod=[2,2,0,0,1]
    for deg in (1,2):
        for a in range(3**deg):
            assert poly_rem(mod,d(a,deg)+[1])
    def mul(a,b):
        v=[0]*7
        for i,x in enumerate(d(a)):
            for j,y in enumerate(d(b)): v[i+j]+=x*y
        for i in range(6,3,-1):
            v[i-4]+=v[i];v[i-3]+=v[i]
        return enc(v[:4])
    def power(a,n):
        v=1
        while n:
            if n&1:v=mul(v,a)
            a=mul(a,a);n//=2
        return v
    for q,r,c in [
      (73,[-1,0,1,5,21,30,50,70],[12,18,27,48,16,35,61,64]),
      (81,[-1,0,1,9,15,29,49,54],[14,16,51,52,26,53,58,68])]:
        assert len(set(r+c))==16
        def chi(a,b):
            if a==-1 or b==-1:return 1
            if q==73:return 1 if pow(a-b,36,73)==1 else -1
            z=enc([x-y for x,y in zip(d(a),d(b))])
            v=power(z,40)
            assert v in (1,2)
            return 1 if v==1 else -1
        signs=[chi(a,c[0]) for a in r]
        for i,a in enumerate(r):
            for j,b in enumerate(c):
                assert signs[i]*chi(a,b)==(-1)**((i//4)*(j//4))
        for g in [r[:4],r[4:],c[:4],c[4:]]:
            a,b,c0,d0=g
            signs3=[chi(a,b)*chi(c0,d0),chi(a,c0)*chi(b,d0),chi(a,d0)*chi(b,c0)]
            assert abs(sum(signs3))==1
        print(q,"explicit GH32 certificate passed")
if __name__=='__main__':
    assert __debug__
    numerical();coverage();extra32()

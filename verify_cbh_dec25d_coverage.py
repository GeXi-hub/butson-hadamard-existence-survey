"""Reproduce the criterion-relative 41-point audit. Standards only; no network.
Snapshot: acprk/butson-hadamard-prime-once f1660eb289df4a87f9cce0271775b4fcfe1c34bb,
results/remaining-open-cases.json (mathematical parameter pairs transcribed).
The tests establish relative applicability, not exhaustive priority.
"""
from math import gcd,lcm
import csv
ROWS={36:[21,45,52,56,63,65,70,77],45:[35,40,70,80,100],
60:[15,45,75],63:[35,56,70],72:[8,16,20,26,32,35,40,44,52,56,64,65,68,70,77,80,88,91,92,95,100],
84:[63],90:[20,40,70,80,100],99:[11,22,44,55,77,88],100:[48,55,62,66,72,75,77,84,88,93,96,99]}
def primes(n):
    return [p for p in range(2,n+1) if n%p==0 and all(p%d for d in range(2,int(p**.5)+1))]
def strip(n,p):
    while n%p==0:n//=p
    return n
def order(q,m):
    if m==1:return 1
    assert gcd(q,m)==1
    t,x=1,q%m
    while x!=1:x=x*q%m;t+=1
    return t
def selfconj(q,m):
    if m<=2:return True
    t=order(q,m)
    return t%2==0 and pow(q,t//2,m)==m-1
def e1(n,h):
    for p in (3,5,7,11):
        if n==4*p*p and h%2 and h%(p*p) and order(2,lcm(h,p*p))!=order(2,lcm(h,p)):return True
    return False
def old(n,h):
    return (e1(n,h) or any(h%p and selfconj(p,strip(lcm(n,h),p)) for p in primes(n))
             or any(n%(p*p) and ((p==2 and h%4) or (p>2 and h%p)) for p in primes(n)))
def length_feasible(n,h):
    reachable={0}
    for a in range(n+1):
        if a in reachable:reachable.update(a+p for p in primes(h) if a+p<=n)
    return n in reachable
def squarefree_descent(n,h):
    d=n//9
    if n%9 or h%3==0 or d<=1 or d%3==0 or any(d%(q*q)==0 for q in primes(d)):return False
    return all((pow(q,2,9)!=1 and order(q,strip(lcm(d,h),q))%3!=0)
               or selfconj(q,9*strip(lcm(d,h),q)) for q in primes(d))
def classify(n,h):
    if n==100 and h%5:return 'BH-035'
    if n==36 and h%2 and h%9==0:
        m=strip(h,3)
        if m>1 and gcd(m,6)==1 and selfconj(3,m) and order(2,m)%3:return 'BH-037'
    if n==72 and h%3 and order(2,strip(h,2))%3:return 'BH-039'
    if n in (45,63,90,99) and squarefree_descent(n,h):return 'BH-038'
    if (n,h)==(99,77):return 'BH-040'
    return None
assert sum(map(len,ROWS.values()))==64
solved=[]
for n,hs in ROWS.items():
    for h in hs:
        rid=classify(n,h)
        if rid:
            assert not old(n,h) and length_feasible(n,h)
            solved.append((n,h,rid))
assert len(solved)==41 and len(set((n,h) for n,h,r in solved))==41
assert e1(36,15) and e1(36,75)
from collections import Counter
assert Counter(r for _,_,r in solved)=={'BH-035':10,'BH-037':1,'BH-038':17,'BH-039':12,'BH-040':1}
for n,h,r in solved:print(f'CBH({n},{h}): {r}, audited snapshot-relative exclusion')
print('41 distinct mathematical exclusions; 40 research candidates, one previously covered by Theorem C(i): CBH(99,11).')
print('E1 overlap CBH(36,15), CBH(36,75) excluded; prime-square order d=1 excluded as public.')
if __name__=='__main__':
    with open('DEC25D_CBH_POINTS.csv','w',newline='') as f:
        w=csv.writer(f);w.writerow(['n','h','structure','status','rule','coverage']);w.writerows((n,h,'CBH','nonexistence',r,'public_theorem_C_i' if (n,h)==(99,11) else 'snapshot_relative_priority_pending') for n,h,r in solved)

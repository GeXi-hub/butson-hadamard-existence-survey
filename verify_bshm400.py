#!/usr/bin/env python3
"""Exact reconstruction and verification for BSHM(400,190,10,-10).

Run: python3 verify_bshm400.py --write
Requires Python 3.10+ (standard library only). No search or floating point.
The first 190 rows and the remaining 210 rows are the two complementary splits.
"""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path

DATA = """0912374568 0913264578 +-++++++++ +++++----+
0913274568 0215394678 +-+-++--+- +-++--+++-
0913274856 0513264978 ++-+-+-+-- ++--+++-+-
0914253768 0614253978 +++--+-+-+ +-----+--+
0917283645 0517283946 +-+---+++- ++-+----+-
0156723489 ++++-+-+++ ++-+--++--
0146758923 +-+++--+-- +--++-+-++""".splitlines()
EXPECTED_SHA256 = "aff5bba6cc4254c5cdb60ac852ce6ba4526d177475bb5d7d7095cbe6c3aebbc2"

def signed_matching(v,s):
    assert sorted(v)==list(range(20)) and len(s)==10 and set(s)<={"+","-"}
    return {tuple(sorted(v[2*k:2*k+2])): 1 if z=="+" else -1
            for k,z in enumerate(s)}

def matchings():
    W=[]
    for line in DATA[:5]:
        a,b,*signs=line.split()
        for s,t in product(signs,range(9)):
            v=[10*(j//10)+(9 if c=="9" else (int(c)+t)%9)
               for j,c in enumerate(a+b)]
            W.append(signed_matching(v,s))
    def f(j,a): return 5*(j//5)+(j+a)%5
    for line in DATA[5:]:
        p,*signs=line.split()
        for s,a,b in product(signs,range(5),range(5)):
            v=[]
            for j,c in enumerate(p):
                v.extend([f(j,a),10+f(int(c),b)])
            W.append(signed_matching(v,s))
    assert len(W)==190
    C=Counter()
    for x,y in combinations(W,2):
        edges=x.keys() & y.keys()
        assert sum(x[e]*y[e] for e in edges)==0
        C[len(edges)]+=1
    assert C=={0:15156,2:1708,4:896,6:100,10:95}
    print("190 signed perfect matchings; 17,955 pair tests:",sorted(C.items()))
    return W

def construct(W):
    squares={i*i%19 for i in range(1,19)}
    H=[[1]*20]+[[1]+[-1 if i==j else (1 if (i-j)%19 in squares else -1)
                   for j in range(19)] for i in range(19)]
    assert all(sum(a*b for a,b in zip(x,y))==0 for x,y in combinations(H,2))
    Q=[]
    for e in (-1,1):
        for w in W:
            rows=[None]*20
            for (i,j),s in w.items():
                rows[i]=[s*a for a in H[j]]
                rows[j]=[e*s*a for a in H[i]]
            Q.append([x for row in rows for x in row])
    for h in H:
        Q.append([h[i]*H[i][a] for i in range(20) for a in range(20)])
    return Q

def masks(rows):
    return [int("".join("1" if x==1 else "0" for x in r),2) for r in rows]

def verify(Q):
    assert len(Q)==400 and all(len(r)==400 and set(r)<={1,-1} for r in Q)
    R=masks(Q)
    assert all((x^y).bit_count()==200 for x,y in combinations(R,2))
    C=masks(list(zip(*Q)))
    assert all((x^y).bit_count()==200 for x,y in combinations(C,2))
    print("Full matrix: 79,800 row and 79,800 column pairs, all orthogonal.")
    for n,split in [(190,Q[:190]),(210,Q[190:])]:
        cols=masks(list(zip(*split)))
        counts=Counter(n-2*(x^y).bit_count() for x,y in combinations(cols,2))
        assert counts=={10:39900,-10:39900}
        print(f"{n}-row split: {sorted(counts.items())}")
    result=("\n".join("".join("+" if x==1 else "-" for x in r) for r in Q)+"\n").encode("ascii")
    digest=sha256(result).hexdigest()
    print("SHA256 (400 lines of signs, LF):",digest)
    assert digest==EXPECTED_SHA256
    return result

def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--write",action="store_true",help="write complete sign matrix and index file")
    p.add_argument("--directory",default=".",type=Path)
    args=p.parse_args()
    W=matchings()
    Q=construct(W)
    result=verify(Q)
    dst=args.directory/"BSHM400_full.txt"
    if args.write:
        args.directory.mkdir(parents=True,exist_ok=True)
        dst.write_bytes(result)
        (args.directory/"BSHM400_full.csv").write_bytes(
            ("\n".join(",".join(map(str,r)) for r in Q)+"\n").encode("ascii"))
        (args.directory/"BSHM400_split_rows.txt").write_text(
            "Zero-based row indices; first split: 0 through 189 inclusive; complementary split: 190 through 399 inclusive.\n",
            encoding="ascii")
    if dst.exists():
        assert dst.read_bytes()==result, f"Mismatch: {dst}"
    csv=args.directory/"BSHM400_full.csv"
    if csv.exists():
        assert [[int(v) for v in line.split(",")] for line in csv.read_text().splitlines()]==Q
    print("PASS")

if __name__=="__main__":
    main()


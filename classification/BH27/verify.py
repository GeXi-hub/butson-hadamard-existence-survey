"""Run python verify.py to check the supplied data, or python verify.py --write to regenerate it."""
from pathlib import Path
import sys
import itertools as it
import collections
import numpy as np

points = np.array(list(it.product(range(3),repeat=3)),int)
a,i,x = points.T[:,:,None]
y,j,b = points.T[:,None,:]
space = np.array(list(it.product(range(3),repeat=6)),int)
records = []
counts = collections.Counter()

def kernel_size(H):
    # Projective rows, represented with the first coordinate zero.
    T = (H - H[:1] - H[:,:1] + H[0,0]) % 3
    rows = set(map(tuple,T))
    assert len(rows)==27
    return sum(all(tuple(v) in rows for v in (T+r)%3) for r in T)

def check(H):
    assert H.shape == (27,27)
    differences = np.sort((H[:,None]-H[None,:])%3,axis=-1)
    assert np.all(differences[~np.eye(27,dtype=bool)]==np.repeat(np.arange(3),9))
    return kernel_size(H),kernel_size(H.T)

def save(H, label, pair):
    counts[(label,pair)] += 1
    records.append(f"{label},{pair[0]},{pair[1]},"+''.join(map(str,(H%3).ravel())))

def signs_group(C):
    for p,q in it.product(it.permutations(range(3)),repeat=2):
        for signs in it.product([1,-1],repeat=6):
            u,v = np.array(signs[:3]),np.array(signs[3:])
            if np.array_equal(u[:,None]*C[list(p)][:,list(q)]*v,C):
                yield (list(p)+[3+k for k in q],np.array(signs))

def triple_blocks(h):
    C = np.ones((3,3),int)
    for k in range(h):
        C[k,k] = -1
    G = list(signs_group(C))
    assert len(G) == (72,8,12)[h]
    seen = set()
    for v in space:
        if tuple(v) in seen:
            continue
        stabilizer = []
        for perm,sign in G:
            seen.add(tuple(v[perm]))
            if (v[perm] == v).all():
                stabilizer.append((perm,sign))
        # Q(z) = z^T M z + w^T z + f. Process all translations at once.
        M = np.diag(v)
        M[:3,3:] = C
        L = (space@(M+M.T))%3
        delta = ((space@M)*space).sum(1)
        done = np.zeros(2187,bool)
        for ii,w in enumerate(space):
            for f in range(3):
                if done[3*ii+f]:
                    continue
                for perm,sign in stabilizer:
                    z = w[perm]*sign
                    indices = (L+z)%3 @ (3**np.arange(6,0,-1)) + (f+space@z+delta)%3
                    done[indices] = True
                H = (a*b+x*y+i*j*C[a,y]+(w[a]*i+v[a]*i*i+f*(a==0))*(y==0)
                     +(w[y+3]*j+v[y+3]*j*j)*(a==0))%3
                pair = check(H)
                # A larger kernel can move the marked subspaces. Process separately below.
                if pair == (3,3):
                    save(H,'C'+str(h),pair)
        assert done.all()
    assert len(seen)==729

def two_layers():
    # Representatives for ternary functions in two variables modulo affine
    # functions and affine changes of arguments. Check the orbit list directly.
    V = np.array(list(it.product(range(3),repeat=2)))
    u,v = V.T
    forms = [0*u,u*u,2*u*u,u*u+v*v,u*u-v*v]
    forms += [u*u*v+t*v*v for t in range(3)]
    forms += [t*(1-u*u)*(1-v*v)+q for t in (1,2) for q in forms[:5]]
    positions = [2,4,5,6,7,8]
    seen = set()
    affine = []
    for m,n in it.product(V,repeat=2):
        if (m[0]*n[1]-m[1]*n[0])%3:
            for t in V:
                affine.append(((V@np.stack([m,n])+t)%3) @ [3,1])
    assert len(affine)==432
    for r,form in enumerate(forms):
        T = form[np.array(affine)]
        reduced = (T[:,positions]-T[:,0,None]-(T[:,[3,1]]-T[:,0,None])@V[positions].T)%3
        orbit = set(map(tuple,reduced))
        assert not (seen & orbit)
        seen.update(orbit)
        H = (a*b+i*y+x*j+a*a*form[3*y+j])%3
        pair = check(H)
        assert pair == ((27,27) if r==0 else (9,9) if r<3 else (9,3))
        save(H,'L',pair)
        if r>=3:
            save(H.T,'LT',check(H.T))
    assert len(seen)==729

if __name__ == '__main__':
    for h in range(3):
        triple_blocks(h)
    two_layers()
    print(counts)
    assert len(records)==2171
    assert len(set(line.split(',')[-1] for line in records))==2171
    output = "type,row_kernel_size,column_kernel_size,exponents\n" + "\n".join(records) + "\n"
    path = Path(__file__).with_name('BH27.csv')
    if '--write' in sys.argv:
        path.write_text(output,encoding='ascii')
    else:
        assert output==path.read_text(encoding='ascii')
    print('Verified all 2171 representatives.')

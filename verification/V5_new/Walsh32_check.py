"""Python 3 + NumPy. Necessary conditions only for the five-bit Walsh-Weil model.
Run: python Walsh32_check.py
A positive last count >= 2 means the test is inconclusive, not existence.
For q=49 encode a+b*i by a+7*b, i^2=-1. Other fields here are prime.
"""
from itertools import permutations, product
import numpy as np


def check(q):
    p = 7 if q == 49 else q
    field = np.arange(q, dtype=np.int64)

    def sub(x, y):
        return (x % p - y % p) % p + p * ((x // p - y // p) % p)

    a, b = field[:, None] % p, field[:, None] // p
    mul = (a*a.T - b*b.T) % p + p*((a*b.T + b*a.T) % p)
    inv = (mul == 1).argmax(1)
    assert np.all(mul[field[1:], inv[1:]] == 1)
    chi = np.full(q, -1)
    chi[mul[field, field]] = 1
    chi[0] = 0

    # Keep the raw multiplicity for each fixed cross-ratio. Reduce the search
    # using permutation of the four forms. Its denominator has constant
    # quadratic character on this class, so balanced splits are preserved.
    profiles = {}
    for t in range(2, q):
        forms = [np.ones_like(field), field, sub(field, 1), sub(field, t)]
        roots = [None, 0, 1, t]
        signs = chi[np.stack(forms[1:])]
        profiles[t] = []
        for s in product([1, -1], repeat=3):
            X = field[(signs == np.array(s)[:, None]).all(0)]
            if len(X) < 8:
                continue

            def normalize(i, j, k):
                v = roots[k]
                c = 1 if v is None else mul[forms[i][v], inv[forms[j][v]]]
                return tuple(sorted(mul[c, mul[forms[j][X], inv[forms[i][X]]]]))

            profiles[t].append(min(normalize(*P) for P in permutations(range(4), 3)))

    def transitions(pool, h):
        # Return every maximal ordered pair of opposite-sign preimages
        # for one source, one target and one projectivity. Larger sets
        # only relax the test. A constant denominator cannot split signs.
        targets = []
        for B in pool:
            mask = np.zeros(q, dtype=bool)
            mask[list(B)] = True
            targets.append(mask)
        result = {}
        for A in pool:
            X = np.array(A)
            for pole in field:
                u = sub(X, pole)
                pos, neg = chi[u] == 1, chi[u] == -1
                if min(pos.sum(), neg.sum()) < h:
                    continue
                # y = c - d/(x-pole), c arbitrary, d nonzero.
                # The pole never contributes to either sign.
                Y = sub(field[:, None, None], mul[field[1:, None], inv[u]])
                Y = Y.reshape(-1, len(X))
                for mask in targets:
                    hit = mask[Y]
                    good = (hit[:, pos].sum(1) >= h) & (hit[:, neg].sum(1) >= h)
                    for row in hit[good]:
                        pair = tuple(X[row & pos]), tuple(X[row & neg])
                        result.setdefault(A, set()).add(pair)
        return result

    pool = set(X for L in profiles.values() for X in L)
    first = transitions(pool, 4)
    halves = {Y for pairs in first.values() for pair in pairs for Y in pair}
    second = transitions(halves, 2)
    passed = {X for X, pairs in first.items()
              if any(L in second and R in second for L, R in pairs)}
    counts = {t: sum(X in passed for X in L) for t, L in profiles.items()}
    maximum = max(counts.values())
    print(q, sum(map(len, profiles.values())), len(pool), len(first),
          len(halves), len(second), len(passed), maximum, flush=True)
    if q == 61:
        print("surviving t:", [int(t) for t in counts if counts[t]])
    return maximum


if __name__ == "__main__":
    print("q raw classes first halves second passed maximum")
    for q in [49, 53, 59, 61, 67, 71]:
        m = check(q)
        assert m < 2 if q < 71 else m >= 2


def positive_certificate(p, slopes, matrices):
    # For these p, -1 is nonsquare. A determinant-one, trace-zero
    # matrix interchanges the two halves with opposite scalar signs.
    points = [(1, x) for x in slopes]
    for a, b, c, d in matrices:
        assert (a*d-b*c) % p == 1 and (a+d) % p == 0
        points += [((a*x+b*y) % p, (c*x+d*y) % p) for x, y in points]
    assert all(pow(u, (p-1)//2, p) == 1 for z in points for u in z)
    assert len({y*pow(x, -1, p) % p for x,y in points}) == len(points)
    print("positive certificate: index", 2*len(points), "q", p, points)


if __name__ == "__main__":
    positive_certificate(23, [3, 9], [(3, 1, 13, 20), (16, 12, 15, 7)])
    positive_certificate(71, [5, 19], [(22, 3, 4, 49), (19, 59, 42, 52), (1, 1, 69, 70)])

# BSHM-017: a complete order-400 balanced splittable Hadamard witness

**Xi Ge and Zihong Tian (Hebei Normal University).**

Research record dated 2026-12-31; public research increment dated 2027-01-01.

**Theorem.** There exists a real Hadamard matrix of order 400 such that its first 190 rows give a BSHM(400,190,10,−10), and its remaining 210 rows give the complementary BSHM(400,210,10,−10).

Here BSHM(N,d,a,b) means a real Hadamard matrix H of order N with a d-row submatrix X whose distinct columns have inner products in {a,b}. The two statements above use the very same matrix, not two independently counted constructions.

## 1. A signed-matching construction

Let n=2u, d=binom(n,2), and let Hadamard matrix K of order n exist. Suppose there are d mutually orthogonal signed perfect matchings on the complete graph K_n, understood as length-d vectors w indexed by unordered edges. Each w has exactly u nonzero entries, equal to +1 or −1. Their row matrix W consequently satisfies

    WW^T = W^TW = u I_d.

For i<j write E_ij for the matrix unit and put

    P_e(w) = sum_{i<j} w_{ij}(E_ij + e E_ji),   e in {-1,+1}.

Every P_e(w) is a signed permutation matrix, because w is a perfect matching. Form a real matrix of order n² with its rows the row-major vectorizations of the following n×n matrices, in this order:

1. P_−1(w) K, for all rows w of W;
2. P_+1(w) K, for all rows w of W;
3. diag(h) K, for all rows h of K.

Every entry is ±1. Before multiplication on the right by K, the first two families lie in the skew-symmetric and zero-diagonal symmetric matrix spaces, respectively, while the third consists of diagonal matrices. These spaces are pairwise Frobenius-orthogonal. Within a fixed e, the Frobenius inner product is 2<w,w'>, and within the diagonal family it is <h,h'>. Right multiplication by K scales all Frobenius inner products by n, since KK^T=nI. The preceding matrices have squared Frobenius norm n before multiplication by K, so the resulting 2d+n=n² rows have squared norm n² and are pairwise orthogonal.

Let X be the first d rows, and index columns by (i,a) with i,a in {0,...,n−1}. The identity W^TW=u I_d yields

    (X^TX)_{(i,a),(i,b)}
        = u sum_{k≠i} K_{ka} K_{kb}
        = u(n δ_{ab} − K_{ia} K_{ib}),

    (X^TX)_{(i,a),(j,b)}
        = −u K_{ja} K_{ib},   i≠j.

For the second equation, only the shared edge {i,j} can survive when summing over the matching basis, and its two matrix entries have opposite signs. Distinct columns therefore have inner products ±u. The complementary rows have Gram matrix n²I−X^TX and hence also have off-diagonal inner products ±u. This proves the construction.

## 2. A real Hadamard matrix of order 20

For n=20 take the normalized Paley matrix K: row and column indices are ∞,0,1,...,18, with initial row and column all +1. For finite indices i,j in F_19 set K_ij=χ(i−j)−δ_ij, where χ is the quadratic character, χ(0)=0. For unequal i,k, the substitution z=(i−j)/(k−j) in the sum over j≠k gives sum_j χ(i−j)χ(k−j)=−1; the two diagonal correction terms cancel because χ(−1)=−1. The finite part of every finite row sums to −1. These observations give KK^T=20I.

## 3. Signed perfect matchings on 20 vertices

Divide the 20 vertices into A0,...,A9, B0,...,B9, in that order. In the first table each pair of successive digits is an edge within the corresponding vertex class. The 10 signs are assigned to the five A-edges followed by the five B-edges. Apply independently each of the two sign strings and each simultaneous cyclic shift t modulo 9 to both A and B subscripts below 9, keeping the subscript 9 fixed. This gives 5×2×9=90 signed perfect matchings.

| A edges | B edges | Sign string 1 | Sign string 2 |
|---|---|---|---|
| `0912374568` | `0913264578` | `+-++++++++` | `+++++----+` |
| `0913274568` | `0215394678` | `+-+-++--+-` | `+-++--+++-` |
| `0913274856` | `0513264978` | `++-+-+-+--` | `++--+++-+-` |
| `0914253768` | `0614253978` | `+++--+-+-+` | `+-----+--+` |
| `0917283645` | `0517283946` | `+-+---+++-` | `++-+----+-` |

In the second table the permutation π is read from left to right, and sign position j is assigned to {A_j,B_{π(j)}}. Apply each sign string and each pair (a,b) of shifts modulo 5. The shifts act on indices by ρ_a(j)=5 floor(j/5)+(j+a mod 5) on A and ρ_b on B. This gives 2×2×25=100 cross-class signed perfect matchings.

| Permutation π | Sign string 1 | Sign string 2 |
|---|---|---|
| `0156723489` | `++++-+-+++` | `++-+--++--` |
| `0146758923` | `+-+++--+--` | `+--++-+-++` |

The two families have disjoint edge sets. The exact deterministic checker [verify_bshm400.py](verify_bshm400.py) constructs all 190 matchings, verifies each is a perfect matching and checks all 17,955 distinct unordered matching pairs. For each pair, the number of same-sign common edges equals the number of opposite-sign common edges:

| Number of common edges | 0 | 2 | 4 | 6 | 10 |
|---|---:|---:|---:|---:|---:|
| Number of pairs | 15156 | 1708 | 896 | 100 | 95 |
| Same-sign common edges per pair | 0 | 1 | 2 | 3 | 5 |
| Opposite-sign common edges per pair | 0 | 1 | 2 | 3 | 5 |

Thus WW^T=10I_190. The preceding construction applies with n=20, d=190, u=10 and proves the theorem. The finite signed-matching check is exhaustively specified in the displayed seven seed lines and uses exact integer operations.

## 4. Complete witness and replay

The first 190 rows of [the complete matrix in sign notation](BSHM400_full.txt), or the same matrix in [integer CSV format](BSHM400_full.csv), are the first split; the 210 remaining rows are its complement. The [row-index convention](BSHM400_split_rows.txt) is zero-based. The full matrix contains 400 rows of 400 signs.

    python3 verify_bshm400.py --write

The verifier constructs the matrix without search, checks every unordered pair of distinct rows and columns (79,800 of each), and checks all 79,800 column pairs for each split, obtaining +10 and −10 exactly 39,900 times each. SHA-256 of the ASCII sign matrix (400 lines, each followed by LF):

    aff5bba6cc4254c5cdb60ac852ce6ba4526d177475bb5d7d7095cbe6c3aebbc2

See the [exact replay log](BSHM400_RECHECK.log). No floating-point arithmetic or external packages are required.

## 5. Scope and literature

The first parameter is listed as unresolved in Table 2, and the family appears in Section 7(iii), of J. Jedwab, S. Li and S. Simon, *Constructions and Restrictions for Balanced Splittable Hadamard Matrices*, Electronic Journal of Combinatorics 30(1), #P1.37 (2023), [DOI 10.37236/11586](https://doi.org/10.37236/11586). The earlier order-144 witness is [BSHM-009](BSHM144_EXISTENCE.md); it remains unchanged. This is an explicit solution for order 400 and its complementary parameter, not a solution of every order in the family, an ordinary BH/CBH nonexistence result, or a new claim about the existence of the corresponding strongly regular graph parameters. This increment makes no global priority claim; the targeted literature comparison is not exhaustive.



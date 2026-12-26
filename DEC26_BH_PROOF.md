# 26 December 2026 — ordinary Butson nonexistence proofs

Xi Ge. These are ordinary BH statements, not restrictions to circulant, cocyclic or bordered models. Phase order and order of the two primes must not be interchanged.

**BH-048.** For distinct odd primes p,q and a≥1, no BH(p+2q,p^a q). The p<q and q=3 ranges extend the prior register; p>q≥5 was already covered by BH-020.

**BH-049.** For p>q≥5, p≥11, both s=7 and s=8 give no BH(p+s q,p^a q). The old q=7 subrange is credited to BH-022, including the appropriate high-exponent overlap where applicable.

**BH-050.** For p>q≥7 and s=6, no BH(p+6q,p^a q) unless (p,q) is (11,7) or (13,7). These two exceptions are not asserted to exist.

**BH-051.** The 66 pairs in DEC26_BH_POINTS.csv are nonexistence results; for a row (n,p,q,s) the proof applies to BH(n,p^a q) for every a≥1. The four weighted certificates (25,33), (61,133), (79,143), (85,209) are included, not counted again. The concrete square-free records are distinct and absent from the preceding bounded atlas; outside literature priority remains a candidate. The prior report's 407 cases include already-known arithmetic exclusions and are not counted as independent new results.

## Joint-difference projection

For n=p+sq, 1≤s<p, an alleged matrix H can be written H_ij=ζ_{p^a}^{x_ij}ζ_q^{y_ij}. Since gcd(n,pq)=1, phase scaling makes every row and column sum of x and y zero modulo their respective rings. By [Lam–Leung (2000), Theorem 3.3](https://arxiv.org/abs/math/9511209), the two-prime nonnegative vanishing sum decomposes into p- and q-cycles. The congruence of the lengths forces one p-cycle and s q-cycles; on the p-cycle y is zero from the normalized difference sum, while x traverses a coset of the subgroup of order p. On a q-cycle x is constant and y takes every residue.

The projected matrix A=(ζ_q^{y_ij}) satisfies AA*=A*A=sq I+p J and AJ=JA (associate A( A*A )=( AA* )A). Its common row/column sum α has squared modulus R=pn+sq. Every row and column has the same phase multiplicities w=(w_0,…,w_{q−1}): their differences have total zero and vanish at ζ_q, so by Φ_q they are zero. Put C=s(n−1), D=n²−(q−1)C, M=max w. From the coefficient comparison of α conjugate(α), we obtain
- Σw=n, Σw²=D;
- Σ_i w_i w_{i+t}=C (t≠0).

For an ordered pair of distinct rows, partition columns by x-difference (similarly transpose). A label class contains d q-cycles and e∈{0,1} p-cycle positions, length L=qd+e, with d+e equal-y positions. For color t let f_t count its positions in the second row and z_t count positions where both rows have color t. Summing over all ordered row and column pairs and their classes,
Σ[f_t(f_t−1)−(L−1)z_t]=0.
Indeed, count rectangles with equal x-difference across the two columns, and both entries of the second row of color t. Fixing row pairs counts f_t(f_t−1); fixing column pairs counts (L−1)z_t. Transposition gives the symmetric total. Summing over t, write V=Σ_classes Σ_t f_t(f_t−1), U=Σ_classes(d+e)(L−1); some ordered pair has V≤U.

Let r be the number of classes with d>0, h the number of these having e=1, k=p−h the number of singleton classes. Then 1≤r≤s, 0≤h≤r, and b=s−r+1, e'=[h>0]. The maximal U is at most
U0=(b+e')(qb+e'−1)+2q(h−e')+(q−1)(r−1−h+e').
This follows by moving marked classes' e's to largest d and concentrating excess over 1 in the largest d, since qd²−d+(q+1)ed is convex in d. Put T=r(U0+sq+h). If g_t counts color t among singleton classes, then Cauchy on each color gives ||w−g||²≤T. Since Σg=k, we get
√D ≤ k+√T; D−2kM+k≤T; M≤k+(r+√(r²+4rU0))/2 
(the latter from V≥(M−g_0)²/r−(M−g_0), after translating a maximum to color zero). Moreover if M−k≥floor(C/M), removing k units from the maximal component minimizes the remaining square sum, giving D−2kM+k²≤T. The correlation identity implies M(w_t+w_{−t})≤C, so
n−M ≤ (q−1)floor(C/M)/2,
(n−M)²/(q−1)≤D−M²≤(n−M)floor(C/M).
Also ceil(D/n)≤M≤floor(√D). The finite inequality test I exhausts r,h,M in these bounds, using integer square roots only.

## Norm and multiplicity tests

Let ℓ∤m and some power of ℓ equal −1 mod m. At each prime ideal over ℓ in Q(ζ_m), complex conjugation fixes that prime ideal (it belongs to the Frobenius decomposition group), and ℓ is unramified. Hence a rational algebraic norm β conjugate(β) has even ℓ-valuation.

B: for odd n apply this to det H, whose norm is n^n; an odd valuation at ℓ with simultaneous self-conjugacy mod pq gives a contradiction. Raise a self-conjugacy exponent by p^{a−1}, an odd number, to lift to p^a q. G: for even n apply to det A/α, norm (sq)^{n−1}; the quotient is an algebraic integer by restricting A to the invariant integer lattice of zero-sum vectors (basis e_i−e_n). R: apply to α, norm R. No parity conclusion is drawn at a ramified prime.

For W, take P0⊂F_q^* of order d0=gcd(q−1, the multiplicative orders mod q of all ℓ|R with odd order). If no such ℓ, use d0=q−1. For even-order primes all prime ideal valuations of (α) over ℓ are the same by conjugation and the rational norm, while for odd orders P0 lies in each decomposition group. Hence P0 fixes (α). For its generator g, σ_g(α)/α is an algebraic unit with all complex conjugates of modulus 1. It is a root of unity by Kronecker, necessarily +ζ_q^t since reducing modulo 1−ζ_q gives α≡n≠0. Comparing coefficients, w is invariant under i↦gi−t. Translate the unique fixed point to zero for d0>1, allowing w_0=0,…,M; for d0=1 put any maximum there. The nonzero residue orbits have size d0; exhaust their common integer multiplicities, keeping the remaining (sum z, square sum b) bounds 0≤z≤b≤min(Mz,z²), z²≤j b for j remaining orbits, b≡z mod 2. Check every nonzero-shift correlation and the maximum. If none, W excludes the point.

## The four weighted J certificates

For the four exceptional points listed below the I/W screens allow just the stated sorted multiplicities, up to zeros; the attached program verifies each. Write b for the number of positive colors other than the maximum M. In each label class put f=f_0, z=z_0 and
V0=f(f−1)−(L−1)z, V1=Σ_{t≠0}f_t(f_t−1)−(L−1)(d+e−z).
Both sum to zero over two directions by the rectangle identity. If L−f=b u+v, 0≤v<b, V1≥(b−v)u(u−1)+v(u+1)u−(L−1)(d+e−z) by convexity. Exhaust 0≤d≤s, e=0,1, d+e>0, 0≤f≤L, 0≤z≤min(f,d+e), z=f when d=0, to verify ηV0+V1≥Ad+Be+Ef−J0 z with the following constants.

| n | (p,q,s) | M | b | η | A | B | E | J0 | gap |
|---|---|---|---|---|---|---|---|---|---|
|25|(3,11,2)|10|5|3|−68|0|22|22|36|
|61|(19,7,6)|37|3|2|−25|−3|10|7|456|
|79|(13,11,6)|34|5|2|−45|−3|14|11|684|
|85|(19,11,6)|45|10|1|−42|−10|10|0|672|

For each ordered pair Σd=s, Σe=p, Σf=M; z totals nM(M−1) on each direction. Divide the summed inequality by 2n to get 0≥(n−1)(As+Bp+EM)−J0 M(M−1), the positive gap in the table. Contradiction. The independent dynamic-programming check recomputes the lower bound for other colors.

## Ternary projected design and graph tests (D/S)

When q=3, permute colors (all permutations affine). For a sorted multiplicity profile (n−k−b,k,b), b=0 or 1, let B,E be the indicator matrices of colors 1,2. The common row/column sums and projected Gram identity yield BE^T=EB^T and BB^T+EE^T+BE^T=sI+(k+b−s)J by comparing coefficients in the Eisenstein ring. If b=0 this is a symmetric design of parameters (n,k,k−s). At even n the squared determinant is k²s^{n−1}, requiring s square; this excludes n=58,86,94 with their table profiles. At odd n Bruck–Ryser–Chowla requires a nonzero primitive integer solution z²=sx²+(−1)^((n−1)/2)(k−s)y². For (n,k,s)=(61,21,14), reducing mod 7 forces 7|z then 2x²+y²=0 mod 7 forces 7|x,y. For (67,12,10), reduction mod 5 forces 5|z,y then 5|x. Infinite descent excludes both. If b=1, set E=I by permuting columns. B is a regular simple graph adjacency matrix, and B²+B=(s−1)I on the orthogonal complement of the all-one vector. Its two eigenvalues are (−1±√(4s−3))/2. Trace zero requires their multiplicity difference (n−1−2k)/√(4s−3) integral. This excludes the two remaining S candidates. The related graph method in [Bruzda et al. (2026)](https://arxiv.org/html/2611.24322v1#S3) is credited; their Theorem 3.3 assumes p≡2 mod 3, whereas these two points have p≡1 mod 3. All profiles and checks are in the replay files.

## General families and finite cutoffs

For p>q and s≥2, T≤q A_s where A_s=max_{r,h}T(1,s,r,h) (monotonicity in h, then h=r). Using D=p²+spq+sp+s(s+1)q−s>p²+spq and k≤p in √D≤k+√T implies sq<2√(q A_s)+A_s. Hence q<4 A_s/s (at and above this cutoff the right-hand side divided by q is smaller than s). Also M>p+s since D=n(p+s)+s(q−1). If p≥s²q, then C/M<s+1, so n−M≤s(q−1)/2. Writing l=n−M and using Σ_{t≠0}w_t²≥l, gives s(q−1)(n−1)≤2nl−l²−l≤2(n−1)l≤s(q−1)(n−1). Equality forces l=1 contradicting s(q−1)≥4. Therefore p<s²q. A_s for s=2,6,7,8 is 16,144,196,256. The verifier exhausts all (p,q) within these cutoffs (inclusive) and checks the exact norm, inequality, profile and weighted screens. Counts: 110, 4970, 9843 and 14412, respectively, with only the two s=6 exceptions stated above.

For p<q,s=2, the possible T values are r=1: (6q−2,8q+1); r=2: (8q−4,10q,12q+4). For q≥11 the maximum k+√T occurs at r=h=2 (successive increments in √T along r=2 exceed 1). Thus 2p(q+3)−6q−10≤2(p−2)√(12q+4). The left minus right grows with p; for p=7, its squared comparison is 64q²−688q+624>0 for q≥11; for p=5 it is 16(q−1)(q−16)>0 for q≥17. Remaining p=5 cases q=7,11,13 are finite.

For p=3,s=2,q≥37, D=12q+13,R=8q+9, and (n−M)²≤(q−1)(D−M²) gives M≤2+√R≤(q+3)/2. Group rows by their x-vectors modulo 3^{a−1}; within a group h=r because all x-differences in subgroup K of order 3; conversely h=r implies all differences lie in one coset, which must be K by normalized zero sum and gcd(n,3)=1. For every pair V−U≥(D−2kM+k−T)/r. For (r,h)=(2,2),(1,1),(2,1),(2,0),(1,0) this gives respective lower bounds 5−M,4q+14−4M,q+15/2−2M,2q+10−3M,6q+18−6M. These are ≥(7−q)/2,2q+8,9/2,9/2,9/2, respectively. Within a group, connect pairs of type (2,2); their two q-cycle labels in K are distinct, sum to zero and both nonzero, so such a pair has exactly one equal x entry. Four mutually connected rows would have at least one equal pair at every column (four values in a three-element coset), but only six pairs each equal once, impossible since n>6. Turán gives at most 2Σ m_i²/3 ordered connected pairs for group sizes m_i. Writing S0=Σ m_i², the row direction sum of V−U is at least 9n²/2−(2q+8)n+((q+15)/3−9/2)S0>0; same for columns. Contradicts the rectangle identity. Finally p=3 with q∈{5,7,11,13,17,19,23,29,31} and the three p=5 exceptions are all excluded by the fixed finite tests.

## Evidence and literature boundaries

[Finite points](DEC26_BH_POINTS.csv), [result register](DEC26_BH_RESULTS.csv), [exact replay log](DEC26_BH_RECHECK.log), [verification sources and reference outputs](DEC26_BH_Verification.zip). The finite source verifier and an independent weighted certificate were rerun; the complete seven CSV tables and two logs matched byte-for-byte, with 407 exclusions (including prior cases) before the novelty filter. The new 66 points were compared with the previous live atlas and BH-019–024 rules; no match. External sources explicitly reported in the proof are Lam–Leung, Brock, Bruck–Ryser–Chowla and Bruzda et al. The conservative source audit already removed prior-explicit/theorem cases and arithmetic-only/held cases. This is not an exhaustive world literature clearance.

BH(98,10) is not a new existence parameter: Schmidt–Wong–Xiang [BH constructions](https://www3.ntu.edu.sg/home/Bernhard/Publications/pub/BH_Constructions.pdf) give BH(49,10) since 7=2+5; tensor with the real H_2. An alternative construction does not change that status. The general BH(78,10) is still undecided; cocyclic and narrower automorphism restrictions and 27,040 class counts are kept separate pending complete independent proof audit. No new DOI or manuscript upload.


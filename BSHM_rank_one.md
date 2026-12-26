# BSHM-001 — Rank-one block obstructions

**Scope.** These are exclusions of a specified block structure, not unrestricted nonexistence of BSHM. The parameter family is `BSHM(q²,q(q−1)/2,q/2,−q/2)` with q=4m, m>1 odd. A BSHM(n,l,a,b) is a real Hadamard matrix H of order n with a selection X of l rows whose different columns have pairwise inner products a or b.

## Statement

Suppose the rows and columns of H can each be partitioned into q groups of q coordinates and every one of the q² blocks has rank one. No such H can realize the indicated split if any of the following holds:

1. m is an odd prime power.
2. A prime p dividing m satisfies m≤2p(p−1).
3. Distinct primes p,l divide m, r=p^v_p(m) satisfies r²>m, and m≤(pl)².

Consequently every odd 3≤m<105 is excluded **in this block model**. At m=3 this excludes both a Kronecker product of two order-12 Hadamard matrices and the stated more general block model, for BSHM(144,66,6,−6). m=105 is only the first value not covered by these criteria.

## Proof

Give selected rows weight +1 and remaining rows weight −1, with W the weight diagonal. Then S=HᵀWH/q=(2XᵀX−q²I)/q is a sign matrix with diagonal −1 and S²=q²I.

**Block lemma.** For square Hadamard factors B,C of order q, suppose L=Bᵀdiag(d)C/q is a sign matrix with integral d. If 4 divides every d_i, write d_i=4h_i. Each alternating sum on a rectangle of mL is divisible by 4, since it sums products of two even differences. Since m is odd, so is the alternating sum of L divisible by 4. A 2×2 sign block with such a sum has zero determinant. L has rank one; invertibility and ||L||²_F=Σd_i²=q² give exactly one nonzero d_i of magnitude q. If B=C, normalize its row eigenvectors at the first coordinate. The eigenvalues are even, and differences of eigenvalues are sums of q/2 even terms ±2, hence divisible by 4. Let σ be the common diagonal of L. If all eigenvalues are 0 mod 4, the first result yields (σq,0,…,0). Otherwise subtract 2σI, still a sign matrix, and use the first result. This yields (−σ(q−2),2σ,…,2σ), up to order.

**Reduction.** Write H_(i,s),(u,j)=A_i(s,u) B_u(i,j) using the rank-one blocks. The diagonal block equations for HHᵀ and HᵀH imply that every A_i,B_u is Hadamard of order q. With a_iu=A_i(:,u), weights w_i in row group i, and d_i(u,v)=a_iuᵀ diag(w_i)a_iv, one has
```
S_uv=B_uᵀdiag(d_i(u,v))B_v/q,
Σ_i d_i(u,v)^2=q²,      Σ_v d_i(u,v)^2=q².        (1)
```
The first follows from Frobenius norm, the second from A_i A_iᵀ=qI. The diagonal d_i(u,u)=Σ_s w_i(s) is independent of u, so the block lemma gives the same exceptional index 0 in every diagonal block. All d_i have the same residue 0 or 2 modulo 4, because d_i(u,v)−d_i(u,u) changes q/2 signs, each by ±2.

**Closed-four obstruction.** If every |d_i| is h or q−h, with h=0 or 2 and the diagonal large value confined to index 0, (1) gives for each i≠0 and u exactly (q−h²)/(q−2h)=1 large entry, at v=π(u)≠u. Symmetry makes π a fixed-point-free involution. The suitably signed componentwise product of each paired column of A_i differs from w_i in h/2≤1 entries. For two distinct pairs their products differ in at most two places. Normalize one of the four columns to all ones. The negative sets of the other three columns have size q/2 and pair intersections q/4; their symmetric difference has size 4 times their triple intersection. Even after overall sign changes the distance between the paired products is divisible by 4, hence zero. The four columns have constant componentwise product. Normalize them to 1,a,b,ab. The four cells of (a,b) each contain the odd number m of entries. Any fifth column orthogonal to all four must have sum zero in each cell (invert the 4×4 sign character matrix), impossible. This is the closed-quadruple obstruction (see Orrick). The residue-0 branch is therefore impossible.

**Residue-2 branch.** Set e_i=d_i/2. The block lemma gives w_0 with one negative entry and every other weight with 2m+1 negative entries. Normalize the exceptional row of A_0, compensating in B_u. Then e_0(u,u)=2m−1, e_0(u,v)=−1 if u≠v. For i≠0 normalize the product of a_iu on the odd negative set to +1 by column signs, compensating again in B_u. This gives e_i(u,u)=−1 and e_i(u,v)≡1 (mod 4) for u≠v: the restricted columns differ on an even number of those positions.

For p|m and r=p^v_p(m), fix b and let T_p contain indices whose e_i(b,u)² and e_i(b,u)e_i(u,v)e_i(v,b) are congruent mod p to those of index 0, i.e. 1 and −1 respectively. Define Φ(x)=B_bᵀdiag(x)B_b/q, a unital pointwise-product to matrix-product homomorphism. The images of the squares and triple products are S_bu S_ub/4 and S_bu S_uv S_vb/8. Thus their denominators are powers of 2. The polynomial 1−(x−c)^φ(r) modulo r is 1 when x≡c mod p and zero otherwise, by Euler's theorem and φ(r)≥v_p(m). Multiplying these indicator polynomials gives f≡1_T modulo r; Φ(f) has only powers of 2 in its denominator, hence qΦ(f)≡0 mod r. In particular B_b restricted to T obeys B_TᵀB_T≡0 mod r and r divides |T|. Index 0 belongs to T, so some i≠0 does too. For i∈T choose β_u=±1 with e_i(b,u)≡β_u mod p. Then
```
e_i(u,v) ≡ −β_u β_v (mod p).                          (2)
```

**Large prime-power factor.** If r²>m, T is the entire index set. Otherwise put k=|T| and G=B_TᵀB_T. G²=qG and G_xx=k; thus Σ_(y≠x) G_xy²=k(q−k)≤4m². For odd k all q−1 off-diagonal terms are nonzero multiples of r, contradiction since (4m−1)(m+1)>4m². For k≡2 mod4, classify restricted columns by negative parity and take a column in the larger parity class; at least q/2−1 off-diagonal inner products are 2 mod4. For 4|k both parity classes must be nonempty: normalize B's first row and column. Its q−1 nonfirst column negative indicators over F_2 have Gram J+I of rank q−2; they span the even-weight space with first coordinate 0. If all parities coincide, the indicator of T is in the span of 1 and the first coordinate vector, and even weight implies T is empty or full. Contradiction. Choose a column from the smaller class, yielding ≥q/2 inner products 2 mod4. In both even cases the lower bound 4(q/2−1)r² exceeds 4m² (such inner products are divisible by 2r). This proves the assertion.

**Condition 1.** For m=p^a, T is full and e_i≡δ_i=±1 mod p. Set t=p^(a−1). Iterated binomial expansion gives e_i^t≡δ_i mod m. For L=S_uv the integer matrix (LLᵀ)^((t−1)/2)L has expression B_uᵀdiag((2e_i)^t) B_v/q. Therefore K=B_uᵀdiag(δ_i)B_v≡0 mod m. Every entry of K has the same mod-4 residue 0 or 2, by normalized sign column distances q/2. If residue 2 all absolute values ≥2m, incompatible with KKᵀ=q²I. Otherwise q|K, hence K=qP for a signed permutation P. Consequently LPᵀ=B_uᵀdiag(d_iδ_i)B_u/q; it is a sign matrix so the block lemma gives magnitude 2 or q−2 in the residue-2 branch. The closed-four obstruction applies.

**Condition 2.** Take i∈T\{0}. Choosing u in the larger β-class, at least 2m−1 other v have e_i(u,v)≡−1 mod p by (2). Since e_i(u,v)≡1 mod4, those magnitudes are at least 2p−1. From (1),
```
m(m−1)=Σ_v (e_i(u,v)^2−1)/4 ≥(2m−1)p(p−1).
```
If m≤2p(p−1) this exceeds m(m−1).

**Condition 3.** Use the same b for p and l with r²>m; T_p is full. Select i≠0 in T_l. Label u by g_u=(β_u,γ_u)∈{±1}² using (2) for both primes. Put t=pl. On distinct u,v, the minimum cost (e_i²−1)/4 according to g_u g_v is D=t(t−1) for (++), zero for (−−), and A,B for (+−),(−+). The latter minimal magnitudes are x and 2t−x, 1≤x≤2t−1: the two odd residues are 1 mod4 and opposite modulo t, interchanged by z↦2t−z modulo 4t. Hence (t²−1)/2≤A+B≤D. The four eigenvalues of the group cost matrix are D±A±B, all nonnegative. For label multiplicities n_g, decomposing into the constant vector and its orthogonal complement gives Σ_uv L(g_u g_v)≥q²(D+A+B)/4. Deduct the q diagonal costs D and use (1): m(m−1)≥m(D+A+B)−D. But m≤t² implies D+A+B−(m−1)≥(t−1)²/2, and m≥t≥15 gives m(D+A+B−m+1)>D. Contradiction.

For the finite corollary, prime powers use condition 1. If m<105 has largest prime ≥11, condition 2 holds; for largest prime 7 one has m/7≤9. With largest prime 5 and multiple distinct primes, m=15,45,75: use condition 2 for 15 and condition 3 with r=9,25 for 45,75. This exhausts the range.

**Reference and scope.** W. P. Orrick, [Switching operations for Hadamard matrices](https://doi.org/10.1137/050641727), provides the closed-four background; Jedwab–Li–Simon [2023](https://doi.org/10.37236/11586) formulate the general open BSHM family. This proof does not settle that family without the block hypothesis. The finite arithmetic is also replayed in `local/BSHM144_Range.py` in the certificate archive.

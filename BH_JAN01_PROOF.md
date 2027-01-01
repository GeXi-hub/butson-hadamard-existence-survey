# Ordinary Butson nonexistence: two-prime sum orders and five finite-order phase families
Xi Ge and Zihong Tian (Hebei Normal University). ORCID (Xi Ge): https://orcid.org/0009-0009-3316-5622.

Research record dated 31 December 2026; English incremental proof record prepared 1 January 2027. The scope is ordinary (not necessarily circulant) Butson matrices. We write `BH(n,h)` for an `n by n` matrix H whose entries are h-th roots of unity and satisfy HH*=nI. This record is a mathematical proof and exact-verification supplement; it does not profess a global priority certification. Known cases and previous records are retained and identified.

## 1. Two-prime sum orders

**Theorem 1.** If u and v are distinct primes and a,b are positive integers, BH(u+v,u^a v^b) does not exist.

The previously published BH-020 covers u,v at least 5. The smaller-prime-2 branch with phase exponent one is already Banica–Bichon–Schlenker [2, Theorem 7.9(1)]. The case (u,v)=(2,3) follows from Haagerup's classification [3], and the squarefree (3,5) instance BH(8,15) is known by Lampio–Östergård–Szöllősi [4, Theorem 4.11]. The incremental scope is the smaller-prime-2 and smaller-prime-3 branches beyond these earlier cases. We give the unified proof, without relabeling the covered range as new.

**Proof.** Exchange the primes to assume u<v. For (u,v)=(2,3), equivalence of every order-five complex Hadamard to F5 implies that its set of cross ratios contains a primitive fifth root. Row/column permutations and unit row/column scalars preserve the cross-ratio set; 5 does not divide 2^a 3^b, a contradiction. Assume v≥5.

Write H_ic=ζ_(u^a)^(x_ic) ζ_(v^b)^(y_ic), with x and y in the corresponding cyclic residue rings, and n=u+v. By the two-prime vanishing-sum decomposition [1, Theorem 3.3], every difference of distinct rows or columns can be partitioned into one u-cycle P and one v-cycle Q: the only nonnegative solution to iu+jv=u+v is (1,1). On P the x differences are distinct and y is constant; on Q the x difference is constant and y traverses a coset of the order-v subgroup.

**Cocycle normalization.** For three cyclically oriented row differences, let c_i be the y constant on P_i. Subtract c_i from the i-th difference. The adjusted three differences sum at each column to a constant δ=−sum c_i and vanish on their respective P_i. We prove δ=0. If a counterexample to these local conditions exists, choose b least. Summing over columns modulo v gives nδ=0 modulo v since each Q traverses a coset of an order-v subgroup (its sum modulo v is zero). Thus δ≡0 modulo v and b≥2. On Q_i each adjusted y difference is congruent modulo v to some r_i. Let B be the matrix whose row at each column consists of the three indicators of membership in Q_i. Then Br=0 modulo v. Every square minor of this three-column 0–1 matrix has absolute value at most 2, so the rank modulo v is its rational rank. Lifting the free variables from the residue field and solving the pivotal nonsingular minor over the rationals gives a rational null vector with denominators prime to v and residues r; clearing the denominators by a multiple equal to 1 modulo v gives an integer lift r~ with Br~=0 and r~≡r (mod v). Subtract r~_i on Q_i and divide all values by v. The local conditions persist in Z/v^(b−1), including traversal of the order-v subgroup; the constant is δ/v≠0. This contradicts minimality. The proof is identical for columns. Thus the constants on P are a difference of row potentials, and separately a difference of column potentials. Subtract these potentials; the two normalizations do not interfere, because operations on columns preserve row differences and vice versa. Hence every P has y difference zero.

**Projected Gram.** Put A_ic=ζ_(v^b)^y_ic and let J be the all-ones matrix. We have AA*=A*A=vI+uJ. Associativity gives AJ=JA=αJ for some α, and the all-ones vector yields |α|²=u²+uv+v.

For every ordered distinct row pair (i,j), group columns by x_ic−x_jc. The group G containing Q has size v+e with e in {0,1}; all other u−e groups are singletons. For any group B let F_B=sum_(c in B) A_jc. Use the analogous definitions for ordered distinct column pairs. Summing |F_B|²−|B| over groups and ordered row pairs, then expanding the squares and swapping the summation, yields the sum of ve over ordered column pairs: for a fixed distinct column pair (c,d) and a fixed row j, the admissible first rows are precisely the other rows in the same x difference group. In its large group the sum of A_jc conjugate(A_jd) equals e, since the Q contributions vanish and the P positions contribute 1. Its contribution is (v+e−1)e=ve, while singleton groups give zero. Exchanging rows and columns gives the symmetric identity. Consequently the sum over both directions and all ordered pairs of [sum_B (|F_B|²−|B|)−ve] is zero.

Some pair has |F_G|²≤v+(v+1)e. The singleton terms and the common sum α give |α|≤u−e+sqrt(v+(v+1)e). Subtracting the squares of these bounds from u²+uv+v gives u(v−2sqrt(v)) for e=0, and (u−1)(v+2−2sqrt(2v+1)) for e=1. Both are positive for v≥5: (v+2)²−4(2v+1)=v(v−4)>0. Contradiction. ■

## 2. Five finite-order phase families

**Theorem 2.** For every positive integer a, none of the following matrices exists:
- BH(25,3·7^a);
- BH(31,3·13^a);
- BH(40,3·13^a);
- BH(68,3·29^a);
- BH(55,7·13^a).

The arguments apply to arbitrary ordinary Butson matrices, not only circulant ones or matrices satisfying additional model restrictions. The accompanying exact programs check the finite enumerations and the integer certificate.

### 2.1. Common projected structure

Suppose n=p+sq, where p,q are distinct odd primes, 1≤s<p, and H is BH(n,p^a q). Write H_ic=ζ_(p^a)^x_ic ζ_q^y_ic. The two-prime zero-sum decomposition has one p-cycle P and s q-cycles Q for every row or column pair (uniqueness of the nonnegative solution to ip+jq=n). Normalize row and column sums of y to zero modulo q, possible because q∤n. The q-cycle contributes zero to the y-difference sum, so the constant y difference on P is zero.

Let A_ic=ζ_q^y_ic. Then AA*=A*A=sq I+pJ, and AJ=JA=αJ, giving |α|²=pn+sq. Since the only rational relation of degree at most q−1 among the q-th roots is their sum, each row and column of A has the same color multiplicities w=(w_0,...,w_(q−1)). Expanding |α|² yields
`sum_i w_i=n; sum_i w_i w_(i−r)=s(n−1) for every r≠0 modulo q.`

### 2.2. A determinant congruence modulo p²

**Lemma.** Assume p≥5, gcd(n,3p)=1, H in BH(n,3p^a), and write A for its third-root projection. Suppose every prime ℓ|n satisfies ℓ^(p−1)≠1 (mod p²). Let F=Q(ω), ω=ζ_3, and K0=F(ζ_p). After multiplying a row by a p^a-th root, d=det H lies in K0 and
`N_(K0/F)(d) ≡ (det A)^(p−1) (mod p² Z[ω]).`
If also each ℓ|n satisfies ℓ≡2 mod 3, then (det A)^[6(p−1)] is scalar (an integer residue) modulo p².

**Proof.** Write ζ=ζ_(p^a), η=ζ_p, t=η−1, h=p^(a−1), K=F(ζ). Since gcd(n,p)=1, multiply a row by a p^a-th root so the sum of all x exponents is zero modulo p^a. Choose representatives x≥0 and set D(X)=det(X^x_ij ω^y_ij). Jacobi's determinant derivative gives nζD′(ζ)=d sum x_ij because H^−1=H*/n. Thus D′(ζ) is divisible by p^a in the full ring of integers O_K.

For a>1, the non-Wieferich condition means ℓ^(p−1) generates the units congruent to 1 modulo p in Z/p^a. Since ℓ≠3 and p−1 is even, this Frobenius power acts trivially on F. Therefore the generator σ of Gal(K/K0), ζ↦ζ^(1+p), fixes each prime ideal above every ℓ|n. As dd*=n^n, the quotient σ(d)/d is an algebraic unit and all its conjugates have modulus 1; Kronecker implies it is a root of unity. Its relative norm is 1. Its sixth-root component is therefore 1 (since [K:K0]=h), and its p^a-root exponent is divisible by p because the p-adic valuation of sum_(i=0)^(h−1)(1+p)^i is a−1. Hence, using σ(ζ)/ζ=ζ^p, write d=ζ^j f(η) with 0≤j<h, deg f≤p−2, f in Z[ω][X]. If a=1 take j=0. Since the rings of integers of these coprime cyclotomic conductors compose and Φ_(p^a) is monic,
`D(X)=X^j f(X^h)+Φ_(p^a)(X)E(X), E in Z[ω][X].`
Differentiate and multiply by ζ, using ζΦ′_(p^a)(ζ)=p^a/t:
`jd+hζ^j η f′(η)+(p^a/t)E(ζ) ≡0 (mod p^a O_K).`
Both last terms are divisible by h and d is a unit at primes above p, so h|j and j=0. Thus d∈K0. Dividing by h gives E(ζ)≡−η t f′(η)/p (mod t O_K). As E(ζ) is integral, f′(η) is divisible by t^(p−2) in O_K0. Write f(1+T)=sum_(i=0)^(p−2)c_i T^i. At each prime over p, t has valuation 1 while elements of F have valuations divisible by p−1. Terms i c_i t^(i−1) have pairwise distinct valuations modulo p−1; all must have valuation ≥p−2, so p divides every c_i with i≥1. Hence E(ζ)≡0 (mod t), and reduction modulo ζ−1 gives p|E(1) because its ideal contracts on O_F to pO_F. It follows that d≡f(1)≡D(1)=det A modulo t^p O_K0. Taking relative norms gives the claimed congruence because (t^p O_K0)∩O_F=p²O_F. Finally, if every ℓ|n is inert in F, the norm identity N(d) conjugate(N(d))=n^[n(p−1)] implies N(d) is n^[n(p−1)/2] times a sixth root of unity. Raise to the sixth power. ■

### 2.3. Excluding orders 25, 40, and 68

For q=3, all permutations of three colors arise from translating and negating y, so order the multiplicities as w=(u,v,z), u≥v≥z. Enumerate 0≤z≤floor(n/3), z≤v≤floor((n−z)/2), and u=n−v−z, retaining uv+vz+zu=s(n−1). Each of the following parameters gives a unique multiplicity triple:

| n | p | s | w | α | ℓ^(p−1) mod p² (ascending primes ℓ|n) |
|---|---|---|---|---|---|
| 25 | 7 | 6 | (16,9,0) | 16+9ω | 43 |
| 40 | 13 | 9 | (27,13,0) | 27+13ω | 40,14 |
| 68 | 29 | 13 | (52,13,3) | 49+10ω | 30,146 |
| 31 | 13 | 6 | (24,4,3) | 21+ω | 144 |

For the first three rows the lemma requires (αβ)^k to be scalar modulo p², where β=det A/α is an Eisenstein integer, β conjugate(β)=(3s)^(n−1), and k=6(p−1). (The value α is an eigenvalue and the characteristic polynomial quotient by X−α has integral coefficients.) For the first two rows, β is a unit times powers of 2 and 1−ω, since 2 is inert and 3 ramifies; β^k is an invertible scalar modulo p². Exact multiplication gives
`(16+9ω)^36 ≡15+21ω mod 49` and `(27+13ω)^72 ≡14+91ω mod 169`, contradictions.

For n=68, the factorization 13=(4+ω)(3−ω) gives β=ε(1−ω)^67(4+ω)^i(3−ω)^(67−i), with 0≤i≤67 and ε^6=1. Write (u,v) for u+vω modulo 841. Exact exponentiation yields α^168=(30,174), (4+ω)^168=(126,102), (3−ω)^168=(24,739). Since (1−ω)^168 is a scalar unit, the product of the first pair and respective i-th and (67−i)-th powers of the last two pairs must have second component zero. All 68 values have nonzero second component by the accompanying arithmetic.py, using multiplication (u,v)(c,d)=(uc−vd,ud+vc−vd). Contradiction.

### 2.4. Order 31: finite exact cover

For n=31,p=13,s=6, the unique multiplicities are (24,4,3), by the same enumeration. Let B and E be the color-1 and color-2 indicator matrices with four and three ones in every row and column. Expanding A=J+(ω−1)B+(ω²−1)E and comparing coefficients in AA*=18I+13J gives
`BE^T=EB^T, BB^T+EE^T+BE^T=6I+J.`
The analogous column identities also hold. Consequently any two rows intersect in one same-color nonzero position or in two cross-color positions of opposite orientation. The same is true of columns.

Fix a row (indexed 30). Its seven nonzero columns are E_i (0≤i<3), B_j (0≤j<4). The three E columns and four B columns intersect in row 30, and every E_i–B_j pair must also intersect in a unique row of reversed colors. These twelve rows are distinct because two E columns or two B columns intersect only at row 30. The remaining nonzero entries in the seven columns are private (not shared with another of the seven). Thus after row permutations they are exactly as follows: rows 2i and 2i+1 contain E in E_i; rows 6+3j,7+3j,8+3j contain B in B_j; row 18+4i+j contains B in E_i and E in B_j. All unspecified entries of those columns are zero.

Each additional column (zero in row 30) chooses three E positions and four B positions from the remaining 30 rows. The stated column condition with each fixed column is tested for every choice; 32,328 candidates survive. Interpret same-color pairs as covering both ordered directions, cross-colors as covering the direction from E to B. Every ordered distinct row pair must be covered exactly once by the Gram identities. One column covers 3·2+4·3+3·4=30 ordered pairs, leaving 31·30−7·30=720 after the fixed columns. Furthermore compatible columns have disjoint covered pairs. To search for a completion, choose an uncovered pair with the fewest surviving candidate columns (break ties lexicographically). Branch over every such column and retain compatible candidates. A zero candidate count or fewer than the required number of remaining columns terminates the branch; every completion necessarily contains precisely one column covering the chosen pair. This is an exhaustive search with no symmetry pruning beyond the proved initial normalization. The C++17 verifier repro31.cpp gives depth 0 to 5 node counts (1,912,77040,649728,266976,0). No branch reaches 24 added columns. The contradiction uses only the projection necessary conditions, independently of a.

### 2.5. Order 55: integer rectangle certificate

For n=55,p=13,q=7,s=6, the projection common multiplicities satisfy
`sum w_i=55, sum w_i²=1081, sum w_i w_(i−r)=324 (r=1,2,3).`
Enumerating all nonincreasing seven-part partitions and all placements with a largest multiplicity at index 0 gives only (31,2,2,6,2,6,6) and its reflection. Conjugation allows the displayed choice.

For an ordered row pair, partition columns by the x difference. Each group consists of d q-cycles and e P positions, with 0≤d≤6, e∈{0,1}, d+e>0; P has distinct x differences. Label group type k=d if e=1, otherwise k=6+d. Its multiplicity for y difference i is m_k(i)=d_k+e_k[i=0]. Let M_ab count columns in this group with ordered y colors (a,b). Use the same definitions for ordered column pairs. Denote [f]_k the sum over groups of type k for all ordered distinct row AND column pairs, divided by 2·55, then averaged over multiplication of all y values by 1,2,4 (these preserve the multiplicity vector). Define N_k=[1]_k, F^k_ab=[M_ab]_k, T^k_abcu=[M_ab(M_cu−[(a,b)=(c,u)])]_k. All these variables are in [0,55³]; T^0=0. The F array is invariant under exchanging row roles, the T array under exchanging rows or selected columns; all are invariant under the simultaneous color multipliers.

The following equations are certificate relations 2–6, in order:
1. sum_k d_k N_k=54·6;
2. sum_k F^k_ab=w_a(w_b−[a=b]);
3. sum_a F^k_(a,a−i)=m_k(i)N_k;
4. sum_c T^k_(a,b,c,c−i)=(m_k(i)−[a−b=i])F^k_ab;
5. sum_k T^k_abcu=sum_k T^k_acbu.

The first four count q-cycles, prescribed ordered colors, prescribed differences and a second distinct column of prescribed difference, respectively. The last transposes rectangles satisfying zero alternating x sum; after transposition the group type may change, so the identity sums over types. For any subset S of F_7² and any integer j, C=sum_(a,b∈S)M_ab is an integer, so −(C−j)(C−j−1)≤0 gives certificate relation 7:
`2j sum_(a,b∈S)F^k_ab − sum_(a,b),(c,u)∈S T^k_abcu − j(j+1)N_k ≤0.`

The file BH55.py enumerates the w vectors and stores 545 integer-weighted records specifying these relations (sets S encoded by sum 2^(7a+b)). All relation-7 multipliers are nonnegative. The program expands the indicated inequalities, collects equal coefficient variables using the above symmetries, and sums all negative coefficients: −2112. The right-hand side is −9999999999956. Since each variable lies in [0,55³], the certificate's left-hand side is at least −2112·55³=−351384000, strictly larger than the right-hand side. This is a contradiction. The certificate checks are entirely integer arithmetic; no numerical linear-programming solver is required. ■

## Verification and scope

Run `python3 arithmetic.py`, `python3 BH55.py`, and `g++ -std=c++17 -O3 repro31.cpp -o repro31 && ./repro31`. The three files are the exact verification programs accompanying the 31 December research record (comments translated to English). The output is preserved in BH_JAN01_RECHECK.log. The basic phase pairs (25,21), (31,39), (40,39), (55,91), (68,87) were absent from the live ordinary catalogue in the 1 January review; the new entries are family evidence, not a count of five independent global discoveries. Lam–Leung length and the odd-valuation self-conjugacy obstruction do not immediately exclude these five base pairs. Bruzda et al. [5, Theorem 3.3] does not cover these cases via its stated hypotheses (p=7 or 13 is 1 mod 3; the order-68 multiplicities have smallest entry 3, not 1; order 55 is a seven-phase projection). The explicit examples in Czifra et al. [6] do not state these five conclusions. The search is bounded and does not establish priority over every unpublished or inaccessible source.

## References

[1] T. Y. Lam and K. H. Leung, On vanishing sums of roots of unity, J. Algebra 224 (2000), 91–109. <https://arxiv.org/abs/math/9511209>.

[2] T. Banica, J. Bichon, J.-M. Schlenker, Representations of quantum permutation algebras, J. Funct. Anal. 257 (2009), 2864–2910, Theorem 7.9. <https://lmbp.uca.fr/~bichon/roq.pdf>.

[3] U. Haagerup, Orthogonal maximal abelian *-subalgebras of the n×n matrices and cyclic n-roots, in Operator Algebras and Quantum Field Theory, International Press, 1997, 296–322.

[4] P. H. J. Lampio, P. R. J. Östergård, F. Szöllősi, Orderly Generation of Butson Hadamard Matrices, Math. Comp. 89 (2020), 313–331, Theorem 4.11.

[5] W. Bruzda, D. Czifra, I. Nagy and F. Szöllősi, Power projections, Gram structures, and finite-field lifting of Butson Hadamard matrices, arXiv:2611.24322v1. <https://arxiv.org/abs/2611.24322v1>.

[6] D. Czifra, M. Matolcsi and F. Szöllősi, A nonexistence criterion and new constructions for Butson Hadamard matrices, arXiv:2511.11230v1. <https://arxiv.org/abs/2511.11230v1>.

[7] L. C. Washington, Introduction to Cyclotomic Fields, 2nd ed., Springer, 1997.

[8] T. Banica, G. Hiranandani, I. Nechita and J.-M. Schlenker, Small circulant complex Hadamard matrices of Butson type, arXiv:1311.5390v2, Question 1.4. <https://arxiv.org/abs/1311.5390v2>. The later published G. Hiranandani and J.-M. Schlenker paper (European J. Combin. 51 (2016), 306–314, <https://doi.org/10.1016/j.ejc.2015.05.010>) treats the circulant case, not the entire unrestricted claim above.

[9] Earlier public research record BH-020, 25 December 2026, <https://github.com/GeXi-hub/butson-hadamard-existence-survey/blob/main/RESEARCH_UPDATE_2026-12-25.md>.

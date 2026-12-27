# Further circulant Butson exclusions — 25 December 2026

Here CBH(n,h) means a perfect sequence on the cyclic group of order n with entries in the h-th roots of unity; equivalently a circulant Butson matrix. These results do not assert unrestricted BH nonexistence. Prior sufficient constructions and previously covered phase cases are not independent contributions.

<a id="bh-042-proof"></a>
## BH-042. Order 36, odd three-power phases with odd self-conjugating exponent

Let m>1, gcd(m,6)=1, and suppose 3^u = -1 modulo m for some positive odd u. For a≥1 and c≥0,
$$\operatorname{CBH}(36,2^c3^am)\text{ exists iff }c\ge1.$$
The part not already covered by BH-037, the public E1 criterion and other prior results is the relevant increment. In particular the phase pairs (36,21),(36,63) are in the pinned 64-case snapshot and are not excluded by those public criteria.

**Proof.** Sufficiency is the known product on C4 × C9 of the real perfect length-four sequence and Frank's length-nine ternary sequence. For necessity, enlarge the odd phase alphabet if needed to a≥2. Put \(\rho=\zeta_m,\eta=\zeta_{3^a},\xi=\zeta_9,\omega=\zeta_3\). Write the sequence as A(x,j) on C9 × C4. All Fourier coefficients
$$X_{v,s}=\sum_{x,j} A(x,j)\xi^{vx}i^{sj}$$
satisfy \(X_{v,s}\overline{X_{v,s}}=36\). Because u is odd, 3^u=-1 modulo lcm(4,m), so every prime over 3 in the conductor field is fixed by complex conjugation. Comparison of valuations shows 3 divides every X. Fourier inversion on C4 (4 a unit at 3) implies divisibility by 3 of \(\sum_x A(x,j)\xi^{vx}\) for each j and v, in the integer ring of the odd-conductor field.

We show each block of three at x=[t]+3y, for [t]=t^3 modulo 9, has the form \(a_{t,j}\omega^{-k_{t,j}y}\). Suppress j. Expand each entry uniquely as \(\eta^b\xi^{[c]}\rho^z\omega^e\), with 0≤b<3^{a-2}, c,e in F3. The terms \(\eta^b\xi^{[l]}\) form an integral basis over Z[ρ,ω], their exponents distinct modulo 3^{a-1}. The coefficient at v=[k]+3u and label (b,l) is
$$F_u=\sum_t H_t\omega^{ut},\quad H_t=\omega^{C(t,k,l)}\sum_{c=l-kt}\rho^z\omega^{e+ky},\quad C=\frac{[l-kt]+[k][t]-[l]}3.$$
Divisibility gives \(H_t=\sum_u(F_u/3)\omega^{-ut}\). At each prime over 3, mod π=ω−1, the zero-order moment M0(t,c) along every nonvertical line l=c+kt is constant. All lines of different slopes intersect, so M0 is constant on the entire affine plane for each b. If nonzero, all nine points must have one term, with the same ρ phase (reduction is injective on roots of order m). Let U(t,c),V(t,c) be the resulting exponent e and position y. Then V(t,·) is a permutation in each row. Mod π² the first coefficient along a line must be affine in t. Since the common ρ phase factors out, this requires the nine line sums of U(t,c)+kV(t,c)+C(t,k,l) to vanish in F3. The attached exact rank test exhausts all 6³=216 possible row permutations for V; in every case the nine equations in the nine U variables have coefficient rank 6 and augmented rank >6. Thus the nonzero-constant alternative is impossible (also valid over the residue extension).

Consequently each point's sum of m-th roots is divisible by 3 in Z[ρ] (the prime 3 is unramified there). A nonempty point has at most three roots. Since m is odd and 3∤m, a sum of at most three such roots cannot vanish (two roots need opposite signs, three need cube roots). The sum/3 is a nonzero algebraic integer whose conjugate moduli are at most the number of terms divided by 3. Its norm forces three terms, all equal by equality in the triangle inequality. Thus each row has one point with all three terms. The first moment M1(t,c;k)=ρ^z∑y(e+ky) is independent of k, since ∑y y=0 in F3, and along each line it is affine since M0=0. A nonzero moment at a point forces another nonzero point along each of the three nonvertical lines through it, hence at least four points, impossible for the ≤3-point support. Thus ∑y e(y)=0 in F3, which says e(y) is affine (its quadratic coefficient vanishes). This proves the block form.

Contract the three frequency classes: for k in F3 define B_k(t,j)=a_{t,j}ξ^{[k][t]} where the block slope is k, and 0 elsewhere. Direct Fourier transformation on C3 × C4 gives \(\widehat B_k(u,s)=X_{[k]+3u,s}/3\), of modulus 2 everywhere. Each B_k is therefore a complex cyclic weighing sequence of weight four on the cyclic group of order 12 with every nonzero term an odd root from the enlarged phase group. Its support has four points by Parseval. Among each of the 495 four-subsets of C12 at least one nonzero displacement has overlap size 1,2, or 4, as certified by the exact support test. No corresponding zero sum of 1,2,4 odd roots can exist: if an integer has no factor 2, the Lam–Leung length condition for a nonnegative root sum precludes these lengths (the only allowable prime ≤4 is 3, which cannot sum to 1,2,4). Contradiction.

This is a p=3 restricted proof, not an assertion of the more general contraction conjecture. Credit Gordon's character-contraction framework and Leung–Schmidt–Zhao's local affine-plane methodology. [Exact certificate](verify_cbh36_contraction.py).

<a id="bh-043-proof"></a>
## BH-043. Orders 4·3^r, phases 65, 70, 77 and divisors

For r≥2 and h dividing one of 65,70,77, CBH(4·3^r,h) does not exist. It suffices to treat the three maximal phases. The finite-field proof below uses joint difference constraints; it is an exact computation, not a floating-point search.

**Shared reduction for BH-043–045.** For N=3^r, h coprime to 3, M=lcm(4,h), let f_s(x)=∑j i^{sj}A(j,x) and \(X_s=\sum_xf_s(x)\zeta_N^x\). At any prime over 3, normalized v(3)=1, v(X_s)+v(conjugate X_s)=r. Thus at least one of the two is divisible by 3 locally. In the unramified base field Q(ζ_M), the extension by ζ_N is totally ramified and has integer basis of powers through degree 2N/3−1. The expansion using Φ_N(T)=1+T^{N/3}+T^{2N/3} gives differences of f_s(t),f_s(t+N/3),f_s(t+2N/3) as coefficients. Reduction therefore forces, for each pair of four-tuples a,b from the same block, for a single fixed mask S⊆C4,
$$\sum_j i^{sj}(a_j-b_j)=0\quad(s\notin S),\qquad
\sum_j i^{-sj}(a_j^{-1}-b_j^{-1})=0\quad(s\in S).$$
The mask depends on the prime and frequency, not on the block or tuple. The same equations may be imposed separately at any other prime.

**Exact pair proof.** In the field obtained by an irreducible factor of Φ_M mod 3, the attached independent [pair enumerator](verify_cbh36_pairs.py) enumerates every mask with ≤2 inverse frequencies; global inversion and coordinate reflection reduce all complements to these. Normalize a0=1 by a common phase. For each possible b0 and each difference D1, solve the direct Fourier equations for D2,D3 by a 2×2 system over F9 if the mask has size two. The determinant is nonzero for distinct direct frequencies. For a singleton mask the vector D is a single Fourier character, determined by D0. Empty masks imply a=b. For each admissible D_j, the dictionary contains every possible inverse-entry difference and exponent difference from all h² ordered entries; the program tests every combination against the inverse equations and rechecks the direct equations. Root order M and the field basis are checked exactly, no rounding. Every possible exponent difference belongs to:
- h=65: multiples of 5 modulo 65, hence μ13;
- h=70: {0,7,21,49,63}, hence {1,−ζ5,−ζ5²,−ζ5³,−ζ5⁴};
- h=77: {0}, hence {1}.
The shift N/3 would require a zero sum of length 4N from the corresponding set. For 65 the prime-phase polynomial requires length divisible by 13; for 70 the coefficients of 1,ζ5,…,ζ5⁴ must be identical but their signs force them all zero; for 77 every term is 1. Each is impossible. Smaller phases are included by divisibility.

<a id="bh-044-proof"></a>
## BH-044. Orders 4·3^r, phase 52 and divisors

For r≥2, CBH(4·3^r,52) does not exist (nor any phase dividing 52). Here ord_52(3)=6, φ(52)=24; use two distinct pairs of conjugate primes with reduction maps ζ52↦ρ and ζ52↦ρ^5 in F729, since 5 is not in ±〈3〉 modulo 52. The shared reduction yields fixed masks S,T. With integer exponents a=(a0,…,a3), define K(S,t;a)_s=∑jρ^{t ε_s(a_j+sjh/4)}, ε_s=-1 if s in S, +1 otherwise. Two tuples in a block must agree under both K(S,1) and K(T,5).

Common multiplication by a phase normalizes a0=0 in exponent notation. Because 4|h, modulation by i^j shifts masks cyclically; inversion/reflection complements them. So S can be restricted to {0},{0,1},{0,2}; all fourteen nonconstant subsets T are checked. An empty or full mask is injective. The exact [two-prime enumerator](verify_cbh36_52_56.py) evaluates K for each of the h³ normalized tuples, and for the other tuple all h common phases. The field is F3[x]/(x⁶+x⁵+x⁴+1), with a primitive generator checked by order tests. For h=52 the three first-mask nonidentical pair counts are 14592,960,159744; every second-mask intersection is empty. Thus all tuples in each block are identical; autocorrelation at N/3 is 4N rather than zero. This also proves the divisor statement.

<a id="bh-045-proof"></a>
## BH-045. CBH(36,56) does not exist

Use the same two-prime reduction for 56, since ord_56(3)=6, φ(56)=24 and 5 is outside ±〈3〉 modulo 56. Here 17 nonconstant mask-pair combinations survive. The exact code enumerates all ordered triples of mutually compatible tuples in each t=0,1,2 block of C9. A normalized first tuple a is paired with b via the first and second mask keys; for a third distinct tuple c intersect the neighbors of a and of b (with the latter renormalized by common phase). Repeated tuples are included separately and cyclic permutations and reversals restore all orders. Common phase and cyclic coordinate shifts preserve the energy data below. All-constant triples have zero energy and are included.

For every s∈C4 and ε=±1, write
$$H_t=\sum_{j,y} A(j,t+3y)i^{sj}\omega^{\epsilon y},\qquad X=H_0+\xi^\epsilon H_1+\xi^{2\epsilon}H_2,$$
where ξ=ζ9 and ω=ζ3. The three displayed basis elements are linearly independent over Q(ζ168), so \(X\bar X=36\) implies both
$$a+b+c=36,\qquad U+V+W=0,$$
where (a,b,c)=(|H0|²,|H1|²,|H2|²), U=H1 conjugate(H0), V=H2 conjugate(H1), W=ω^(−ε) H0 conjugate(H2). The conjugate sum also vanishes and \(U\bar U=ab, V\bar V=bc, W\bar W=ca, UVW=\omega^{-\epsilon}abc\). For nonzero abc, z=U/V is nonzero and not −1 and must satisfy
$$(ab+bcz)(z+1)-caz=0,$$
with \(-\omega^{-\epsilon}abc\,z^2(z+1)^2\) a cube, by cubing V. These necessary conditions remain valid after any reduction modulo a prime splitting 168, provided the denominators are nonzero. If abc=0 and zeros of H and its conjugate agree at that reduction, exactly two nonzero energies cannot satisfy the cross-term equation. If one-sided zero is encountered the implementation conservatively omits the zero shortcut for the entire prime. The nonzero-abc cube criterion is symmetric under permutation of the three energies: equivalently there must be three nonzero quantities U,V,W with sum zero, assigned paired norm products ab,bc,ca, reciprocal-weighted sum zero and fixed product ω^(−ε)abc. Permuting a,b,c permutes these three paired products and permits the same permutation of U,V,W. Hence sorting the three block energy vectors cannot discard a genuine solution.

For each mask pair the attached program takes exact energy vectors (eight s,ε combinations) modulo 2689, 3697 and 337; all are prime and 1 modulo 168. It first groups equivalent energy vectors, finds triples summing to 36 in all components by a dictionary, then tests the cubic equations. When passing to a second prime it refines every equivalence class and tries all refined triples; filtering remains necessary and never assumes a modular candidate is an actual sequence. Fifteen classes are eliminated by the first prime's energy equalities. For the two large classes (S={0,1},T={2,3} and S={0,2},T={1,3}), the first prime leaves respectively 23 and zero candidates after the cube test; the former leaves 8 candidates at 3697 and zero at 337. All 17 classes are therefore empty. Full exact replay is in [verification log](DEC25E_CBH_RECHECK.log).

## Scope and sources

- [Pinned public 64-item snapshot](https://github.com/acprk/butson-hadamard-prime-once/blob/f1660eb289df4a87f9cce0271775b4fcfe1c34bb/results/remaining-open-cases.json). Seven remaining order-36 rows are supplied by BH-042–045; order-36 phase 45 was already indexed under BH-037.
- [Gordon's character-contraction paper](https://arxiv.org/abs/2612.32507) concerns signed difference sets and circulant real weighing matrices. The restricted contraction argument credits this idea rather than claiming the general method.
- [Leung–Schmidt–Zhao](https://arxiv.org/abs/2611.39328v1) cover prime-square orders; [Do Duc](https://arxiv.org/abs/1903.07334), [Do Duc–Schmidt](https://arxiv.org/abs/1903.07310) and the [E1 public obstruction](https://github.com/acprk/butson-hadamard-prime-once/blob/f1660eb289df4a87f9cce0271775b4fcfe1c34bb/results/q2-series/theorem-e1.md) have overlapping cases and known sufficient constructions. [Lam–Leung](https://arxiv.org/abs/math/9511209) supplies the vanishing-sum length condition. No known covered point is counted again as a new candidate.
- Full comparison with [Leung–Chue–Zhao (2025)](https://doi.org/10.1007/s10623-025-01723-8) and Meng Zhao's 2024 doctoral thesis remains pending because lawful accessible full texts were not located. Thus mathematical certificate checks and pinned-snapshot improvement are not a global priority determination.

ChatGPT assisted with organizing research records, developing and checking mathematical arguments, developing and running verification programs, literature searches, and archive preparation. ChatGPT is not an author. Code MIT; original proofs/data CC BY 4.0.

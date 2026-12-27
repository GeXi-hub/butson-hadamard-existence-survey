# Circulant Butson matrices — 25 December 2026, third increment

Public proof notes, curated by gexi. This is a separate circulant classification register, not a revision of the V0.1.3 archive. CBH(n,h) denotes a circulant n-by-n Hadamard matrix with entries in the group of h-th roots of unity. A nonexistence statement for CBH does NOT exclude unrestricted BH(n,h).

## Checked conclusions

| ID | Conditions | Classification | Evidence and attribution |
|---|---|---|---|
| BH-031 | p odd prime; h positive | CBH(2p²,h) exists iff 4p divides h | Local two-frequency argument for p-divisibility; public prime-once obstruction and known construction for remaining steps. Priority candidate only. |
| BH-032 | p > 3 prime; h positive | CBH(3p²,h) exists iff 3p divides h | Short-support descent and Parseval; public prime-once obstruction and known construction. Priority candidate only. |
| BH-033 | p ≥ 7 prime; h positive | CBH(4p²,h) implies p divides h; for even h, existence iff 2p divides h | Independently checked restricted range. The p=5 necessity is not asserted here; all odd-phase sufficiency questions not decided. Priority candidate only. |
| BH-034 | q > 20 prime; a,b ≥ 1, c ≥ 0 | CBH(100,2^c 5^a q^b) exists iff c ≥ 1 | Direct deduction from Lam–Leung and Do Duc; public-theory-derived, not an independent novelty claim. |

All four entries give mathematical statements and scope, not four globally verified first discoveries. The large-prime two-factor result (BH-034) does not classify q ≤ 20 or phases with additional odd prime factors. Other candidate odd-phase and order-36 proofs remain under review and are not entered as solved problems. The full p=5 case of BH-033 remains under review, even though the sufficient construction for 2p dividing h is known. Existing unrestricted BH and GH records and their statuses are unaffected.

## Source boundaries

- Do Duc–Schmidt (2019), [Bilinear Forms on Finite Abelian Groups and Group-Invariant Butson Hadamard Matrices](https://arxiv.org/abs/1903.07310): general sufficient constructions, including the cases used here; not claimed as new.
- Public [prime-once theorem and Lean report](https://github.com/acprk/butson-hadamard-prime-once), Theorem S′ (consulted 2026-12-25): for finite abelian G, a prime ell exactly once dividing |G| must ramify in the phase field of an existing group-invariant Butson matrix. In particular ell=2 requires 4|h, and odd ell requires ell|h. The repository reports Lean replay, not peer review; we use the published theorem as an external input, rather than claim its proof or formalization here. Its follow-up E1 concerns a restricted order-4p², odd-phase obstruction, not the unrestricted p-divisibility proof below.
- Do Duc (2019), [Necessary Conditions](https://arxiv.org/abs/1903.07334v2), Theorem 3.3: a prime dividing the length and self-conjugate modulo lcm(n,h) must divide h. This supplies the obstruction for pure 5-power phases in BH-034 and also covers some special cases of BH-031–033. We do not assert novelty for the known special cases.
- Lam–Leung (2000), [On vanishing sums of roots of unity](https://arxiv.org/abs/math/9511209), Theorem 3.3 and Corollary 3.4: prime-cycle decomposition when at most two primes divide the phase. Used in BH-034.
- Leung–Chue–Zhao (2025), [On vanishing sums and cyclic Butson matrices](https://doi.org/10.1007/s10623-025-01723-8): full text was not accessible in this review; exact theorem-level overlap remains unverified. The 2026 prime-square classification concerns p², not itself these composite orders. Global priority is not certified.

## Common notation and construction

A phase sequence a on a finite cyclic group is perfect when its periodic autocorrelation at each nonzero shift is zero. Equivalently every Fourier transform value has squared modulus equal to the group order; such a sequence generates a circulant Butson matrix. On C_(p²), write x=t+py (0≤t,y<p) and use a(x)=ζ_p^(ty). For a shift u+pv with u≠0 the sum over y cancels (the carry from t+u only affects a factor independent of y); for u=0 and v≠0 the sum over t cancels. Perfect sequences on C_2, C_3 and C_4 are respectively (1,i), (1,ζ_3,ζ_3) and (1,1,1,-1). Products on coprime cyclic factors are perfect. Thus the sufficient directions for BH-031, BH-032 and the even-phase assertion of BH-033 are known constructions, as is CBH(100,10).

<a name="bh-031-proof"></a>

## BH-031: necessity of p-divisibility

Suppose that p does not divide h. Index the sequence by C_2 × C_(p²), write f_±(x)=a_(0,x) ± a_(1,x), ξ=ζ_(p²), ω=ξ^p and X_±=Σ_x f_±(x)ξ^x. Both X_± times their complex conjugates equal 2p². Put K=Q(ζ_h), which is unramified at p. At each prime P of K over p, extend the valuation to K(ξ), normalizing v(ξ−1)=1, so v(p)=e=p(p−1).

For either sign, at least one of v(X_±),v(conj(X_±)) is ≥e. If F(X)=Σ_(x=0)^(p²−1)c_x X^x with integral coefficients in K has v(F(ξ))≥e, then its reduction modulo P is divisible by (X−1)^e. Indeed, expand about X=1: the first coefficient with nonzero residue at degree <e would contribute a unique term of least valuation, since coefficient valuations in K extend to multiples of e. In characteristic p, (X−1)^e = Σ_(y=0)^(p−1) X^(py). The remaining factor has degree at most p−1. Thus for every t the coefficients c_(t+py) are constant modulo P as y varies. For conj(X_±), reverse the exponents (mod p²); this also preserves constancy on each residue block.

In the residue field, write the pair of phase roots as (a,b). For each t, we know that a+b or a^(-1)+b^(-1) is fixed, and that a−b or a^(-1)−b^(-1) is fixed. Two relations using the same coordinates determine the pair uniquely. In a mixed case, substituting b=C−a into a+b=C and a^(-1)−b^(-1)=D yields D a(C−a)=C−2a. This polynomial is nonzero because p is odd, even when C or D vanishes, and gives at most two possible pairs. The other mixed case follows by inverting a,b. Reduction is injective on the prime-to-p roots of unity, so each original block has at most two distinct ordered pairs.

For each sign separately, write f_±(t+py)=c_t+d_t·1_(S_t)(y), using d_t=0 for a constant block and 1≤|S_t|≤p−1 otherwise. Then X_±=Σ_t ξ^t d_t Σ_(y∈S_t)ω^y. The nonempty proper subset sums are units at p, as their reductions are |S_t|. Let m=min_(t:d_t≠0) v_P(d_t) and m′=min v_P(conj(d_t)), with v_P(p)=1. A nonzero minimum is available for each sign since X_±≠0. After dividing by p^m, the leading reduction is a nonzero polynomial of degree ≤p−1 in ξ. The factors Σω^y differ from their integer residues by multiples of ξ−1 of valuation ≥p; consequently the order of vanishing about ξ=1 is precisely some r∈[0,p−1]. This proves v(X_±)=em+r. The conjugate argument (using ξ^−1 as uniformizer) gives v(conj(X_±))=em′+r′ with 0≤r′≤p−1. The norm equation yields e(m+m′)+r+r′=2e, and 2p−2<e. Hence m+m′=2 and r=r′=0. At every P, every coefficient difference d_t therefore satisfies v_P(d_t·conj(d_t))≥2; globally p² divides that product.

There must be a block with different original pairs (a,b),(c,d), since otherwise the entire sequence is periodic by p in its second coordinate. Apply the last divisibility statement to D_+=(a+b)−(c+d) and D_−=(a−b)−(c−d), including the case D_±=0. Their squared magnitudes sum to 2(|a−c|²+|b−d|²). As p is odd, β=(|a−c|²+|b−d|²)/p² is a nonzero algebraic integer. Every embedding of K maps roots of unity to roots of unity and commutes with conjugation, so every conjugate of β is positive and ≤8/p²<1. Its absolute norm is then strictly between zero and one, impossible for a nonzero algebraic integer. This proves p|h. The prime-once theorem at ell=2 gives 4|h. The construction above proves the converse.

<a name="bh-032-proof"></a>
<a name="bh-033-proof"></a>

## BH-032 and the checked restriction of BH-033: a short-support norm bound

For p≥5, p not dividing m, use K=Q(ζ_m,ω), L=K(ξ), where ω=ζ_p and ξ=ζ_(p²). The integral extension has basis 1,ξ,…,ξ^(p−1), since the cyclotomic integer ring of L is generated by ζ_m and ξ and the extension degree is p. Let X∈O_L satisfy X·conj(X)=k p², with k=3 or 4, and write X=Σ_t b_t ξ^t. The p relative embeddings fix K and map ξ to ω^jξ. All corresponding Fourier values have squared magnitude kp² (cyclotomic automorphisms commute with conjugation); Parseval gives Σ_t β_t=k, where β_t=b_t·conj(b_t)/p². Also, the p-vector (b_tξ^t) has zero periodic autocorrelations at all nonzero shifts.

Set λ=1−ω. We prove λβ_t is integral. At any prime of L above p normalize v(ξ−1)=1. Values of coefficients from K are multiples of p, and v(p)=p(p−1). Expand X in the equivalent K-integral basis (ξ−1)^j (0≤j<p); the possible term valuations have distinct residues modulo p. Therefore if A=v(X), each coefficient in either basis has valuation ≥p floor(A/p) (the basis-change matrix is integral). The same estimate for conj(X) uses 2p(p−1)−A, since p∤k. Summing yields v(b_t conj(b_t))≥2p(p−1)−p. As v(λ)=p, λβ_t is integral at p, and is clearly integral at other primes.

### Elementary trace lower bound (independent analytic replacement for the longer auxiliary-polynomial estimate)

Let x be any totally positive element of K with λx integral, and let T and N denote normalized trace and the degree-root absolute norm. Let τ fix ζ_m and invert ω. It is in the inertia group at every p-adic prime. Write y=τ(x), s=x+y. Since τ(λ)=−ω^(-1)λ and τ acts trivially modulo each prime dividing λ, λs=λx−ωτ(λx) is divisible by λ. Thus s is a totally positive algebraic integer. If x=y, then 2x and λx are integral, with 2 and λ coprime, so x is integral and T(x)≥1 by AM–GM.

Otherwise λx, λy and λ(x−y) are nonzero algebraic integers. Thus their normalized absolute norms give N(x),N(y),N(x−y)≥p^(-1/(p−1)); here N(λ)=p^(1/(p−1)). The elementary pointwise inequality (xy)²|x−y|≤s^5/(25√5) follows by setting d=|x−y|/s and maximizing d(1−d²)²/16 at d=1/√5. Taking norms gives N(s)≥√5·p^(-1/(p−1))≥5^(1/4) for p≥5, since log(p)/(p−1) decreases for p>1. In particular s is not identically 1. For every real z>0 with z≠1,

z − log z − (1/2)log|z−1| ≥ 2 − log 2.

On (0,1) the unique minimum is at 1/2, with value 1/2+(3/2)log 2 >2−log 2. On (1,∞) it is at 2 with value 2−log 2; both functions diverge at their interval endpoints. Applying the inequality to the conjugates of s and using N(s−1)≥1 yields T(s)≥2−log 2+(1/4)log 5>1.6. Since T(x)=T(s)/2, every nonzero β_t has T(β_t)>0.8, including the case x=y. This proves that the support has size at most 3 for k=3 and at most 4 for k=4. No numerical critical-point certificate is needed for this weaker, sufficient bound.

### Short supports with zero autocorrelations

A support with a nonzero directed difference represented exactly once cannot have zero autocorrelation at that shift. Two points have such a difference for odd p; three points also do for p≥5: either all differences are unique or a repetition creates a three-term progression, whose endpoint difference is unique. Four points have a unique directed difference for p≥11: if they contain a three-term progression, normalize to {0,1,2,b}; if the difference 2 is not unique then b∈{−2,−1,3,4}, each giving a unique maximal-span difference (p≥11 prevents modular ambiguity). If they do not contain a progression, a repeated difference with disjoint endpoints makes a parallelogram, centerable as {±u,±v}. If 2u is not unique then v=±3u, and if 2v is not unique then u=±3v. Both conditions would imply p divides 8 or 10, impossible. If there is no repeated difference, there is nothing to exclude.

For p=7 there are exactly 14 four-point sets without a unique difference, all affine images of {0,1,2,4}. This tiny enumeration is reproducible with the code below. Affine reindexing preserves perfect autocorrelation. Each nonzero term's phase factor ξ^t is multiplied by an element of K under the reindexing, up to a common power of ξ, using that ξ^p∈K. The autocorrelation cancellations at shifts 1,2,3 for this support imply all four term magnitudes agree: comparing magnitudes of the two summands at each shift successively gives |A_0|=|A_2|=|A_4|=|A_1|. Divide by A_0 and let A_1/A_0=r, so |r|=1; cancellations at shifts 1 and 2 force the entries to be 1,r,−r²,−r⁴ in that order. The shift-3 equation gives −r³−r^(-4)=0, so r^7=−1. Every fourteenth root of unity lies in K; yet r lies in ξ^u K for some u not divisible by 7, impossible because [L:K]=7. This excludes the four-point support. The p=5 four-term case is not needed for k=3 and is left out of the k=4 statement.

Finite check (Python, standard library; verifies the p=7 exceptional-support assertion):

~~~python
from itertools import combinations
from collections import Counter
exceptional = {S for S in combinations(range(7), 4)
               if 1 not in Counter((a-b)%7 for a in S for b in S if a!=b).values()}
orbit = {tuple(sorted((a*x+b)%7 for x in (0,1,2,4)))
         for a in range(1,7) for b in range(7)}
assert len(exceptional) == len(orbit) == 14 and exceptional == orbit
~~~

Consequently X=ξ^tY with Y∈K, for k=3 at p≥5 and for k=4 at p≥7.

### Applying the descent to a phase sequence

If p∤h and a perfect sequence exists on C_k×C_(p²), write it as a_(j,x) with 0≤j<k and 0≤x<p². Put m=lcm(k,h), so p∤m. For each s∈C_k put f_s(x)=Σ_j ζ_k^(sj)a_(j,x). Its Fourier value X_s at ξ has X_s·conj(X_s)=kp². The preceding descent says the expansion in the K-basis 1,ξ,…,ξ^(p−1) has just one nonzero coefficient. The coefficient of ξ^t is Σ_y f_s(t+py)ω^y. For every other t this sum is zero, and f_s(t+py) is independent of y: the minimal polynomial of ω over Q(ζ_m) is 1+X+⋯+X^(p−1), since p∤m. Each s thus allows at most one nonconstant t-block. By inverse discrete Fourier transform on C_k, at most k blocks of the original sequence are nonconstant in y across its k physical coordinates.

However summing its autocorrelations at shifts (0,pv) over v∈C_p gives the exact energy identity Σ_(t,j)|Σ_y a_(j,t+py)|²=kp². A t-block constant in y for each j contributes kp² by itself. At most one such block can occur. Thus p≤k+1, contradicting p≥5 for k=3 and p≥7 for k=4. This proves p|h in both specified ranges. At k=3 the prime-once obstruction at ell=3 gives 3|h. The product constructions finish BH-032 and the even-phase portion of BH-033.

<a name="bh-034-proof"></a>

## BH-034: direct public-theory deduction

Suppose c=0. Every nonzero periodic autocorrelation of a hypothesized length-100 sequence is a positive sum of 100 roots from μ_(5^a q^b), equal to zero. Lam–Leung's two-prime decomposition expresses it as rotated five-cycles and q-cycles. If the numbers of cycles are U,V, respectively, then 5U+qV=100. Reduction modulo 5 gives V≡0 mod 5; if V>0 then qV≥5q>100, a contradiction. Hence every vanishing autocorrelation decomposes exclusively into five-cycles. Project phase roots multiplicatively to their μ_(5^a) factor, dropping the μ_(q^b) factor. This preserves the five-cycles, and gives a perfect length-100 sequence of pure 5-power phase. But 2 divides the length and is self-conjugate modulo lcm(100,5^a), since 2 generates the unit group modulo every power of 5 (the 2-primary part is ignored in self-conjugacy). Do Duc's Theorem 3.3 requires 2 to divide the phase, contradiction. If c≥1, CBH(100,10) from the common construction embeds in the required phase group. This establishes the claimed range with no additional analytical hypothesis.

## Review and citation scope

These proof notes supplement the public research register. The original phase and order constraints are retained, with a narrower checked p-range for BH-033. The simple trace argument above establishes the weaker bound needed for the new proof without relying on the four-point p=5 or valuation-transfer calculations in the private drafts. No full manuscript, previously archived code or external proof has been redistributed. No new DOI. Code excerpt MIT; original proof notes CC BY 4.0; external source rights retained. ChatGPT assisted with organizing research records, developing and checking mathematical arguments, verification programs, literature searches, and archive preparation. ChatGPT is not an author.

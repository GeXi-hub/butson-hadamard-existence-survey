# Incremental research register — 24 December 2026

Maintainer: **gexi** · [ORCID](https://orcid.org/0009-0009-3316-5622)

This is a **living result index**, not a replacement for the immutable v0.1.3 archive, its proof files or its DOI. It records five additional research statements from the reviewed existence/nonexistence manuscript and clarifies the index-12 provenance in the revised V6 manuscript. The full submitted manuscripts, TeX sources, matrix files, and certificate bundle are not uploaded in this increment. The numerical verification results below were replayed privately against the matching supplementary data on 24 December 2026; the finite data are not independently downloadable here.

## Revised provenance, no duplicate theorem count

The general characteristic and threshold results in V6 (index 12, 16, 32, 64, asymptotic sufficient bound and the restricted Walsh–Weil model) are already in the initial archive. In particular, BH-002's independent index-12 field set is **{11,17,19,23,25,29,31,37,41,43,49}**. The case q=27 follows by projecting Dawson's GH(324;EA(81)) onto EA(27); the historical independently regenerated certificate is preserved, but this is not a first-existence claim. BH-008/BH-009 remain unchanged as mixed literature-and-construction statements. M-001–004 apply only to the specified model, not global nonexistence.

## BH-011 — uniform index-20 existence threshold

For every odd prime power q=p^e ≥ 31,
**GH(20q;EA(q)) and BH(20q,p) exist.**

This improves the sufficient range in BH-010: it removes the congruence condition and lowers the uniform sufficient threshold, without asserting optimality or a wholly original infinite range. The characteristic-five subfamily is already implied by Dawson's index-four construction and a group quotient. Larger fields overlap the asymptotic theorem and Paley section literature.

Proof structure: pair the row and column supports of a real weighing matrix T of order 20 and weight 5 so that each paired 2-by-2 block contains exactly one nonzero. For a four-tuple P=(a0,a1,e0,e1), define d=a1−a0 and rho=e0e1 chi(d). Require opposite rho on paired supports and chi(bs−ar)=Tuv er fs at nonzero positions. Quadratic Gauss-sum kernels then produce a normalized unitary product with a common Gauss factor and field-valued exponents independent of the nontrivial additive character. Fourier inversion gives balanced row differences. The reviewed large-field argument uses a sign-conditioned column pairing; for q≥150000, its branch failure bound is less than 47/1000, so the union bound for twenty branches is less than one. The remaining fields are certified by the finite constructions described in the manuscript.

Private replay: **13,936 certificates** for odd prime powers 59≤q<150000 checked; q=31,37,41,43,47,49,53 explicitly reconstructed with **2,652,790 row pairs** checked in exact field arithmetic. These are evidence checks, not independent novelty counts.

## BH-012 — a 58-order ten-phase construction

**BH(58,10) exists.** On Z_29 use the symmetric partition of nonzero residues
S1=±{1,3,8,11}, S3=±{2,14}, S5=±{4,10}, S7=±{5,6}, S9=±{7,9,12,13}.
Set a(0)=0 and a(x)=r on Sr. Let A and B be circulant matrices with entries ζ^a(j−i) and ζ^(3a(j−i)), ζ a primitive tenth root. The block matrix [A B; −B* A*] is Hadamard: circulants commute with their adjoints, and for t≠0 the partition has total within-class correlation 5+2·1_S5(t), which makes the sum of the two autocorrelations vanish. The exact replay checked all 1,653 distinct row pairs and all 1,653 column pairs. No directly matching parameter was located in the bounded literature check; this does not establish priority.

## BH-013 — unrestricted two-prime-phase obstruction

Let p>q≥5 be primes, 1≤s<p and n=p+sq. If
**p > (s²+1)(q−1)/2 − 2s, then BH(n,pq) does not exist.**

In particular, no BH(p+q,pq) exists for distinct primes p,q≥5. This is for unrestricted Butson matrices, not only circulant ones. The p,q≥5 portion of the earlier arXiv:1311.5390v2 Question 1.4 is addressed; the broader question (including smaller primes) is not claimed solved.

Proof: the two-prime cyclotomic vanishing-sum decomposition forces exactly one p-cycle and s q-cycles in each row or column quotient. Normalize the q-phase exponent sums of all rows and columns to zero; their common residue is zero since n≡p≠0 mod q. Projecting to q-th roots gives A A*=A* A=sqI+pJ. Consequently A commutes with J and every row and column has the same q-phase multiplicity vector (a_i), whose cyclic correlations satisfy
C0=n²−s(q−1)(n−1), Ct=s(n−1) for t≠0.
Rotate so a0=n−k is largest, and set m=s(q−1)/2. The sum of squares implies m+1≤k≤2m−1 and k(n−k)≤m(n−1). Pairing t with −t shows some pair has a_t+a_−t≥s+1, hence k≥(n+s)/(s+1). If n>(s+1)²m/s−s, then k<n/2, so monotonicity gives k(n−k)≥s(n+s)(n−1)/(s+1)²; this contradicts k(n−k)≤m(n−1). The stated strict inequality is equivalent to n>(s+1)²m/s−s.

## BH-014 — projected determinant obstruction

Under the hypotheses of BH-013's projection lemma (distinct primes p>q≥5 and 1≤s<p), let n=p+sq be even. If some prime ℓ≠q has odd ℓ-adic valuation of s and −1 belongs to the multiplicative subgroup generated by ℓ modulo q, then BH(n,pq) does not exist.

Indeed, write α for the common row sum of A and β=det(A)/α in Q(ζ_q). Its norm β·conj(β)=(sq)^(n−1) follows from the Gram equation. The decomposition group of each prime above ℓ contains conjugation, so its valuation on the left is even, while the right has odd valuation. This is an application of a classical valuation method, not a claim to have invented it.

## BH-015 — finite q=5 screen

For p>5 prime, 1≤s<p, n=p+5s<500, there are 3,876 pairs. Two independently implemented complete enumeration procedures for the five-phase multiplicity correlation equations agreed on 84 possible profiles at the parameter level (3,792 exclusions). The projected determinant excluded another 23 and the classical ordinary determinant another six. Hence at least **3,821 parameters are impossible**, and 55 passed the necessary tests without being decided. This is not a count of independent new discoveries: 388 of the exclusions also follow from the ordinary classical determinant obstruction.

For 1≤s≤15 the only five survivors in this screen are BH(37,35), BH(77,85), BH(78,115), BH(116,355) and BH(153,415). They are *not* existence certificates and not claims of global openness.

[Machine-readable result statements](DEC24_RESULTS.csv) · [All finite screen statuses](DEC24_FINITE_SCREEN.csv).

## Literature comparison

- Dawson, 1985: [index-four construction](https://doi.org/10.1016/0378-3758(85)90030-8); de Launey–Dawson, 1994: [asymptotic existence](https://doi.org/10.1016/0097-3165(94)90043-4).
- Kolpakov, 2026: [Paley sections](https://hexagonmath.org/2612.01003v1); [index eight](https://hexagonmath.org/2612.01002v1).
- Hiranandani and Schlenker, [arXiv:1311.5390](https://arxiv.org/abs/1311.5390), on circulant nonexistence; the [2014 four-author v2](https://arxiv.org/pdf/1311.5390v2#page=3) contains the question about general matrices.
- Lam–Leung, [arXiv:math/9511209](https://arxiv.org/abs/math/9511209), vanishing sums; Bruzda et al., [arXiv:2611.24322](https://arxiv.org/abs/2611.24322), related three-phase projections; Czifra et al., [arXiv:2511.11230](https://arxiv.org/abs/2511.11230), positive-definite-function criterion and two-circulant constructions. The latter gives BH(34,10), not BH(58,10).
- The indexed coverage audit did not locate an identical unrestricted BH-013 bound or the full BH-011 threshold. Other implicit prior coverage is possible. No claim of exhaustive worldwide priority or external journal review is made.

**Citation:** cite this dated GitHub increment for the five statements; the preceding v0.1.3 DOI 10.5281/zenodo.25599331 only identifies the frozen earlier research version.

ChatGPT assisted with organizing research records, developing and checking mathematical arguments, developing and running verification programs, literature searches, and archive preparation. ChatGPT is not an author.

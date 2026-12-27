# Incremental research register — 25 December 2026

Maintainer: gexi · [ORCID](https://orcid.org/0009-0009-3316-5622).

This living index adds 13 result groups, including nine main existence/nonexistence or necessary-bound statements and four conditional structural statements. It supplements BH-001–015 and leaves the v0.1.3 archive, DOI, existing proofs and matrix files intact. Results are research candidates, not peer-reviewed priority claims. The 28-index exception list has **16** entries; the 36-index list has three.

## Statements

| ID | Category | Conditions | Conclusion | Scope |
|---|---|---|---|---|
| BH-016 | existence | q=p^e odd; q≥631 or q in {383, 431, 443, 463, 467, 487, 491, 499, 523, 547, 563, 571, 587, 599, 607, 619} | GH(28q; EA(q)) and BH(28q,p) | Effective threshold and 16 finite exceptions; qualitative asymptotic existence known. |
| BH-017 | existence | q=p^e odd; q≥9967 or q in {9871, 9907, 9923} | GH(36q; EA(q)) and BH(36q,p) | Effective threshold and three finite exceptions; qualitative asymptotic existence known. |
| BH-018 | existence | h≥36, real Hadamard of order h exists; q=p^e odd; q≥(8/3)√h · 2^(h/2−1) | GH(hq; EA(q)) and BH(hq,p) | Quantitative sufficient bound; not a new qualitative asymptotic theorem or optimum. |
| BH-019 | necessary-bound | p>q≥5 primes; a,b,s≥1 | If BH(p+sq,p^a q^b) exists, q<3s²+5s+6 and p<2s³+10s²+8s+1; if q≥4s+10 then p<2(3s²+3s+1). | Fixed-s finite-exception theorem, not a complete classification. |
| BH-020 | nonexistence | p>q≥5 primes; a,b≥1; 1≤s≤3 | BH(p+sq,p^a q^b) does not exist. | Strengthens BH-013; old s=a=b=1 case not counted again. |
| BH-021 | nonexistence | p>q≥5 primes; a≥1; s=4 or 5 | BH(p+sq,p^a q) does not exist. | Only first power of q; unrestricted b≥2 not claimed. Includes 32 and 68 corollaries. |
| BH-022 | nonexistence | p>7 prime; s=7 or 8 | BH(p+7s,7p) does not exist. | First powers only; other prior determinant cases not duplicated. |
| BH-023 | nonexistence | a,b≥1 | BH(27,7^a 5^b) does not exist. | Independent 27-order proof; not contingent on unresolved general high-phase descent. |
| BH-024 | nonexistence | a,b≥1 | BH(36,11^a 5^b) does not exist. | Independent 36-order proof. |
| BH-025 | structural | BH(32,7^a 5^b) exists, a,b≥1 | There exists BH(32,7^a′ 5^b′) with 1≤a′≤a, 2≤b′≤b, 7^(a′−1)5^(b′−1)≤2^25. | 49 exponent pairs; nine coordinatewise maxima. Not proof of nonexistence. |
| BH-026 | structural | For fixed a choose minimal b for a hypothetical BH(32,7^a 5^b); normalized 5-part residue Y | 3≤rank_F5(Y)≤15; at least four distinct rows and columns. | Minimal-b restriction only. |
| BH-027 | structural | Under BH-026 with rank_F5(Y)=3 | At least six distinct row types or at least six distinct column types. | Does not exclude rank three altogether. |
| BH-028 | structural | Hypothetical BH(32,7^a 5^b); reduce to characteristic 2, X and entrywise inverse T | XT^T=TX^T=0; ranks each 3–29, sum≤32; every three distinct rows or columns independent in both. | Does not imply self-orthogonality of X alone or global nonexistence. |


The special cases BH(32,7^a·5) and BH(68,13^a·11) follow from BH-021 and are not independent results. The general BH(32,7^a 5^b) problem remains unresolved for b≥2. The unrestricted high-q-power s=4,5 families are not classified here. For BH-025 the maximal exponent pairs are (1,11), (2,10), (3,9), (4,8), (5,6), (6,5), (7,4), (8,3), (9,2). Their enumeration does not rule them out.

## Mathematical evidence and finite rechecks

See [proof and verification notes](DEC25_PROOF_NOTES.md) and [machine-readable result register](DEC25_RESULTS.csv). The notes distinguish analytic steps, bounded computational checks, and the conclusions they support. The private source manuscript fragments, large field witness tables, and full matrix files are not uploaded in this increment. Public summaries are not a replacement for the complete original proofs.

## Literature and attribution

The qualitative asymptotic GH theorem predates this work: [de Launey and Dawson (1994)](https://doi.org/10.1016/0097-3165(94)90043-4). Compare [Kolpakov's Paley sections](https://hexagonmath.org/2612.01003v1) and [index-eight constructions](https://hexagonmath.org/2612.01002v1). The contributions claimed for BH-016–018 are the specific effective bounds/finite witnesses, not every parameter in the resulting families.

For the obstruction method see [Lam and Leung](https://arxiv.org/abs/math/9511209), [Czifra et al.](https://arxiv.org/abs/2511.11230), and [Bruzda et al.](https://arxiv.org/abs/2611.24322). Related prior results may cover particular parameters, and the checked sources do not establish worldwide novelty. The older BH-013–015 remain available with their original scope.

ChatGPT assisted with organizing research records, developing and checking mathematical arguments, developing and running verification programs, literature searches, and archive preparation. ChatGPT is not an author.

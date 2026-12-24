# Earlier restricted construction results (BHR-001–007)

The following modules recover the actual statements and mathematical arguments, not complete manuscripts. All nonexistence statements constrain particular models. The three general orders BH(60,5), BH(84,7), BH(156,13) are NOT excluded by these results.

| ID | Result, under the stated hypotheses | Proof |
|---|---|---|
| BHR-001 | For p=5,7,13 no normalized group-developed core of order 12p−1; arbitrary finite group allowed. | group-and-quadratic.tex, Theorem 1 |
| BHR-002 | No whole group-developed BH(12p,p) for p=5,7 (any group); p=13 when the group admits a quotient of order 13. | same, Theorem 2 |
| BHR-003 | General quotient obstruction for order mp, p odd prime, m positive even <p+1, some power of 2 congruent to −1 mod p, quotient of order p. | same, note |
| BHR-004 | In quadratic p(p−1) block model: all B nonzero; character sign matrix real Hadamard; normalized A,C,D,F permutations and discriminant sign; no difference-only quadratic blocks. | same, Theorem 3 and Corollary 4 |
| BHR-005 | For p=1 mod 4, nonzero B and nonrepetition of A,C, signed SL(2,p) group-algebra criterion is necessary and sufficient for homogeneous quadratic model. | SL2-generation.tex, Lemma 2 |
| BHR-006 | For p=13 any 11×11 block subarray generates SL(2,13) after normalization; general p ≡ 1 mod 4, p−1 nonsquare, p not in {29,41,89}: any (p−2)×(p−2) subarray. | SL2-generation.tex, Theorems 1,5 |
| BHR-007 | For p=13 projective paired block rows/columns form matching of at most 4 edges; at least 8 distinct normalized sequences. | projective-pairing.tex, Theorem 1 |

Source-era proof modules have been restored. The p=13 normalized core counting argument had an unnecessarily strong parity assertion; the corrected argument only needs m_a≤2, since m_a=3 implies l_a=0, incompatible with l_a−m_a even. The numerical checks in verification/quadratic-blocks check auxiliary finite tables, not enumeration of every BH matrix. The group-invariant theorem on GitHub in audit/coverage-2026-12-24.md subsumes the abelian whole-group p=5,7,13 cases as a deduction, but not the general nonabelian or normalized-core statement. Claims are kept as source-era restricted results and not new-priority assertions. Verify mathematical proofs with coauthors before release.

TeX macros: F=mathbb F, BH=operatorname BH, SL=SL_2, PSL=PSL_2, PP=mathbb P, tr=transpose, fg=projective image, om=infinity, cX=chi, sect=section heading, pf=proof, ed=end proof.

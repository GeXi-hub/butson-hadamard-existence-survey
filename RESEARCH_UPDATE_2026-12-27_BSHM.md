# Balanced splittable Hadamard matrices — 27 December 2026 research increment

This living increment registers eight **grouped structural statements** (BSHM-001–008) with four standalone English proof modules and reproducible finite certificates. It neither changes the 7,440 ordinary BH/GH parameter records nor asserts eight independent novelty claims. No full manuscript is published. Previous Zenodo V0.1.4 (26 December, DOI 10.5281/zenodo.25660424) remains intact and does not contain this increment.

**The unrestricted existence of BSHM(144,66,6,−6) remains open.** The term BSHM(n,l,a,b) refers to a real Hadamard matrix H of order n with l selected rows whose different columns have inner products in {a,b}.

| ID | Result and exact scope | Proof |
|---|---|---|
| BSHM-001 | Three sufficient nonexistence criteria for the all-rank-one q×q block model, q=4m odd m>1; every odd 3≤m<105 excluded within model | [Analytic proof](BSHM_rank_one.md) |
| BSHM-002 | Three necessary alternatives (common line sum q,0,2) for the two-OA switching completion model | [Proof](BSHM_OA_completion.md) |
| BSHM-003 | Seven fixed six-class OAs produce 66×144 sign blocks with at most 53,39,49,39,70,39,70 additional mutually orthogonal rows. None fully completable. | [Full enumeration and proof](BSHM_OA_completion.md#seven-fixed-partial-matrices-bshm-003) |
| BSHM-004 | Four shared equivalence-class restrictions; exact five-isolate constraints, lower bounds for group pairs, and conditional special-pair exclusions | [Proof with integer certificates](BSHM_common_classes.md) |
| BSHM-005 | Partial 66-row sign-block constraints: disallow (t,f)=(4,9),(5,5),(7,3), and force a parity pattern for the eight-group case | [Proof](BSHM_common_classes.md#bshm-005-partial-block-constraints-before-completion) |
| BSHM-006 | Mod-3 Bessel bound; 3,060 fixed pairwise nonisomorphic Cayley graphs excluded from full completion (≤45 and ≤54 sign rows in the relevant spaces) | [Proof and verified input definition](BSHM_SRG.md#bshm-006-a-mod-3-obstruction-and-3060-fixed-cayley-graphs) |
| BSHM-007 | For known halved Leonard graphs, B lacks a rational orthonormal positive-space basis and sign bases in both spaces; graph A has an explicit 66-row positive sign basis | [Proof and reconstruction](BSHM_SRG.md#bshm-007-two-known-halved-leonard-graphs) |
| BSHM-008 | For A with a specified complete independent-set partition basis, maximum 38 negative-space signs is attained; a 105×144 partial Hadamard matrix is noncompletable. Additional conditional 58/22 bounds. | [Proof and exact lattice/clique certificate](BSHM_SRG.md#bshm-008-conditioned-maximum-38-and-a-noncompletable-105144-witness) |

## Downloads and reproduction

- [105×144 sign matrix CSV](BSHM144_partial105.csv)
- [All four proof modules, exact verification programs, fixed inputs and logs](DEC27_BSHM_Verification.zip)
- [Machine-readable result register](BSHM_RESULTS.csv)
- [Live atlas BSHM section](https://gexi-hub.github.io/hadamard-existence-atlas/bshm.html)

The fixed R3 source certificates had 178 verified SHA-256 entries. A fresh replay of the four exact suites (OA, local, four, SRG) verifies the finite claims; the public archive excludes all manuscript revisions and the unrelated published 43-graph profile transcription. The stand-alone pure-integer checker verifies every row pair (5,460 distinct pairs) of the 105×144 witness and the 66-row block's column Gram. See the archive README and its SHA256SUMS. Code MIT; original proofs/data CC BY 4.0; third-party rights retained.

## Coverage and open cases

- The BSHM open family and general equivalences are known: [Kharaghani–Suda 2019](https://arxiv.org/abs/1806.00165), [Jedwab–Li–Simon 2023, section 7(iii)](https://doi.org/10.37236/11586).
- The known real flat ETF existence ([Fickus et al.](https://arxiv.org/abs/1703.05353)) does not imply a sign-orthogonal complement; the two halved Leonard graphs ([Brouwer 1994](https://doi.org/10.1016/0012-365X(94)90250-X)) are known.
- The OA input is the known McKay MOLS in SageMath, and the seven-row completion theorem is [Verheiden 1978](https://doi.org/10.7907/N7SA-NA13). Neither is new. Kharaghani's [2023 talk](https://riccota2023.math.uniri.hr/wp-content/uploads/2023/07/Kharaghani.pdf) asks a related single-row extension problem; the fixed 78-row stack here is proved not fully completable, but its single-row extension is not decided. The exact OA in that talk is not assumed identical.
- [Vučičić 2019](https://doi.org/10.21857/ypn4oc88w9) reports 43 Cayley graphs; complete original adjacency data were not available and the 3,060 here are a separately verified sample, not a claim to include or classify all 43.
- The unrestricted existence question, the unrestricted negative-space sign-basis problem for A and the two-known-special-pair boundary in BSHM-004 remain unresolved here. A focused literature search did not establish direct coverage of the newly scoped bounds, but it is not exhaustive and does not prove worldwide priority.

ChatGPT assisted with organizing research records, developing and checking mathematical arguments, developing and running verification programs, literature searches, and archive preparation. ChatGPT is not an author.

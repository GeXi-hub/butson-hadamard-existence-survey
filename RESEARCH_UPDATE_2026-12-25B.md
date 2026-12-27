# Generalized Hadamard matrices — V7 proof and effective-bound supplement

25 December 2026. Living research update; frozen V0.1.3 and its DOI remain unchanged. These two groups supplement the earlier BH-016–028 increment. No complete submission manuscript is published.

## BH-029 — Explicit sufficient bounds for index 16h

Let $h\ge8$ be an order admitting a real Hadamard matrix; let $q=p^e$ be an odd prime power. If
$$q\ge 3h\,2^{4h-1}+4h,$$
then $GH(16hq;EA(q))$ exists and hence $BH(16hq,p)$ exists. For $h\ge64$, the same proof method improves its sufficient condition to
$$q\ge (h+8\sqrt h)2^{4h-1}+4h.$$

These are sufficient bounds, not necessary conditions and not the first qualitative asymptotic existence theorem. Compare the earlier BH-006/007 effective asymptotic results and BH-018. The new explicit proof is useful especially at the smaller admissible orders $h=8,12$; it is not claimed uniformly stronger than BH-006 (at $h\ge16$ its $r=3$ specialization already gives a lower threshold than these formulas). No global priority is claimed.

## BH-030 — Analytic certificate-range improvement

For odd prime powers $q$:

| Index | Condition | Sufficient analytic threshold |
|---:|:---|---:|
| 32 | $q\equiv3\pmod4$ | 688 |
| 32 | $q\equiv1\pmod4$ | 2,900 |
| 64 | $q\equiv1\pmod4$ | 550,000 |

The original unified bounds $q\ge71$ (index 32) and $q\ge271$ (index 64) are already proved using finite certificates, so this is a proof improvement, **not a new existence range**. Required finite witness domains decrease from 1,591 to 272 and 47,715 to 27,476, respectively. The $q\equiv3\pmod4$ index-64 analytic threshold remains 98,500.

[Standalone proof](DEC25B_PROOF_NOTES.md) · [Machine-readable register](DEC25B_RESULTS.csv) · [Exact verifier](verify_dec25b.py) · [Fresh replay](DEC25B_RECHECK.log).

The verifier rechecks the exact rational endpoint inequalities, the finite-domain list coverage, and the two explicit 32-index witnesses. The already public GH32 and GH64 point files are byte-for-byte identical to those in the V7 verification archive, so no duplicate certificate data is uploaded. The earlier full geometric-certificate logs are retained in the original archive; this replay is not claimed to repeat every old finite witness test.

## Attribution

The proof uses the existing Walsh–Weil construction and projective character estimates, and refines finite-domain estimates via second moments and Parseval. Qualitative asymptotic existence is known from de Launey and Dawson (1994); Kolpakov's related constructions and bounds are linked in [the existing bibliography](literature/README.md). The source manuscript's targeted literature review did not identify the same two proof improvements; uninspected sources and indirect implications remain possible. Original proof and data CC BY 4.0, original code MIT. ChatGPT assisted with organizing research records, developing and checking mathematical arguments, developing and running verification programs, literature searches, and archive preparation; it is not an author.

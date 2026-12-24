# Current packaging verification (2026-12-24)

Passed: all 18 finite GH construction records (row-pair balance); all 13 exceptional field certificates and exact threshold inequalities; 1589 GH32 point-set records; 47709 GH64 point-set records; six extra GH64 cases. Current output: current-verification.log and gh64-current.log.

These computations verify the finite-field conditions used by the proof, including translation-normalized row differences where applicable. For general infinite families the proofs are necessary; finite checks do not alone establish asymptotic statements. Source-era V5 logs are distinguished from the current run. The current packaging did not redo a complete literature search or independently derive every theorem.

An optional current Walsh-model C++ rerun completed q=49,53,59,61 with expected results, but was stopped before q=67 due to runtime. Its partial output is explicitly labelled. The original V5 source-era log contains all five field exclusions; current packaging does not assert a new complete rerun of that model-specific result.

## v0.1.1 follow-up
Reproduced the two expanded GH32 matrices at q=71 and 89, checking 2,579,856 and 4,054,128 distinct row pairs respectively. Auxiliary BH156 SL2 and pairing-table checks passed. The QMOA7 v8 original certificate manifest was checked byte for byte; its full heavy run was not repeated. See gh32-expanded-current.log and recovered-verification.log. The new dated coverage review supersedes the earlier coverage caveat, but remains bounded.

## v0.1.3 fresh pre-release reruns
All routine commands, both BH27 scripts and both independent one-sided computations, the complete optional QMOA7 finite run, and the Python Walsh32 model check (including q=67) passed. See final-run/. This supersedes the earlier partial-run caveats for those calculations; it does not constitute an independent proof of every analytic reduction.

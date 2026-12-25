"""Increment audit: preserve all 41 previous exact exclusions; 9 new, 14 residual. Provenance reclassified for CBH(99,11).
Uses the prior public 64-point snapshot and criterion tests; no global priority claim.
"""
from verify_cbh_dec25d_coverage import ROWS,old,length_feasible,classify,solved
from pathlib import Path
import csv
p=Path(__file__).parent/'DEC25E_CBH_POINTS.csv'
new=[(int(r['n']),int(r['h']),r['rule']) for r in csv.DictReader(p.open())]
full={(n,h) for n,hs in ROWS.items() for h in hs}
existing={(n,h) for n,h,r in solved}
assert len(existing)==41
assert len(new)==len({(n,h) for n,h,r in new})==9
for n,h,r in new:
 assert (n,h) in full and (n,h) not in existing and not old(n,h) and length_feasible(n,h)
 print(f'CBH({n},{h}): {r}, no direct E1/prime-once/Do Duc 3.3 or length overlap')
all_solved=existing|{(n,h) for n,h,r in new}
residual=sorted(full-all_solved)
assert len(all_solved)==50 and len(residual)==14
assert all((36,h) in all_solved for h in ROWS[36])
prior=[(n,h) for n,h in residual if old(n,h) or not length_feasible(n,h)]
assert prior==[(90,70)] and 90%2==0 and 90%4!=0 and 70%4!=0
# Theorem C(i) and its explicit corollary: n=11*3**2, h=11.
prior_overlap={(99,11)}
assert prior_overlap <= all_solved
research_candidates=all_solved-prior_overlap
prior_all=sorted(set(prior)|prior_overlap)
assert len(research_candidates)==49 and len(prior_all)==2
undetermined=[x for x in residual if x not in prior]
assert len(undetermined)==13
print('49 research candidates + 2 publicly covered exclusions + 13 unclassified = 64.')
print('Public covered:',prior_all)
print('Residual:',undetermined)

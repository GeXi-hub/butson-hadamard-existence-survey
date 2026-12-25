"""Increment audit: preserve all 41 previous exact exclusions; 9 new, 14 residual.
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
print('50 unique exclusions / 64; 14 unclassified relative to this register, not global open cases.')
print('Residual:',residual)

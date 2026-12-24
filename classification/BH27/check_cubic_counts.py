"""Independent exact evaluation of the BHC-006 Burnside formula from README.md §6."""
for p, expected in [(3,3),(5,124300),(7,37251906368255551301)]:
    m0=p-1
    total=sum(p**sum((u*m+v*n)%m0==0 for m in range(2,p) for n in range(2,p)) for u in range(m0) for v in range(m0))
    n,rem=divmod(total,m0*m0)
    assert rem==0 and n==expected
    print(p,n,"PASS")

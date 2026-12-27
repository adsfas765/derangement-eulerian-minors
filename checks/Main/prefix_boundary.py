"""A full deletion of the first segment creates the empty-permutation row.
A full deletion of any other segment duplicates a prefix. Test both cases
using the exact permutation expansion of Main/marking.py.
"""
from itertools import combinations
from pathlib import Path
import runpy
assert __debug__
m = runpy.run_path(str(Path(__file__).resolve().with_name('marking.py')))
det = m['det']
assert det((1,),(0,),1) == {0:1}
first, nonzero, interior, empty = 0, 0, 0, 0
for h in range(1,m['H']+1):
    for I in combinations(range(m['N']+1),h):
        for L in range(1<<I[-1]):
            whole_first = (1<<I[0])-1
            has_first = (L & whole_first)==whole_first
            has_interior = any((L & ((1<<b)-(1<<a)))==((1<<b)-(1<<a))
                               for a,b in zip(I, I[1:]))
            if not (has_first or has_interior): continue
            for J in combinations(range(m['N']),h):
                p = det(I,J,L)
                if has_interior:
                    interior+=1
                    assert p=={}
                if has_first:
                    # Include the already empty prefix as a separate count.
                    if I[0]==0: empty+=1
                    else:
                        first+=1
                        nonzero+=int(bool(p))
                    rhs = det(I[1:],J[1:],L) if J[0]==0 else {}
                    assert p==rhs,(I,J,L,p,rhs)
print('n_1=1, J=(0,), deleting position 1 gives determinant 1')
print('first positive-length segment deleted:',first,'of which nonzero:',nonzero)
print('already empty first segment:',empty)
print('some segment a>=2 deleted, all zero:',interior)
print('PASS first row expansion and repeated-row checks (counts can overlap)')

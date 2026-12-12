"""Repeat the fixed-minus-coordinate audit entirely inside posterior support."""
from itertools import product
from check_branches import conditional_program, direct
import json
fibers=atoms=0
for p,q in ((3,5),(5,7),(7,5)):
    squares=sorted({x*x%p for x in range(p)})
    for h in (1,2):
        for vals in product(squares,repeat=h):
            values=tuple(next(t for t in range(x,p*q,p) if t%q==(j+2)**2%q) for j,x in enumerate(vals))
            d=direct(values,p,q)
            assert conditional_program(values,p,q)==d
            fibers+=1
            atoms+=len(d)
print(json.dumps(dict(support_valid_fibers=fibers,conditional_atoms=atoms),indent=2))

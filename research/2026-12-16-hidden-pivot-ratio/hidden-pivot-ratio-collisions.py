"""Exact ratio-collision probability for two independent uniform three-subsets."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb
from pathlib import Path
import json


def folded(n,a):
    a%=n
    return min(a,n-a)


def census(n,brute=False):
    """n is the order of the cyclic multiplicative group."""
    tally=Counter()
    triples=[]
    for a,b in combinations(range(1,n),2):
        classes=tuple(sorted({folded(n,a),folded(n,b),folded(n,b-a)}))
        for size in range(1,len(classes)+1):
            tally.update(combinations(classes,size))
        if brute:
            triples.append(set(classes))
    count=sum((1 if len(k)%2 else -1)*v*v for k,v in tally.items())
    total=comb(n-1,2)**2
    if brute:
        assert count==sum(bool(a & b) for a in triples for b in triples)
    rate=Fraction(count,total)
    return dict(ell=n+1,pairs=total,collision_pairs=count,rate=str(rate),probability=float(rate),
                ell_times_probability=float((n+1)*rate),union_bound=str(min(Fraction(1),Fraction(18,n-1))))


if __name__=='__main__':
    result=[census(p-1,p<=19) for p in (7,11,13,17,19,67,127,257,509,1009)]
    Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=1)+'\n')
    print([(v['ell'],round(v['probability'],8),round(v['ell_times_probability'],6)) for v in result])

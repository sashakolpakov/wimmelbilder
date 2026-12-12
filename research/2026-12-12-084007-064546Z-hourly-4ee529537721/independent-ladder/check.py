from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import gcd
import json

def ladder_patterns(p, e):
    odd = e
    while odd % 2 == 0:
        odd //= 2
    patterns = Counter()
    for x in range(1, p):
        power = pow(x, odd, p)
        m = odd
        first = None
        while True:
            if power == 1:
                first = m
                break
            if m == e:
                break
            m *= 2
            power = power * power % p
        patterns[first] += 1
    return patterns

def main():
    rows=[]
    for p,q in combinations([3,5,7,11,13,17,19,31], 2):
        count=0
        extrema=[]
        for e in [1,2,3,4,6,12,15,16,30,60,240,2**65]:
            P,Q=ladder_patterns(p,e),ladder_patterns(q,e)
            a=Fraction(gcd(e,p-1),p-1)
            b=Fraction(gcd(e,q-1),q-1)
            den=(p-1)*(q-1)
            selected=sum(v*w for i,v in P.items() for j,w in Q.items()
                         if i is not None and j is not None)
            assert Fraction(selected,den)==a*b
            sep=Fraction(sum(v*w for i,v in P.items() for j,w in Q.items() if i!=j),den)
            assert sep>=max(a,b)/2
            waiting=a*b/sep
            assert waiting<=2*min(a,b)
            extrema.append(waiting/(2*min(a,b)))
            count+=den
        rows.append(dict(p=p,q=q,unit_pairs=count,max_ratio=str(max(extrema))))
    print(json.dumps(dict(settings=len(rows)*12,unit_pairs=sum(r['unit_pairs'] for r in rows),
                          overall_max_ratio=str(max(Fraction(r['max_ratio']) for r in rows)),pairs=rows),indent=2))

if __name__=='__main__':
    main()

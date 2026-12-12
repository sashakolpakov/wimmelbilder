from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import isqrt
from audit import guard
import json


def main():
    totals=Counter()
    for N,P in product((25,35,77,143),(9,15,21)):
        t=isqrt(N)
        ds=[x for x in range(1,N+1) if N%x==0]
        d=max(x for x in ds if x<=t)
        e=min(x for x in ds if x>t);G=e-d
        for direction in ((0,0),(1,2),(2,2),(3,P-1)):
            def code(x):
                a,b=direction
                return 2*int((a*x+2)%P<=P//2)+int((b*x+4)%P<=P//2)
            for m in sorted({1,2,3,5,11,P}):
                if G<m:
                    totals['short_gap']+=1;continue
                U=guard(P,[(m*x)%P for x in direction])
                true=Counter((x%m,code(x)) for x in range(d,e))
                q={}
                for c in range(m):
                    orbit=Counter(code(c+m*z) for z in range(P))
                    for b in range(4):
                        alpha=Q(m*true[c,b],2*G)
                        q[c,b]=Q(1,4*m)*alpha
                        assert 0<=alpha<=1
                        assert abs(alpha-Q(orbit[b],2*P))<=m*(1+U)/(2*G)
                        totals['rational_coin_checks']+=1
                        if not alpha:totals['zero_acceptance']+=1
                normal=sum(q.values())
                assert normal==Q(1,8)
                assert all(q[k]/normal==Q(true[k],G) for k in q)
                totals['positive_gap_configurations']+=1
    print(json.dumps(totals,indent=2,sort_keys=True))

if __name__=='__main__':main()

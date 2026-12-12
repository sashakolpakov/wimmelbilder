import json
from collections import Counter
from math import gcd,isqrt
from strip_sampler import Strip

def run():
    totals = Counter()
    for n in (35,77,143,225):
        x = isqrt(n)
        for m in (3,5,7,8):
            if gcd(n,m)>1:
                continue
            for h in (0,1,4,12):
                for z in (2,5):
                    for a in [None]+[v for v in range(1,m) if gcd(v,m)==1]:
                        strip = Strip(n,m,h,z,a)
                        truth = {(u,v) for u in range(x,2*x) for v in range(1,(n+x*h)//u+1)
                                 if n <= u*v and (u*v-n)%m==0 and (a is None or u%m==a)
                                 and gcd(u,v)==1 and all(u%d and v%d for d in range(2,z+1))}
                        table = [strip.pair_at(i) for i in range(strip.tickets)]
                        assert Counter(y for y in table if y is not None)==Counter(truth)
                        totals['laws']+=1
                        totals['tickets']+=len(table)
                        if not truth:
                            assert strip.sample(lambda bound: 0) is None
                            totals['empty']+=1
                        for i,y in enumerate(table):
                            if y is None:
                                continue
                            assert strip.sample(lambda bound:i)==y
                            if None in table:
                                misses = table.index(None)
                                order = [k for k in table if k is not None].index(y)+1
                                choices = iter([misses]*len(table)+[0 if j==1 or j==order else 1
                                                        for j in range(1,len(truth)+1)])
                                assert strip.sample(lambda bound:next(choices))==y
                                totals['forced_reservoir_outputs']+=1
    print(json.dumps(dict(totals),sort_keys=True,indent=2))

if __name__ == '__main__':
    run()

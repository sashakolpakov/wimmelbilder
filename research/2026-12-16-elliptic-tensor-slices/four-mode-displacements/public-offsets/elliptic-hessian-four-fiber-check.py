"""Exact finite check of the random-origin and raw fiber bounds."""
from collections import Counter
import json,math
from pathlib import Path
from flint import fmpz

def valuation_part(n):
    v=1
    while n%3==0:
        n//=3;v*=3
    return v

def run(r):
    zs=Counter()
    for x in range(1,r):
        for y in range(1,r):
            b=(y*y-x**3)%r
            if b:
                zs[-1728*x**3*pow(b,-1,r)%r]+=1
    assert len(zs)==r-2 and set(zs.values())=={r-1}
    sixth={pow(x,6,r) for x in range(1,r)}
    reps=set(range(1,r));groups=[]
    while reps:
        b=min(reps);reps.difference_update({b*t%r for t in sixth})
        count=1
        for x in range(r):
            d=(x**3+b)%r
            count += 1 if not d else 2 if pow(d,(r-1)//2,r)==1 else 0
        groups.append(count)
    upper=6*sum(valuation_part(v) for v in groups)
    def h(z):
        return None if not z else pow(6912-z,3,r)*pow(27*z*z,-1,r)%r
    image=list(zs);maxima=[]
    for i in range(65):
        hist=Counter(image)
        mx=max(hist.values());cap=min(3**i,upper*(3 if i%2 else 1))
        assert mx<=cap,(r,i,mx,cap)
        maxima.append(mx);image=[h(z) for z in image]
    return dict(r=r,orders=groups,actual_largest_fiber=max(maxima),three_primary_bound=upper,ordered_origins=sum(zs.values()))

if __name__=="__main__":
    rows=[run(r) for r in range(5,301) if fmpz(r).is_prime()]
    data=dict(primes=len(rows),exponents=65,ordered_origins=sum(r['ordered_origins'] for r in rows),rows=rows)
    Path(__file__).with_suffix('.json').write_text(json.dumps(data,indent=2)+'\n')
    print(len(rows),data['ordered_origins'])

"""Preregistered supplemental fixtures; the public-input decoder is imported unchanged."""
from collections import Counter
import json
from math import gcd, isqrt, prod
import random
from check import factor, oracle
from decoder import decode


def next_prime(start):
    while factor(start)!=[(start,1)]:
        start += 1
    return start


def main():
    rng = random.Random(202612120731)
    totals = Counter()
    fixtures = []
    for centers in ((1000000,1700000),(10000,12000,14000),(10000,10000,17000)):
        native = [next_prime(start) for start in centers]
        n = prod(native)
        nfac = sorted(Counter(native).items())
        t = n//2
        W, B = 99*t*t//100,t*t//200
        left, right = (W+n-1)//n, (W+B)//n
        odds = range(left if left%2 else left+1,right+1,2)
        sample = rng.sample(odds,160)
        E = isqrt(isqrt(n**3))
        kept = []
        for pos,k in enumerate(sample,1):
            w = n*k
            if isqrt(w)**2==w:
                continue
            kfac = factor(k)
            pairs = oracle(nfac,kfac)
            J = pairs[0][0]
            if J>t:
                continue
            naive = isqrt(w)+1
            for y,kind in ((J-E,"negative"),(J+E,"positive"),(naive,"naive")):
                result = decode(n,kfac,y,E,t)
                expected = {(d,e,gcd(d,n)) for j,d,e in pairs if abs(j-y)<=E and j<=t}
                assert result.witnesses==expected and result.cutoff_interval
                if kind!="naive":
                    assert result.witnesses
                assert all(1<g<n and n%g==0 for d,e,g in result.witnesses)
                if kind=="naive":
                    assert bool(expected)==(J-naive<=E)
                    totals["naive_success" if expected else "naive_safely_rejected"]+=1
                else:
                    totals[kind+"_success"]+=1
                totals["positions_scanned"]+=result.positions_scanned
            kept.append({"k":k,"J":J,"sqrt_baseline_error":J-naive,"E":E,
                         "squarefree_k":all(e==1 for p,e in kfac),"coprime_k":gcd(n,k)==1})
            if len(kept)==8:
                break
        fixtures.append({"n":n,"test_native_primes":native,"attempts":pos,"positives":kept})
    print(json.dumps({"fixtures":fixtures,"totals":dict(totals)},sort_keys=True,indent=2))


if __name__=="__main__":
    main()

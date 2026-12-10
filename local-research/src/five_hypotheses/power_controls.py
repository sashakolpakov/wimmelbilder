"""Additional odd prime-power controls for affine random-walk diffusion."""
import argparse
import math
import time
import numpy as np
from .common import prime_table,write_json
from .diffusion import affine_word_walk,TIMES


def perfect_power(n):
    if n<4:return None
    for k in range(2,n.bit_length()+1):
        lo,hi=2,1<<((n.bit_length()+k-1)//k)
        while lo<=hi:
            mid=(lo+hi)//2
            v=mid**k
            if v==n:return mid,k
            if v<n:lo=mid+1
            else:hi=mid-1
    return None


def cases(seed=406):
    primes=[int(x) for x in np.flatnonzero(prime_table(100)) if x>=3]
    rng=np.random.default_rng(seed); out=[]; used=set()
    for exp in (2,3,5):
        for p in primes:
            n=p**exp
            if not 256<=n<=10000:continue
            options=[(a,b) for i,a in enumerate(primes) for b in primes[i+1:]
                     if 0.9*n<=a*b<=1.1*n and (a*b).bit_length()==n.bit_length() and a*b not in used]
            if not options:continue
            a,b=options[int(rng.integers(len(options)))]
            used.add(a*b); out.append((n,a*b,p,a,b,exp))
    return out


def analyze(walkers=20000,seed=406):
    t=time.perf_counter(); records=[]
    for i,(power,n,p,a,b,exp) in enumerate(cases(seed)):
        one=affine_word_walk(power,walkers,seed+1000+2*i)
        two=affine_word_walk(n,walkers,seed+1001+2*i)
        x=np.array(one['probabilities'])-1/power
        y=np.array(two['probabilities'])-1/n
        records.append({'power_N':power,'semiprime_N':n,'power_exponent_oracle':exp,
                        'factor_oracle':[p,a,b],'difference_by_time':(x-y).tolist(),
                        'power_return':one,'semiprime_return':two,
                        'power_baseline_correct':perfect_power(power) is not None and perfect_power(n) is None})
    summary=[]
    for exp in (2,3,5):
        d=[r['difference_by_time'] for r in records if r['power_exponent_oracle']==exp]
        if d:summary.append({'exponent':exp,'matched_pairs':len(d),'mean_difference_by_time':np.mean(d,axis=0).tolist()})
    return {'pairs':len(records),'times':list(TIMES),'walkers':walkers,'summary':summary,
            'perfect_power_baseline_correct':sum(r['power_baseline_correct'] for r in records),
            'records':records,'seed':seed,'seconds':time.perf_counter()-t,
            'scope':'exploratory squares, cubes and fifth powers matched to distinct-prime semiprimes of same bit length and within 10% of N',
            'warning':'cases may share primes; no independent holdout or general classifier claim'}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--walkers',type=int,default=20000)
    ap.add_argument('--output',default='var/local-research/results/five-hypotheses/power-controls.json')
    args=ap.parse_args()
    r=analyze(args.walkers);write_json(r,args.output)
    print('pairs',r['pairs'],'by exponent',[(x['exponent'],x['matched_pairs']) for x in r['summary']],
          'perfect-power baseline',r['perfect_power_baseline_correct'])


if __name__=='__main__':main()
